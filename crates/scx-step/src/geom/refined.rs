// Written for solidcorex. Apache-2.0.
//! Read conversion of ISO 10303-42 locally refined spline surfaces (#939).
//! A degree-one local B-spline is a hat. In the linear nodal basis of a finer
//! grid its coefficients are exactly its values at the grid knots. Quadratic
//! functions use exact knot insertion instead. In either case each
//! product expands as an outer product, including products that cross a T.
//! This is coefficient conversion, with no fitting or plane recognition here.

use std::sync::Arc;

use scx_num::budget::Exhausted;
use scx_num::rational::{Rational as Q, Refusal};
use scx_num::units::{Accuracy, Length};
use scx_p21::part42::geom::{BSplineSurface, KnotSpec, Logical, P3, Surface, SurfaceForm};
use scx_p21::part42::read::Reader;
use scx_p21::{Exchange, Instance, Param};

use super::Recognize;
use crate::{BuildError, LocalSplineFault as Fault, Note};

mod quadratic;

pub(crate) const LOCAL: &str = "LOCALLY_REFINED_SPLINE_SURFACE";
pub(crate) const RATIONAL: &str = "RATIONAL_LOCALLY_REFINED_SPLINE_SURFACE";
// Bound storage AND work: a small number of long supports can cover the entire grid.
const MAX_NODES: usize = 4096;
const MAX_PRODUCTS: usize = 65_536;

type Result<T> = core::result::Result<T, Fault>;

/// Why an expansion ended without a surface.
enum Halt {
    Fault(Fault),
    Exhausted(Exhausted),
    Cancelled,
}

impl From<Fault> for Halt {
    fn from(why: Fault) -> Self {
        Self::Fault(why)
    }
}

impl From<Refusal> for Halt {
    fn from(why: Refusal) -> Self {
        Self::Fault(why.into())
    }
}

impl From<Refusal> for Fault {
    fn from(_: Refusal) -> Self {
        Self::Rounding
    }
}

/// A complex instance can start with `BOUNDED_SURFACE`. Its local basis
/// matters to the read report even when the build must refuse it.
pub(crate) fn is_local(e: &Instance) -> bool {
    e.records()
        .iter()
        .any(|r| matches!(r.name.as_str(), LOCAL | RATIONAL))
}

/// Read the direct surface of a face. An unsupported local form must never
/// fall through to a simpler record in the same instance.
pub(crate) fn on_face(
    ex: &Exchange,
    reader: &mut Reader<'_>,
    face: u64,
    surface: u64,
    rec: &mut Recognize<'_>,
) -> core::result::Result<(Arc<Surface>, Option<Note>), BuildError> {
    let local = |id| ex.get(id).filter(|e| is_local(e));
    let (surface, e, wrapped) = if let Some(e) = local(surface) {
        (surface, e, false)
    } else {
        // A trim, offset or replica can hide a local basis. Keep its actual
        // type and the owning face in the refusal even in that case.
        let error = match reader.surface(surface) {
            Ok(s) => return Ok((s, None)),
            Err(error) => error,
        };
        let Some((id, e)) = error.innermost().id().and_then(|id| Some((id, local(id)?))) else {
            return Err(error.within(face).into());
        };
        (id, e, true)
    };
    let rational = e.has(RATIONAL);
    let params = e.record(LOCAL).unwrap_or_else(|| e.params());
    let form = params
        .get(if e.is_complex() { 7 } else { 8 })
        .and_then(Param::as_enum)
        .unwrap_or("unknown");
    let fail = |cause| BuildError::LocalSpline {
        face,
        surface,
        entity_name: if rational { RATIONAL } else { LOCAL },
        form: form.chars().take(80).collect(),
        cause,
    };
    if wrapped || e.is_complex() || !matches!(form, "LR_B_SPLINE" | "HIERARCHICAL_B_SPLINE") {
        return Err(fail(Fault::Unsupported));
    }
    let input = Input::read(params, rational).map_err(fail)?;
    // Bound the file's lists before walking the terms. The control grid
    // can be larger than the distinct knot grid for degree two.
    let distinct = [input.u.len(), input.v.len()];
    let terms = input.controls.len();
    let minimum = work(distinct, terms).map_err(fail)?;
    if rec.stop.is_set() {
        return Err(BuildError::Cancelled);
    }
    rec.budget.charge(minimum).map_err(BuildError::Exhausted)?;
    let first = input.u_terms.first().ok_or_else(|| fail(Fault::Support))?;
    let degree = local_basis(ex, first)
        .map_err(fail)?
        .params()
        .get(1)
        .and_then(Param::as_i64);
    let mut grid = distinct;
    let mut u_plan;
    let mut v_plan;
    let plans = if degree == Some(2) {
        u_plan = quadratic::Plan::new(input.u.len());
        v_plan = quadratic::Plan::new(input.v.len());
        for (u, v) in input.u_terms.iter().zip(input.v_terms) {
            if rec.stop.is_set() {
                return Err(BuildError::Cancelled);
            }
            u_plan
                .include(local_basis(ex, u).map_err(fail)?, input.u.len())
                .map_err(fail)?;
            v_plan
                .include(local_basis(ex, v).map_err(fail)?, input.v.len())
                .map_err(fail)?;
        }
        grid = [u_plan.count, v_plan.count];
        let total = work(grid, terms).map_err(fail)?;
        rec.budget
            .charge(total - minimum)
            .map_err(BuildError::Exhausted)?;
        Some((&u_plan, &v_plan))
    } else {
        None
    };
    let (b, moved) = input
        .expand(ex, reader, rec, plans)
        .map_err(|halt| match halt {
            Halt::Fault(cause) => fail(cause),
            Halt::Exhausted(why) => BuildError::Exhausted(why),
            Halt::Cancelled => BuildError::Cancelled,
        })?;
    let loss = Note::LocalRefinementLost {
        face,
        surface,
        grid,
        moved,
    };
    Ok((Arc::new(Surface::BSpline(Box::new(b))), Some(loss)))
}

pub(crate) fn rounding(note: Option<Note>) -> f64 {
    match note {
        Some(Note::LocalRefinementLost { moved, .. }) => moved,
        _ => 0.0,
    }
}

/// Do not spend the rounding allowance a second time on plane recognition.
pub(crate) fn remaining<'a>(rec: &'a mut Recognize<'_>, moved: f64) -> Recognize<'a> {
    let accuracy = if moved == 0.0 {
        rec.accuracy
    } else {
        let left = (rec.accuracy.length().mm() - moved).next_down().max(0.0);
        Accuracy::new(Length::from_mm(left)).unwrap_or(Accuracy::ZERO)
    };
    Recognize {
        accuracy,
        hull: rec.hull.as_deref_mut(),
        budget: rec.budget,
        stop: rec.stop,
    }
}

pub(crate) fn combined(deviation: Length, moved: f64) -> Length {
    if moved == 0.0 {
        return deviation;
    }
    if deviation == Length::ZERO {
        return Length::from_mm(moved);
    }
    Length::from_mm((deviation.mm() + moved).next_up())
}

fn work([u, v]: [usize; 2], terms: usize) -> Result<u64> {
    if u < 2 || v < 2 {
        return Err(Fault::Support);
    }
    let n = u
        .checked_mul(v)
        .filter(|&n| n <= MAX_NODES)
        .ok_or(Fault::Size)?;
    let products = n
        .checked_mul(terms)
        .filter(|&n| n <= MAX_PRODUCTS)
        .ok_or(Fault::Size)?;
    Ok(products as u64)
}

fn list(p: &Param) -> Result<&[Param]> {
    p.as_list().ok_or(Fault::Support)
}

fn number(p: &Param) -> Result<f64> {
    p.as_f64().ok_or(Fault::Support)
}

fn local_basis<'a>(ex: &'a Exchange, p: &Param) -> Result<&'a Instance> {
    let e = p
        .as_ref_id()
        .and_then(|id| ex.get(id))
        .ok_or(Fault::Support)?;
    if e.is_complex() {
        return Err(Fault::Unsupported);
    }
    if e.name() != "LOCAL_B_SPLINE" {
        return Err(Fault::Support);
    }
    Ok(e)
}

/// Borrow the lists until their lengths and the product have been checked.
struct Input<'a> {
    u: &'a [Param],
    v: &'a [Param],
    u_terms: &'a [Param],
    v_terms: &'a [Param],
    controls: &'a [Param],
    scales: &'a [Param],
    weights: Option<&'a [Param]>,
    domain: [&'a Param; 2],
}

impl<'a> Input<'a> {
    fn read(p: &'a [Param], rational: bool) -> Result<Self> {
        let [
            _,
            us,
            vs,
            u,
            v,
            points,
            scales,
            independent,
            _,
            crosses,
            uc,
            vc,
            domain,
            extra @ ..,
        ] = p
        else {
            return Err(Fault::Support);
        };
        let weights = match (rational, extra) {
            (true, [w]) => Some(list(w)?),
            (false, []) => None,
            _ => return Err(Fault::Support),
        };
        if !matches!(
            independent.as_enum(),
            Some("INDEPENDENT" | "NOT_INDEPENDENT" | "NOT_TESTED")
        ) || !matches!(crosses.as_enum(), Some("F" | "U"))
            || uc.as_bool() != Some(false)
            || vc.as_bool() != Some(false)
        {
            return Err(Fault::Unsupported);
        }
        let [du, dv] = list(domain)? else {
            return Err(Fault::Support);
        };
        let (u_terms, v_terms, controls, scales) =
            (list(us)?, list(vs)?, list(points)?, list(scales)?);
        let n = controls.len();
        if n < 4
            || [u_terms.len(), v_terms.len(), scales.len()] != [n; 3]
            || weights.is_some_and(|w| w.len() != n)
        {
            return Err(Fault::Support);
        }
        Ok(Self {
            u: list(u)?,
            v: list(v)?,
            u_terms,
            v_terms,
            controls,
            scales,
            weights,
            domain: [du, dv],
        })
    }

    fn expand(
        &self,
        ex: &Exchange,
        reader: &Reader<'_>,
        rec: &mut Recognize<'_>,
        plans: Option<(&quadratic::Plan, &quadratic::Plan)>,
    ) -> core::result::Result<(BSplineSurface, f64), Halt> {
        let [du, dv] = self.domain;
        let u = knots(self.u, du)?;
        let v = knots(self.v, dv)?;
        let (rows, cols) = plans.map_or((u.len(), v.len()), |(a, b)| (a.count, b.count));
        let axes = plans.map(|(a, b)| (a.axis(&u), b.axis(&v)));
        let mut net = vec![vec![Node::empty(); cols]; rows];
        let at = |p: &Param| p.as_ref_id().ok_or(Fault::Support);
        // A truncated function must be given by its surviving products. Add
        // every term, even if it shares a point or a support with another.
        for (i, (((pu, pv), point), scale)) in self
            .u_terms
            .iter()
            .zip(self.v_terms)
            .zip(self.controls)
            .zip(self.scales)
            .enumerate()
        {
            if rec.stop.is_set() {
                return Err(Halt::Cancelled);
            }
            let scale = number(scale)?;
            if !(0.0 < scale && scale <= 1.0) {
                return Err(Fault::Scaling.into());
            }
            let w = match self.weights {
                None => 1.0,
                Some(weights) => number(weights.get(i).ok_or(Fault::Support)?)?,
            };
            if w <= 0.0 {
                return Err(Fault::Weight.into());
            }
            let point = reader.point(at(point)?).map_err(|_| Fault::Support)?;
            let (hu, hv) = (local_basis(ex, pu)?, local_basis(ex, pv)?);
            let (us, vs) = match &axes {
                None => (hat(hu, &u)?, hat(hv, &v)?),
                Some((a, b)) => (a.coefficients(hu, &u)?, b.coefficients(hv, &v)?),
            };
            let scale = Q::from_f64(scale)?;
            let weight = Q::from_f64(w)?;
            for (row, a) in net.iter_mut().zip(us) {
                if a.is_zero() {
                    continue;
                }
                if rec.stop.is_set() {
                    return Err(Halt::Cancelled);
                }
                let factor = a.try_mul(&scale)?;
                for (node, b) in row.iter_mut().zip(&vs) {
                    if !b.is_zero() {
                        pay(rec, node.growth())?;
                        node.add(&factor.try_mul(b)?, &weight, point)?;
                    }
                }
            }
        }
        let mut moved = 0.0_f64;
        let mut points = Vec::with_capacity(rows);
        let mut weights = self.weights.map(|_| Vec::with_capacity(rows));
        for row in net {
            if rec.stop.is_set() {
                return Err(Halt::Cancelled);
            }
            let mut ps = Vec::with_capacity(cols);
            let mut ws = Vec::new();
            for node in row {
                pay(rec, FINISH * node.growth())?;
                let (p, w) = node.finish(&mut moved)?;
                ps.push(p);
                if weights.is_some() {
                    ws.push(w);
                }
            }
            points.push(ps);
            if let Some(all) = &mut weights {
                all.push(ws);
            }
        }
        if moved > rec.accuracy.length().mm() {
            return Err(Fault::Rounding.into());
        }
        let mult = |n: usize| {
            (0..n)
                .map(|i| if i == 0 || i + 1 == n { 2 } else { 1 })
                .collect()
        };
        let (degree, u_mult, v_mult) = match axes {
            Some((a, b)) => (2, a.mult, b.mult),
            None => (1, mult(u.len()), mult(v.len())),
        };
        Ok((
            BSplineSurface {
                u_degree: degree,
                v_degree: degree,
                points,
                weights,
                u_multiplicities: u_mult,
                v_multiplicities: v_mult,
                u_knots: u,
                v_knots: v,
                form: SurfaceForm::Unspecified,
                knot_spec: KnotSpec::Unspecified,
                u_closed: Logical::False,
                v_closed: Logical::False,
                self_intersect: Logical::Unknown,
            },
            moved,
        ))
    }
}

fn knots(values: &[Param], domain: &Param) -> Result<Vec<f64>> {
    let [a, b] = list(domain)? else {
        return Err(Fault::Support);
    };
    let k: Vec<_> = values.iter().map(number).collect::<Result<_>>()?;
    if k.len() < 2
        || !k.is_sorted_by(|a, b| a < b)
        || k.first() != Some(&number(a)?)
        || k.last() != Some(&number(b)?)
    {
        return Err(Fault::Support);
    }
    Ok(k)
}

/// `LOCAL_B_SPLINE` carries one-based indices into the axis knot list.
/// The only repeats in an open continuous linear hat are at the domain ends.
fn hat(e: &Instance, knots: &[f64]) -> Result<Vec<Q>> {
    let Some([_, degree, ids, mult]) = e.record("LOCAL_B_SPLINE") else {
        return Err(Fault::Support);
    };
    if degree.as_i64() != Some(1) {
        return Err(Fault::Unsupported);
    }
    let index = |p: &Param| {
        let i = usize::try_from(p.as_i64()?).ok()?.checked_sub(1)?;
        knots.get(i).copied()
    };
    let knot = |p: &Param| index(p).ok_or(Fault::Support);
    let (a, b, c) = match (list(ids)?, list(mult)?) {
        ([i, j], [l, r]) => {
            let (a, c) = (knot(i)?, knot(j)?);
            match (l.as_i64(), r.as_i64()) {
                (Some(2), Some(1)) if a < c && Some(&a) == knots.first() => (a, a, c),
                (Some(1), Some(2)) if a < c && Some(&c) == knots.last() => (a, c, c),
                _ => return Err(Fault::Support),
            }
        }
        ([i, j, k], [l, m, r]) if [l, m, r].iter().all(|p| p.as_i64() == Some(1)) => {
            let (a, b, c) = (knot(i)?, knot(j)?, knot(k)?);
            if !(a < b && b < c) {
                return Err(Fault::Support);
            }
            (a, b, c)
        }
        _ => return Err(Fault::Support),
    };
    knots
        .iter()
        .map(|&x| {
            if x == b {
                return Ok(Q::one());
            }
            if x <= a || x >= c {
                return Ok(Q::zero());
            }
            let end = Q::from_f64(if x < b { a } else { c })?;
            let span = Q::from_f64(b)?.try_sub(&end)?;
            Ok(Q::from_f64(x)?.try_sub(&end)?.try_div(&span)?)
        })
        .collect()
}

#[derive(Clone)]
struct Node {
    sum: Q,
    xyz: [Q; 3],
    weight: Q,
}

/// Charge the work of a node beyond the one unit paid for each of its terms before the start.
fn pay(rec: &mut Recognize<'_>, units: u64) -> core::result::Result<(), Halt> {
    if units == 0 {
        return Ok(());
    }
    rec.budget.charge(units).map_err(Halt::Exhausted)
}

// A node is finished with about four times the arithmetic of adding a term to it.
const FINISH: u64 = 4;

impl Node {
    /// What the next term costs beyond its one unit. Terms whose knots share no factor make the
    /// exact sums longer and longer, and the time grows with the square of their length.
    fn growth(&self) -> u64 {
        // The sum can come out short while the coordinates stay long.
        let all = [&self.sum, &self.weight].into_iter().chain(&self.xyz);
        let words = all.map(Q::bits).max().map_or(0, |bits| bits as u64 / 128);
        words * words / 64
    }

    fn empty() -> Self {
        Self {
            sum: Q::zero(),
            xyz: std::array::from_fn(|_| Q::zero()),
            weight: Q::zero(),
        }
    }

    fn add(&mut self, scale: &Q, w: &Q, p: P3) -> Result<()> {
        self.sum = self.sum.try_add(scale)?;
        let weighted = scale.try_mul(w)?;
        self.weight = self.weight.try_add(&weighted)?;
        for (x, y) in self.xyz.iter_mut().zip(p) {
            *x = x.try_add(&weighted.try_mul(&Q::from_f64(y)?)?)?;
        }
        Ok(())
    }

    /// All coefficients of the scaled sum must be exactly one: the common
    /// tensor basis then proves unity everywhere. Require exact output
    /// weights, so the positive rational basis is unchanged.
    /// Then the largest control error bounds the entire map by convexity.
    /// Check both P and the rounded product W*P stored by `NurbsSurface::new`.
    fn finish(self, moved: &mut f64) -> Result<(P3, f64)> {
        if self.sum != Q::one() {
            return Err(Fault::Scaling);
        }
        if self.weight.signum() <= 0 {
            return Err(Fault::Weight);
        }
        let w = self.weight.to_f64_approx();
        if Q::from_f64(w)? != self.weight {
            return Err(Fault::Rounding);
        }
        let mut p = [0.0; 3];
        for (out, x) in p.iter_mut().zip(self.xyz) {
            *out = x.try_div(&self.weight)?.to_f64_approx();
            let euclidean = Q::from_f64(*out)?.try_mul(&self.weight)?;
            let stored = Q::from_f64(*out * w)?;
            for y in [euclidean, stored] {
                let delta = x.try_sub(&y)?.abs();
                if delta.is_zero() {
                    continue;
                }
                let error = delta.try_div(&self.weight)?;
                // The candidate is accepted only by exact comparison. Three
                // times the largest component bounds the Euclidean norm.
                let bound = 4.0 * error.to_f64_approx();
                if Q::from_f64(bound)?
                    .try_cmp(&error.try_mul(&Q::from_u128(3))?)?
                    .is_lt()
                {
                    return Err(Fault::Rounding);
                }
                *moved = moved.max(bound);
            }
        }
        Ok((p, w))
    }
}

#[cfg(test)]
mod tests;
