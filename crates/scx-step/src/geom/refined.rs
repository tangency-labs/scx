// Written for solidcorex. Apache-2.0.
//! Read conversion of ISO 10303-42 locally refined splines (#939).
//!
//! Each term is a product of local functions with a point, a scale factor and a weight. Exact knot
//! insertion writes every function in the ordinary basis of one common grid ([`basis`]), also one
//! that crosses a T, and the products are added up there in homogeneous coordinates. The same
//! rule reads all five kinds of refinement that the schema names, as all have the same attributes:
//! the scaled functions have to add up to exactly one. What a kind promises beyond that is not asked.
//! This is coefficient conversion, with no fitting or plane recognition here.

use scx_num::budget::Exhausted;
use scx_num::rational::{Rational as Q, Refusal};
use scx_num::units::{Accuracy, Length};
use scx_p21::part42::geom::{
    BSplineCurve, BSplineSurface, CurveForm, KnotSpec, Logical, P3, SurfaceForm,
};
use scx_p21::part42::read::Reader;
use scx_p21::{Exchange, Instance, Param};

use super::Recognize;
use crate::LocalSplineFault as Fault;
use basis::{Axis, Grid};
pub(crate) use locals::{Given, Locals, surface_below};

mod basis;
mod locals;

pub(crate) const LOCAL: &str = "LOCALLY_REFINED_SPLINE_SURFACE";
pub(crate) const RATIONAL: &str = "RATIONAL_LOCALLY_REFINED_SPLINE_SURFACE";
pub(crate) const LOCAL_CURVE: &str = "LOCALLY_REFINED_SPLINE_CURVE";
pub(crate) const RATIONAL_CURVE: &str = "RATIONAL_LOCALLY_REFINED_SPLINE_CURVE";
// Bound storage AND work: a small number of long supports can cover the entire grid.
const MAX_NODES: usize = 4096;
const MAX_PRODUCTS: usize = 65_536;
// A curve has as many terms as nodes, or about: this is a thousand of each.
const MAX_CURVE_PRODUCTS: usize = 1 << 20;
// What long numbers and the steps of a high degree may cost beyond that: functions that all run over
// most of the grid would take minutes. 1024 functions of degree 31 side by side need three
// quarters of it. A valid curve can need more: 850 of them, each on every other knot.
const MAX_EXTRA: u64 = 1 << 20;
const KINDS: [&str; 5] = [
    "ANALYSIS_SUITABLE_T_SPLINE",
    "HIERARCHICAL_B_SPLINE",
    "LR_B_SPLINE",
    "SEMI_STANDARD_T_SPLINE",
    "STANDARD_T_SPLINE",
];

/// The names of an entity, and what its complex instances consist of besides the local ones, each with
/// its number of attributes.
struct Entity {
    local: &'static str,
    rational: &'static str,
    above: [(&'static str, usize); 4],
    /// Where its own attributes have the kind of refinement.
    kind: usize,
}

static SURFACE: Entity = Entity {
    local: LOCAL,
    rational: RATIONAL,
    above: [
        ("BOUNDED_SURFACE", 0),
        ("GEOMETRIC_REPRESENTATION_ITEM", 0),
        ("REPRESENTATION_ITEM", 1),
        ("SURFACE", 0),
    ],
    kind: 7,
};
static CURVE: Entity = Entity {
    local: LOCAL_CURVE,
    rational: RATIONAL_CURVE,
    above: [
        ("BOUNDED_CURVE", 0),
        ("CURVE", 0),
        ("GEOMETRIC_REPRESENTATION_ITEM", 0),
        ("REPRESENTATION_ITEM", 1),
    ],
    kind: 5,
};

type Result<T> = core::result::Result<T, Fault>;

/// Why an expansion ended without a spline.
#[derive(Debug)]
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
    SURFACE.is(e)
}

/// The same of a curve.
pub(crate) fn is_local_curve(e: &Instance) -> bool {
    CURVE.is(e)
}

/// Do not spend the rounding allowance a second time on plane recognition.
pub(crate) fn remaining<'a>(rec: &'a mut Recognize<'_>, moved: f64) -> Recognize<'a> {
    let accuracy = if moved == 0.0 {
        rec.accuracy
    } else {
        let left = (rec.accuracy.length().mm() - moved).next_down().max(0.0);
        Accuracy::new(Length::from_mm(left)).unwrap_or(Accuracy::ZERO)
    };
    let kind = if moved == 0.0 {
        rec.kind
    } else {
        (rec.kind - moved).next_down().max(0.0)
    };
    Recognize {
        accuracy,
        kind,
        rims: rec.rims.clone(),
        ends: rec.ends,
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
    if v < 2 {
        return Err(Fault::Support);
    }
    within(u, terms.checked_mul(v).ok_or(Fault::Size)?, MAX_PRODUCTS).and_then(|all| {
        let nodes = u.checked_mul(v).filter(|&n| n <= MAX_NODES);
        nodes.map(|_| all).ok_or(Fault::Size)
    })
}

/// The products of `terms` with `nodes` along an axis, up to `most`.
fn within(nodes: usize, terms: usize, most: usize) -> Result<u64> {
    if nodes < 2 {
        return Err(Fault::Support);
    }
    let products = nodes.checked_mul(terms).filter(|&n| n <= most);
    let products = products.filter(|_| nodes <= MAX_NODES);
    products.map(|n| n as u64).ok_or(Fault::Size)
}

fn list(p: &Param) -> Result<&[Param]> {
    p.as_list().ok_or(Fault::Support)
}

fn number(p: &Param) -> Result<f64> {
    p.as_f64().ok_or(Fault::Support)
}

fn local_function<'a>(ex: &'a Exchange, p: &Param) -> Result<&'a Instance> {
    // Whether it is one is asked where its attributes are read.
    p.as_ref_id()
        .and_then(|id| ex.get(id))
        .ok_or(Fault::Support)
}

impl Entity {
    fn is(&self, e: &Instance) -> bool {
        let records = e.records().iter();
        let mut names = records.map(|r| r.name.as_str());
        names.any(|name| name == self.local || name == self.rational)
    }

    fn name(&self, e: &Instance) -> &'static str {
        if e.has(self.rational) {
            self.rational
        } else {
            self.local
        }
    }

    /// The attributes `e` has of its own, without its name, and the weights of a rational one. Every
    /// component of a complex instance is looked at, in any order: another one could say something
    /// else about it, and is not passed over.
    fn attributes<'a>(&self, e: &'a Instance) -> Result<(&'a [Param], Option<&'a Param>)> {
        if !e.is_complex() {
            let own = e.params().get(1..).ok_or(Fault::Support)?;
            return match own.split_last() {
                Some((weights, own)) if e.name() == self.rational => Ok((own, Some(weights))),
                _ => Ok((own, None)),
            };
        }
        let (mut own, mut weights) = (None, None);
        let mut seen = Vec::with_capacity(self.above.len() + 2);
        for r in e.records() {
            let (name, params) = (r.name.as_str(), r.params.as_slice());
            if seen.contains(&name) {
                return Err(Fault::Support);
            }
            if name == self.local {
                own = Some(params);
            } else if name == self.rational {
                let [w] = params else {
                    return Err(Fault::Support);
                };
                weights = Some(w);
            } else {
                let known = self.above.iter().find(|(known, _)| *known == name);
                let (_, count) = known.ok_or(Fault::Unsupported)?;
                if params.len() != *count {
                    return Err(Fault::Support);
                }
            }
            seen.push(name);
        }
        Ok((own.ok_or(Fault::Support)?, weights))
    }

    /// The kind of refinement `e` says it is.
    fn kind<'a>(&self, e: &'a Instance) -> &'a str {
        let at = self.kind + usize::from(!e.is_complex());
        let own = e.record(self.local).unwrap_or_else(|| e.params());
        own.get(at).and_then(Param::as_enum).unwrap_or("unknown")
    }
}

/// The ordinary spline on the common grid, the size of the grid, and how far (mm) the rounding of its
/// numbers moves the curve or patch at most.
struct Expanded<T> {
    spline: T,
    grid: [usize; 2],
    moved: f64,
}

type Expansion<T> = core::result::Result<Expanded<T>, Halt>;

/// The locally refined surface `e` as an ordinary one.
fn surface(
    ex: &Exchange,
    reader: &Reader<'_>,
    e: &Instance,
    rec: &mut Recognize<'_>,
) -> Expansion<BSplineSurface> {
    if !KINDS.contains(&SURFACE.kind(e)) {
        return Err(Fault::Unsupported.into());
    }
    let (own, weights) = SURFACE.attributes(e)?;
    let [
        u_functions,
        v_functions,
        u_knots,
        v_knots,
        points,
        scales,
        independent,
        _,
        crosses,
        u_closed,
        v_closed,
        domain,
    ] = own
    else {
        return Err(Fault::Support.into());
    };
    if !matches!(
        independent.as_enum(),
        Some("INDEPENDENT" | "NOT_INDEPENDENT" | "NOT_TESTED")
    ) || logical(crosses)? == Logical::True
    {
        return Err(Fault::Unsupported.into());
    }
    let closed = [logical(u_closed)?, logical(v_closed)?];
    let [du, dv] = list(domain)? else {
        return Err(Fault::Support.into());
    };
    let input = Input {
        u: Along::read(u_functions, u_knots, du)?,
        v: Some(Along::read(v_functions, v_knots, dv)?),
        controls: list(points)?,
        scales: list(scales)?,
        weights: weights.map(list).transpose()?,
        // A rule of the schema for a surface alone.
        most: 1.0,
    };
    let net = input.expand(ex, reader, rec)?;
    let v = net.v.ok_or(Fault::Support)?;
    let spline = BSplineSurface {
        u_degree: net.u.degree(),
        v_degree: v.degree(),
        points: net.points,
        weights: net.weights,
        u_multiplicities: net.u.mult,
        v_multiplicities: v.mult,
        u_knots: net.u.knots,
        v_knots: v.knots,
        form: SurfaceForm::Unspecified,
        knot_spec: KnotSpec::Unspecified,
        u_closed: closed[0],
        v_closed: closed[1],
        self_intersect: Logical::Unknown,
    };
    Ok(Expanded {
        spline,
        grid: net.size,
        moved: net.moved,
    })
}

/// The locally refined curve `e` as an ordinary one.
fn curve(
    ex: &Exchange,
    reader: &Reader<'_>,
    e: &Instance,
    rec: &mut Recognize<'_>,
) -> Expansion<BSplineCurve> {
    if !KINDS.contains(&CURVE.kind(e)) {
        return Err(Fault::Unsupported.into());
    }
    let (own, weights) = CURVE.attributes(e)?;
    let [functions, knots, points, scales, closed, _, crosses, domain] = own else {
        return Err(Fault::Support.into());
    };
    let (closed, self_intersect) = (logical(closed)?, logical(crosses)?);
    let input = Input {
        u: Along::read(functions, knots, domain)?,
        v: None,
        controls: list(points)?,
        scales: list(scales)?,
        weights: weights.map(list).transpose()?,
        most: f64::INFINITY,
    };
    let net = input.expand(ex, reader, rec)?;
    let spline = BSplineCurve {
        degree: net.u.degree(),
        points: net.points.into_iter().flatten().collect(),
        weights: net.weights.map(|w| w.into_iter().flatten().collect()),
        knots: net.u.knots,
        multiplicities: net.u.mult,
        form: CurveForm::Unspecified,
        closed,
        self_intersect,
        knot_spec: KnotSpec::Unspecified,
    };
    Ok(Expanded {
        spline,
        grid: net.size,
        moved: net.moved,
    })
}

fn logical(p: &Param) -> Result<Logical> {
    match p.as_enum() {
        Some("T") => Ok(Logical::True),
        Some("F") => Ok(Logical::False),
        Some("U") => Ok(Logical::Unknown),
        _ => Err(Fault::Support),
    }
}

/// What the curve or patch has along one axis. The lists are borrowed until their lengths and the
/// product have been checked.
struct Along<'a> {
    functions: &'a [Param],
    knots: &'a [Param],
    domain: &'a Param,
}

impl<'a> Along<'a> {
    fn read(functions: &'a Param, knots: &'a Param, domain: &'a Param) -> Result<Self> {
        Ok(Self {
            functions: list(functions)?,
            knots: list(knots)?,
            domain,
        })
    }

    /// The axis with room for all functions.
    fn axis(&self, ex: &Exchange, rec: &Recognize<'_>) -> core::result::Result<Axis, Halt> {
        let first = self.functions.first().ok_or(Fault::Support)?;
        let mut axis = Axis::new(self.knots, self.domain, local_function(ex, first)?)?;
        for f in self.functions {
            if rec.stop.is_set() {
                return Err(Halt::Cancelled);
            }
            axis.include(local_function(ex, f)?)?;
        }
        Ok(axis)
    }
}

/// The terms of a curve, or of a patch, which has a second axis.
struct Input<'a> {
    u: Along<'a>,
    v: Option<Along<'a>>,
    controls: &'a [Param],
    scales: &'a [Param],
    weights: Option<&'a [Param]>,
    /// The largest scale factor there may be.
    most: f64,
}

/// The net of an ordinary spline: that of a curve has one column.
struct Net {
    u: Grid,
    v: Option<Grid>,
    size: [usize; 2],
    points: Vec<Vec<P3>>,
    weights: Option<Vec<Vec<f64>>>,
    moved: f64,
}

impl Input<'_> {
    /// Whether every term has all it consists of, and there are as many as the schema asks for.
    fn check(&self) -> Result<()> {
        let n = self.controls.len();
        let least = if self.v.is_some() { 4 } else { 2 };
        let lists = [self.u.functions.len(), self.scales.len()];
        let whole = self.v.as_ref().is_none_or(|v| v.functions.len() == n)
            && self.weights.is_none_or(|w| w.len() == n);
        if n < least || lists != [n; 2] || !whole {
            return Err(Fault::Support);
        }
        Ok(())
    }

    /// The work of a grid of `u` by `v`, checked against what is allowed.
    fn work(&self, u: usize, v: Option<usize>) -> Result<u64> {
        let terms = self.controls.len();
        match v {
            Some(v) => work([u, v], terms),
            None => within(u, terms, MAX_CURVE_PRODUCTS),
        }
    }

    fn expand(
        &self,
        ex: &Exchange,
        reader: &Reader<'_>,
        rec: &mut Recognize<'_>,
    ) -> core::result::Result<Net, Halt> {
        self.check()?;
        // The knots of the file are fewer than those of the grid where the domain has them all. So the
        // lists are bounded by it before the terms are walked, and the grid with all repetitions
        // before it is allocated.
        let least = self.work(self.u.knots.len(), self.v.as_ref().map(|v| v.knots.len()))?;
        if rec.stop.is_set() {
            return Err(Halt::Cancelled);
        }
        rec.budget.charge(least).map_err(Halt::Exhausted)?;
        let u = self.u.axis(ex, rec)?;
        let v = self.v.as_ref().map(|v| v.axis(ex, rec)).transpose()?;
        let all = self.work(u.count, v.as_ref().map(|v| v.count))?;
        let more = all.saturating_sub(least);
        rec.budget.charge(more).map_err(Halt::Exhausted)?;
        let size @ [rows, cols] = [u.count, v.as_ref().map_or(1, |v| v.count)];
        let (u, v) = (u.grid()?, v.map(Axis::grid).transpose()?);
        let mut left = MAX_EXTRA;
        let net = self.add_up(ex, reader, (rec, &mut left), (&u, v.as_ref()), size)?;

        let mut change = Change::default();
        let mut points = Vec::with_capacity(rows);
        let mut weights = Vec::with_capacity(rows);
        for row in net {
            let (mut ps, mut ws) = (Vec::with_capacity(cols), Vec::with_capacity(cols));
            for node in row {
                pay(rec, &mut left, FINISH * node.growth())?;
                let (p, w) = node.finish(&mut change)?;
                ps.push(p);
                ws.push(w);
            }
            points.push(ps);
            weights.push(ws);
        }
        Ok(Net {
            u,
            v,
            size,
            moved: change.bound(&points)?,
            points,
            weights: self.weights.map(|_| weights),
        })
    }

    /// The sum of the terms at each node of the grid.
    fn add_up(
        &self,
        ex: &Exchange,
        reader: &Reader<'_>,
        (rec, left): (&mut Recognize<'_>, &mut u64),
        (u, v): (&Grid, Option<&Grid>),
        [rows, cols]: [usize; 2],
    ) -> core::result::Result<Vec<Vec<Node>>, Halt> {
        let mut net = vec![vec![Node::empty(); cols]; rows];
        let terms = self.u.functions.iter().zip(self.controls.iter());
        // A truncated function must be given by its surviving products. Add
        // every term, even if it shares a point or a support with another.
        for (i, ((fu, point), scale)) in terms.zip(self.scales).enumerate() {
            if rec.stop.is_set() {
                return Err(Halt::Cancelled);
            }
            let scale = number(scale)?;
            if !(0.0 < scale && scale <= self.most) {
                return Err(Fault::Scaling.into());
            }
            let w = match self.weights {
                None => 1.0,
                Some(weights) => number(weights.get(i).ok_or(Fault::Support)?)?,
            };
            if w <= 0.0 {
                return Err(Fault::Weight.into());
            }
            let point = point.as_ref_id().ok_or(Fault::Support)?;
            let point = reader.point(point).map_err(|_| Fault::Support)?;
            let us = along(u, local_function(ex, fu)?, rec, left)?;
            let vs = match (&self.v, v) {
                (Some(of), Some(grid)) => {
                    let fv = of.functions.get(i).ok_or(Fault::Support)?;
                    along(grid, local_function(ex, fv)?, rec, left)?
                }
                _ => vec![Q::one()],
            };
            let (scale, weight) = (Q::from_f64(scale)?, Q::from_f64(w)?);
            for (row, a) in net.iter_mut().zip(us) {
                if a.is_zero() {
                    continue;
                }
                let factor = a.try_mul(&scale)?;
                for (node, b) in row.iter_mut().zip(&vs) {
                    if !b.is_zero() {
                        pay(rec, left, node.growth())?;
                        node.add(&factor.try_mul(b)?, &weight, point)?;
                    }
                }
            }
        }
        Ok(net)
    }
}

#[derive(Clone)]
struct Node {
    sum: Q,
    xyz: [Q; 3],
    weight: Q,
}

/// The coefficients of `e` on `grid`: what the long ones cost is paid as they are made, and so are the
/// many steps of a high degree.
fn along(
    grid: &Grid,
    e: &Instance,
    rec: &mut Recognize<'_>,
    left: &mut u64,
) -> core::result::Result<Vec<Q>, Halt> {
    let (high, mut steps) = (grid.degree() > 3, 0_u64);
    grid.coefficients(e, |c| {
        steps += 1;
        let step = high && steps.is_multiple_of(STEPS);
        pay(rec, left, long(c.bits()) + u64::from(step))
    })
}

/// What arithmetic on a number of so many bits costs beyond the unit paid: the time grows with
/// the square of its length.
fn long(bits: usize) -> u64 {
    let words = bits as u64 / 128;
    words * words / 64
}

/// Charge the work of a node or a coefficient beyond the one unit paid for each term of a node
/// before the start, out of what is `left` of [`MAX_EXTRA`]. One row of the grid can hold half of all
/// nodes, so each asks for the stop.
fn pay(rec: &mut Recognize<'_>, left: &mut u64, units: u64) -> core::result::Result<(), Halt> {
    if rec.stop.is_set() {
        return Err(Halt::Cancelled);
    }
    if units == 0 {
        return Ok(());
    }
    *left = left.checked_sub(units).ok_or(Fault::Size)?;
    rec.budget.charge(units).map_err(Halt::Exhausted)
}

// A node is finished with about four times the arithmetic of adding a term to it.
const FINISH: u64 = 4;
// Steps of a coefficient that one unit pays for.
const STEPS: u64 = 8;

impl Node {
    /// What the next term costs beyond its one unit. Terms whose knots share no factor make the
    /// exact sums longer and longer ([`long`]).
    fn growth(&self) -> u64 {
        // The sum can come out short while the coordinates stay long.
        let all = [&self.sum, &self.weight].into_iter().chain(&self.xyz);
        all.map(Q::bits).max().map_or(0, long)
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

    /// The point and the weight as they are stored. All coefficients of the scaled sum must be exactly
    /// one: the common tensor basis then proves unity everywhere. What rounding does goes to `change`,
    /// of both P and the product W*P that `NurbsSurface::new` stores.
    fn finish(self, change: &mut Change) -> Result<(P3, f64)> {
        if self.sum != Q::one() {
            return Err(Fault::Scaling);
        }
        if self.weight.signum() <= 0 {
            return Err(Fault::Weight);
        }
        let w = self.weight.to_f64_approx();
        let weight = Q::from_f64(w)?;
        if weight.signum() <= 0 {
            return Err(Fault::Rounding);
        }
        let off = weight.try_sub(&self.weight)?.try_div(&self.weight)?;
        change.weights = change.weights.max(above(&off, 1)?);
        let mut p = [0.0; 3];
        for (out, x) in p.iter_mut().zip(self.xyz) {
            let exact = x.try_div(&self.weight)?;
            *out = exact.to_f64_approx();
            let stored = Q::from_f64(*out * w)?.try_div(&weight)?;
            for y in [Q::from_f64(*out)?, stored] {
                // Three times the largest component bounds the Euclidean norm.
                let error = above(&exact.try_sub(&y)?, 3)?;
                change.points = change.points.max(error);
            }
        }
        Ok((p, w))
    }
}

/// What the rounding of the net does to the patch.
#[derive(Default)]
struct Change {
    /// How far (mm) a point is moved at most.
    points: f64,
    /// By what part of itself a weight is changed at most.
    weights: f64,
}

impl Change {
    /// How far (mm) the patch is moved at most, with its `points` as stored.
    ///
    /// The patch is a mean of its points everywhere, each with a positive share. So it moves no farther
    /// than the points do where the shares stay. A weight that is changed by a part e of itself changes
    /// the shares: the patch then moves by no more than e / (1 - e) of the distance to the farthest
    /// point, which is less than the diagonal of the box about them all.
    fn bound(&self, points: &[Vec<P3>]) -> Result<f64> {
        if self.weights == 0.0 {
            return Ok(self.points);
        }
        if self.weights > 0.25 {
            return Err(Fault::Rounding);
        }
        let mut wide = 0.0;
        for k in 0..3 {
            let along = || points.iter().flatten().filter_map(|p| p.get(k).copied());
            let low = along().fold(f64::INFINITY, f64::min);
            let high = along().fold(f64::NEG_INFINITY, f64::max);
            wide += high - low;
        }
        // The sum of the sides is no less than the diagonal, and twice e covers the rest and the
        // rounding here.
        let wide = wide + 2.0 * self.points;
        Ok((self.points + 2.0 * self.weights * wide).next_up())
    }
}

/// A number no less than `times` the size of `x`, by exact comparison.
fn above(x: &Q, times: u8) -> Result<f64> {
    if x.is_zero() {
        return Ok(0.0);
    }
    let x = x.abs();
    let bound = (f64::from(times) + 1.0) * x.to_f64_approx();
    let least = x.try_mul(&Q::from_u128(times.into()))?;
    if Q::from_f64(bound)?.try_cmp(&least)?.is_lt() {
        return Err(Fault::Rounding);
    }
    Ok(bound)
}

#[cfg(test)]
mod tests;
