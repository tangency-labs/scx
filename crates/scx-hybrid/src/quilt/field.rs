// Written for solidcorex. Apache-2.0.
//! A portable sign graph for the volume between two spline supports.
use super::{Axis, Budget, Error, NurbsSurface, Stop, charge};
use scx_field::{
    Graph, GraphBuilder, Id, NODE_LIMIT,
    Node::{self, Add, Constant, Div, Intersection, Mul, Sub, Union, X, Y, Z},
};
use scx_num::expansion::Expansion;
use scx_nurbs_surface::ParamAxis::{U, V};

// Test (t - a) / (b - a) = i / n exactly on the stored coordinates.
fn at(t: f64, [a, b]: [f64; 2], i: usize, n: usize) -> bool {
    let lhs = Expansion::difference(t, a).mul(&Expansion::of(n as f64));
    let rhs = Expansion::difference(b, a).mul(&Expansion::of(i as f64));
    lhs.sub(&rhs).sign() == 0
}

struct Cap<'a> {
    surface: &'a NurbsSurface<3>,
    axis: Axis,
    swapped: bool,
    shape: [usize; 2],
    footprint: [[f64; 2]; 2],
}

impl<'a> Cap<'a> {
    fn read(
        surface: &'a NurbsSurface<3>,
        axis: Axis,
        work: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, Error> {
        let net = surface.points();
        if net.points().len() > NODE_LIMIT {
            return Err(Error::Limit);
        }
        if surface.weights().is_some() {
            return Err(Error::Unsupported);
        }
        for dir in [U, V] {
            if surface.degree(dir) != 2
                || surface.period(dir).is_some()
                || !surface.knot_vector(dir).is_clamped()
            {
                return Err(Error::Unsupported);
            }
            let knots = surface.knots(dir);
            let n = knots.len() - 5;
            let ends = [
                *knots.first().ok_or(Error::Defect)?,
                *knots.last().ok_or(Error::Defect)?,
            ];
            for (i, &t) in knots.iter().enumerate() {
                charge(work, stop, 1)?;
                if !at(t, ends, i.saturating_sub(2).min(n), n) {
                    return Err(Error::Unsupported);
                }
            }
        }
        let (nu, nv) = (net.nrows(), net.ncols());
        let point = |i, j| {
            net.get(i, j)
                .map(|&p| axis.cyclic_to_last(p))
                .ok_or(Error::Defect)
        };
        let [x0, y0, _] = point(0, 0)?;
        let [x1, y1, _] = point(nu - 1, nv - 1)?;
        if !(x0 < x1 && y0 < y1 && (x1 - x0).is_finite() && (y1 - y0).is_finite()) {
            return Err(Error::Unsupported);
        }
        let swapped = point(nu - 1, 0)?[0] == x0;
        let shape = if swapped { [nv, nu] } else { [nu, nv] };
        Ok(Self {
            surface,
            axis,
            swapped,
            shape,
            footprint: [[x0, x1], [y0, y1]],
        })
    }

    fn control(&self, i: usize, j: usize) -> Result<[f64; 3], Error> {
        let (u, v) = if self.swapped { (j, i) } else { (i, j) };
        let &p = self.surface.points().get(u, v).ok_or(Error::Defect)?;
        Ok(self.axis.cyclic_to_last(p))
    }
}

// Exact Greville positions make both transverse coordinates affine.
// Check each row and column for separability as well as the spacing.
fn heights(caps: &[Cap<'_>; 2], work: &mut Budget, stop: &Stop) -> Result<[Vec<f64>; 2], Error> {
    let [a, b] = caps;
    if a.shape != b.shape || a.footprint != b.footprint {
        return Err(Error::Unsupported);
    }
    let [nx, ny] = a.shape;
    let mut result = [Vec::new(), Vec::new()];
    let first_high = a.control(0, 0)?[2] > b.control(0, 0)?[2];
    for i in 0..nx {
        for j in 0..ny {
            charge(work, stop, 2)?;
            let [x, y, z] = a.control(i, j)?;
            let [u, v, w] = b.control(i, j)?;
            let on_grid = |q, ends, k: usize, n: usize| {
                let den = 2 * (n - 2);
                at(q, ends, (2 * k).saturating_sub(1).min(den), den)
            };
            if x != u
                || y != v
                || !on_grid(x, a.footprint[0], i, nx)
                || !on_grid(y, a.footprint[1], j, ny)
            {
                return Err(Error::Unsupported);
            }
            let (high, low) = if first_high { (z, w) } else { (w, z) };
            if high <= low {
                return Err(Error::Unknown);
            }
            result[0].push(high);
            result[1].push(low);
        }
    }
    Ok(result)
}

struct Build<'a> {
    graph: GraphBuilder,
    work: &'a mut Budget,
    stop: &'a Stop,
}

impl Build<'_> {
    fn node(&mut self, n: Node) -> Result<Id, Error> {
        charge(self.work, self.stop, 1)?;
        self.graph.push(n)
    }

    // On span i, the three quadratic Bernstein weights are L_i, M_i, R_i.
    // The shared join coefficient is the average of its adjacent controls.
    // min(R_i, L_{i+1}) is the join weight across the two spans and zero
    // elsewhere, since each span parameter is clamped to [0,1].
    fn basis(&mut self, x: Id, [lo, hi]: [f64; 2], count: usize) -> Result<(Vec<Id>, Id), Error> {
        let n = count - 2;
        let a = self.node(Constant(lo))?;
        let b = self.node(Constant(hi))?;
        let offset = self.node(Sub(x, a))?;
        let width = self.node(Sub(b, a))?;
        let t = self.node(Div(offset, width))?;
        let spans = self.node(Constant(n as f64))?;
        let u = self.node(Mul(t, spans))?;
        let left = self.node(Sub(a, x))?;
        let right = self.node(Sub(x, b))?;
        let outside = self.node(Intersection(left, right))?;
        let zero = self.node(Constant(0.))?;
        let one = self.node(Constant(1.))?;
        let half = self.node(Constant(0.5))?;
        let mut weights = Vec::with_capacity(count);
        let mut prev = None;
        for i in 0..n {
            let start = self.node(Constant(i as f64))?;
            let local = self.node(Sub(u, start))?;
            let positive = self.node(Intersection(local, zero))?;
            let q = self.node(Union(positive, one))?;
            let p = self.node(Sub(one, q))?;
            let l = self.node(Mul(p, p))?;
            let r = self.node(Mul(q, q))?;
            let pq = self.node(Mul(p, q))?;
            let mut mid = self.node(Add(pq, pq))?;
            if let Some(end) = prev {
                let join = self.node(Union(end, l))?;
                let part = self.node(Mul(join, half))?;
                let last = weights.last_mut().ok_or(Error::Defect)?;
                *last = self.node(Add(*last, part))?;
                mid = self.node(Add(mid, part))?;
            } else {
                weights.push(l);
            }
            weights.push(mid);
            prev = Some(r);
        }
        weights.push(prev.ok_or(Error::Defect)?);
        Ok((weights, outside))
    }

    fn product_sum(&mut self, sum: Option<Id>, a: Id, b: Id) -> Result<Id, Error> {
        let product = self.node(Mul(a, b))?;
        if let Some(s) = sum {
            self.node(Add(s, product))
        } else {
            Ok(product)
        }
    }

    // Equal pairs of coefficients share a weighted sum of basis products.
    // Group on both bit patterns, preserving first occurrence order. Choose
    // the row form instead when the grouped graph would have more nodes.
    fn both(&mut self, x: &[Id], y: &[Id], nets: &[Vec<f64>; 2]) -> Result<[Id; 2], Error> {
        let [top, base] = nets;
        let mut lookup = std::collections::BTreeMap::new();
        let mut indices = Vec::with_capacity(top.len());
        let mut groups = Vec::new();
        for (&a, &b) in top.iter().zip(base) {
            charge(self.work, self.stop, 1)?;
            let key = [a.to_bits(), b.to_bits()];
            let index = lookup.entry(key).or_insert_with(|| {
                groups.push(([a, b], None));
                groups.len() - 1
            });
            indices.push(*index);
        }
        // With C cells, G groups and R rows, grouped heights cost
        // 2C + 5G - 2 nodes, compared with 6C + 2R - 2 by rows.
        if 5 * groups.len() >= 4 * top.len() + 2 * x.len() {
            return Ok([self.height(x, y, top)?, self.height(x, y, base)?]);
        }
        for (&u, row) in x.iter().zip(indices.chunks_exact(y.len())) {
            for (&v, &i) in y.iter().zip(row) {
                let (_, weight) = groups.get_mut(i).ok_or(Error::Defect)?;
                *weight = Some(self.product_sum(*weight, u, v)?);
            }
        }
        let mut totals = [None; 2];
        for (pair, weight) in groups {
            let w = weight.ok_or(Error::Defect)?;
            for (sum, h) in totals.iter_mut().zip(pair) {
                let z = self.node(Constant(h))?;
                *sum = Some(self.product_sum(*sum, w, z)?);
            }
        }
        let [Some(high), Some(low)] = totals else {
            return Err(Error::Defect);
        };
        Ok([high, low])
    }

    fn height(&mut self, x: &[Id], y: &[Id], net: &[f64]) -> Result<Id, Error> {
        let mut total = None;
        for (&u, row) in x.iter().zip(net.chunks_exact(y.len())) {
            let mut sum = None;
            for (&v, &h) in y.iter().zip(row) {
                let z = self.node(Constant(h))?;
                sum = Some(self.product_sum(sum, v, z)?);
            }
            total = Some(self.product_sum(total, u, sum.ok_or(Error::Defect)?)?);
        }
        total.ok_or(Error::Defect)
    }
}

/// Build a self-contained sign field for the volume between two full
/// spline supports, closed by the four sides of their common footprint.
/// Either cap order and exchanged parameter axes are accepted. No trims,
/// holes, placements or other faces are read. Supply model coordinates.
///
/// Requires nonrational, clamped, uniformly spaced biquadratic splines
/// with simple internal knots, the same positive affine transverse
/// parameterization and strictly ordered control heights. The graph uses
/// ordinary scalar nodes, with no external provider. Its values are not
/// Euclidean distances. Floating point evaluation can round near a boundary.
///
/// # Errors
///
/// Unsupported parameterization, unproved separation, graph or work
/// limit, cancellation or an internal construction failure.
pub fn graph_between_caps(
    surfaces: [&NurbsSurface<3>; 2],
    axis: Axis,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Graph, Error> {
    charge(budget, stop, 1)?;
    let [s, t] = surfaces;
    let caps = [
        Cap::read(s, axis, budget, stop)?,
        Cap::read(t, axis, budget, stop)?,
    ];
    let nets = heights(&caps, budget, stop)?;
    let [nx, ny] = caps[0].shape;
    let [xs, ys] = caps[0].footprint;
    let mut b = Build {
        graph: GraphBuilder::new(),
        work: budget,
        stop,
    };
    let [x, y, h] = axis.cyclic_to_last([b.node(X)?, b.node(Y)?, b.node(Z)?]);
    let (u, ux) = b.basis(x, xs, nx)?;
    let (v, vy) = b.basis(y, ys, ny)?;
    let sides = b.node(Intersection(ux, vy))?;
    let [high, low] = b.both(&u, &v, &nets)?;
    let above = b.node(Sub(h, high))?;
    let below = b.node(Sub(low, h))?;
    let caps = b.node(Intersection(above, below))?;
    let root = b.node(Intersection(caps, sides))?;
    charge(b.work, stop, 0)?;
    b.graph.finish(root)
}
