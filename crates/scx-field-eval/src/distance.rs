// Written for solidcorex.
//! Euclidean distance to the zero set of a field clipped to a closed box.
use super::{
    Aabb, Budget, Error, Evaluator, Field, Instruction, Interval, Ivl, Op, Scalar, Stop, Vec3,
    completed, finite,
};
use scx_num::{units::Length, vector3d::Point3};
use std::{cmp::Ordering, collections::BinaryHeap};

#[cfg(test)]
mod tests;

/// Evidence of a zero within the distance upper bound and the query box.
/// Neither point needs to be a nearest zero.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum DistanceWitness {
    /// The field vanishes at this point.
    At(Point3),
    /// The closed segment between these points contains a zero.
    Between(Point3, Point3),
}

/// Unsigned Euclidean distance to a field's zeros in a closed query box.
/// Cell counts exclude the additional probes used to construct a witness.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum DistanceReport {
    /// Every cell excludes zero.
    Empty {
        /// Number of cells examined.
        cells: usize,
    },
    /// A zero exists and the interval meets the requested width.
    Within {
        /// Inclusive distance bounds in mm.
        distance: Interval,
        /// Evidence for the upper bound.
        witness: DistanceWitness,
        /// Number of cells examined.
        cells: usize,
    },
    /// The search stopped short of the requested proof. The bounds still hold.
    Unresolved {
        /// Inclusive distance bounds in mm. Without a witness the upper
        /// endpoint is infinite and the zero set could be empty.
        distance: Interval,
        /// Evidence for a finite upper bound, if found.
        witness: Option<DistanceWitness>,
        /// Number of cells examined.
        cells: usize,
    },
}

impl Instruction {
    // Check once at compilation, independently of the execution strategy.
    // Only operations continuous throughout a successful enclosure can
    // turn opposite signs into a zero by the intermediate value theorem.
    pub(super) fn continuous_when_defined(&self) -> bool {
        match self {
            Self::External(..) => false,
            Self::Sphere(_)
            | Self::Block(_)
            | Self::Rotate(..)
            | Self::Boolean(Op::Union | Op::Intersection | Op::Difference, ..)
            | Self::Scalar(
                Scalar::X
                | Scalar::Y
                | Scalar::Z
                | Scalar::Constant(_)
                | Scalar::Add
                | Scalar::Sub
                | Scalar::Mul
                | Scalar::Div
                | Scalar::Neg
                | Scalar::Abs
                | Scalar::Sqrt
                | Scalar::Sin
                | Scalar::Cos,
                ..,
            ) => true,
        }
    }
}

// Scale before squaring, even for distances outside the range of representable
// squares. Overflow cannot justify exclusion.
fn distance([x, y, z]: Vec3, [a, b, c]: Vec3) -> Ivl {
    let delta = |x: f64, y: f64| Ivl::from(x).sub_ulp(Ivl::from(y));
    let d = [delta(x, a), delta(y, b), delta(z, c)];
    let m = d.map(Ivl::mag).into_iter().fold(0., f64::max);
    if !m.is_finite() {
        return Ivl::new(0., f64::INFINITY);
    }
    if m == 0. {
        return Ivl::from(0.);
    }
    let scale = Ivl::from(m);
    let [u, v, w] = d.map(|t| {
        let s = t.div_ulp(scale);
        s.mul_ulp(s)
    });
    let sum = u.add_ulp(v).add_ulp(w);
    let r = Ivl::new(sum.lo.max(0.), sum.hi).sqrt_ulp().mul_ulp(scale);
    Ivl::new(r.lo.max(0.), r.hi)
}

struct Cell {
    region: Aabb,
    nearest: Vec3,
    radius: Ivl,
    order: (usize, usize),
}

impl Cell {
    fn new(region: Aabb, point: Vec3, order: (usize, usize)) -> Self {
        let mut nearest = point;
        for ((x, lo), hi) in nearest.iter_mut().zip(region.min).zip(region.max) {
            *x = x.clamp(lo, hi);
        }
        Self {
            region,
            nearest,
            radius: distance(point, nearest),
            order,
        }
    }
}

impl PartialEq for Cell {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other) == Ordering::Equal
    }
}
impl Eq for Cell {}
impl PartialOrd for Cell {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}
impl Ord for Cell {
    fn cmp(&self, other: &Self) -> Ordering {
        // Reverse the max heap. Break ties by parent visit and child order.
        other
            .radius
            .lo
            .total_cmp(&self.radius.lo)
            .then(other.order.cmp(&self.order))
    }
}

fn children(cell: Aabb, floor: f64) -> Option<[Aabb; 2]> {
    let mut longest = floor;
    let mut split = None;
    for (i, (lo, hi)) in cell.min.into_iter().zip(cell.max).enumerate() {
        let mid = lo.midpoint(hi);
        if hi - lo > longest && lo < mid && mid < hi {
            longest = hi - lo;
            split = Some((i, mid));
        }
    }
    let (axis, mid) = split?;
    let mut left = cell;
    let mut right = cell;
    *left.max.get_mut(axis)? = mid;
    *right.min.get_mut(axis)? = mid;
    Some([left, right])
}

// A subdivision plane can coincide with a face of the zero set. Try just
// beyond the far corner for a sign on the other side. The offset is only a
// probe heuristic. Its actual location is enclosed and charged as usual.
fn beyond(p: Vec3, region: Aabb, domain: Aabb, offset: f64) -> Vec3 {
    let mut q = p;
    for (((x, lo), hi), (a, b)) in q
        .iter_mut()
        .zip(region.min)
        .zip(region.max)
        .zip(domain.min.into_iter().zip(domain.max))
    {
        *x = if *x <= lo.midpoint(hi) {
            (hi + offset).min(b)
        } else {
            (lo - offset).max(a)
        };
    }
    q
}

struct Search<'a, 'b> {
    plan: &'a Evaluator<'b>,
    budget: &'a mut Budget,
    stop: &'a Stop,
    point: Vec3,
    domain_defined: bool,
    negative: Option<(f64, Vec3)>,
    positive: Option<(f64, Vec3)>,
    best: Option<(f64, DistanceWitness)>,
}

impl Search<'_, '_> {
    fn upper(&self) -> f64 {
        self.best.map_or(f64::INFINITY, |(radius, _)| radius)
    }

    // A finite enclosure on a self-contained tape proves every intermediate
    // was defined throughout that box (including divisors and radicands).
    // If the full domain failed, check just the box enclosing the segment.
    fn defined_between(&mut self, x: Vec3, y: Vec3) -> Result<bool, Error> {
        if self.domain_defined {
            return Ok(true);
        }
        let mut region = Aabb { min: x, max: x };
        for ((lo, hi), v) in region.min.iter_mut().zip(&mut region.max).zip(y) {
            *lo = lo.min(v);
            *hi = hi.max(v);
        }
        match self.plan.bounds_with(region, self.budget, self.stop) {
            Ok(_) => Ok(true),
            Err(Error::Unknown | Error::Unsupported) => Ok(false),
            Err(e) => Err(e),
        }
    }

    fn observe(&mut self, p: Vec3, radius: f64, range: Interval) -> Result<(), Error> {
        if radius >= self.upper() {
            return Ok(());
        }
        if range.lo == 0. && range.hi == 0. {
            self.best = Some((radius, DistanceWitness::At(p.into())));
            return Ok(());
        }
        // External leaves have no continuity contract, even with tight bounds.
        if !self.plan.continuous_when_defined {
            return Ok(());
        }
        if range.hi <= 0. && self.negative.is_none_or(|(r, _)| radius < r) {
            self.negative = Some((radius, p));
        } else if range.lo >= 0. && self.positive.is_none_or(|(r, _)| radius < r) {
            self.positive = Some((radius, p));
        } else {
            return Ok(());
        }
        if let (Some((a, x)), Some((b, y))) = (self.negative, self.positive)
            && a.max(b) < self.upper()
            && self.defined_between(x, y)?
        {
            // The box and the ball about the query are both convex, so
            // the entire bracket stays in both of them.
            self.best = Some((a.max(b), DistanceWitness::Between(x.into(), y.into())));
        }
        Ok(())
    }

    fn probe(&mut self, q: Vec3) -> Result<(), Error> {
        let r = distance(self.point, q).hi;
        if r < self.upper() {
            match self
                .plan
                .bounds_with(Aabb { min: q, max: q }, self.budget, self.stop)
            {
                Ok(sign) => self.observe(q, r, sign)?,
                Err(Error::Unknown | Error::Unsupported) => (),
                Err(e) => return Err(e),
            }
        }
        Ok(())
    }
}

impl Evaluator<'_> {
    /// Bound the distance from a point to the mathematical zeros inside
    /// `domain`. The point may be outside. No distance semantics are assumed
    /// for scalar samples, and the zero set can include non-separating sheets.
    ///
    /// The finite positive tolerance requests a width in mm. `max_cells`
    /// must be positive. Pending and undecidable cells retain their lower
    /// bounds at the cap. Each visit charges one unit plus every enclosure
    /// (including point probes) against the same budget. Exhaustion of that
    /// budget, cancellation and hard provider errors abort the whole query.
    ///
    /// A successful provider enclosure must cover a stable real field
    /// defined throughout its closed query box. Only an exact
    /// zero enclosure can prove existence for a tape with external leaves.
    /// For a self-contained graph, a certified continuous sign
    /// change also suffices. A missed tangent can leave an infinite upper end.
    ///
    /// The intersection of two coordinate half-spaces has scalar 4 at
    /// (3, 4, 0). Its nearest zero is 5 mm away at the origin.
    ///
    /// ```
    /// # use scx_field::{Aabb, Error, Graph, Node};
    /// # use scx_field_eval::{DistanceReport, Evaluator};
    /// # use scx_num::{budget::{Budget, Stop}, units::Length, vector3d::Point3};
    /// # fn main() -> Result<(), Error> {
    /// let graph = Graph {
    ///     nodes: vec![Node::X, Node::Y, Node::Intersection(0, 1)],
    ///     root: 2,
    /// };
    /// let plan = Evaluator::new(&graph, None)?;
    /// let report = plan.distance_to_zero(
    ///     Point3::new(3., 4., 0.),
    ///     Aabb { min: [-8.; 3], max: [8.; 3] },
    ///     Length::from_mm(0.025),
    ///     2_000,
    ///     &mut Budget::new(10_000),
    ///     &Stop::new(),
    /// )?;
    /// let DistanceReport::Within { distance, .. } = report else {
    ///     return Err(Error::Defect);
    /// };
    /// assert!(distance.lo <= 5. && 5. <= distance.hi);
    /// # Ok(())
    /// # }
    /// ```
    pub fn distance_to_zero(
        &self,
        point: Point3,
        domain: Aabb,
        tolerance: Length,
        max_cells: usize,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<DistanceReport, Error> {
        domain.validate()?;
        let p = point.to_array();
        let tol = tolerance.mm();
        if !finite(p) || !tol.is_finite() || tol <= 0. || max_cells == 0 {
            return Err(Error::Invalid);
        }

        let mut queue = BinaryHeap::from([Cell::new(domain, p, (0, 0))]);
        let mut search = Search {
            plan: self,
            budget,
            stop,
            point: p,
            domain_defined: false,
            negative: None,
            positive: None,
            best: None,
        };

        let mut retained = f64::INFINITY;
        let mut cells = 0;
        loop {
            // Every possible closer root is either pending or retained.
            let pending = queue.peek().map_or(f64::INFINITY, |c| c.radius.lo);
            let hi = search.upper();
            let lo = pending.min(retained).min(hi);
            let distance = Interval { lo, hi };
            if lo == f64::INFINITY {
                return completed(Ok(DistanceReport::Empty { cells }), stop);
            }
            if let Some((_, witness)) = search.best
                && Ivl::from(hi).sub_ulp(Ivl::from(lo)).hi <= tol
            {
                return completed(
                    Ok(DistanceReport::Within {
                        distance,
                        witness,
                        cells,
                    }),
                    stop,
                );
            }
            if cells == max_cells || pending >= hi {
                return completed(
                    Ok(DistanceReport::Unresolved {
                        distance,
                        witness: search.best.map(|(_, witness)| witness),
                        cells,
                    }),
                    stop,
                );
            }

            scx_field::charge(search.budget, stop, 1)?;
            cells += 1;
            let Cell {
                region,
                nearest,
                radius,
                ..
            } = queue.pop().ok_or(Error::Defect)?;
            match self.bounds_with(region, search.budget, stop) {
                Ok(range) => {
                    if cells == 1 {
                        search.domain_defined = true;
                    }
                    search.observe(nearest, radius.hi, range)?;
                    if range.lo > 0. || range.hi < 0. {
                        continue;
                    }
                    if range.lo == 0. && range.hi == 0. {
                        retained = retained.min(radius.lo);
                        continue;
                    }
                    if cells == 1 {
                        let [x, y, z] = region.min;
                        let [a, b, c] = region.max;
                        let mid = [x.midpoint(a), y.midpoint(b), z.midpoint(c)];
                        if nearest != mid {
                            search.probe(nearest)?;
                        }
                        if region.min != region.max {
                            search.probe(mid)?;
                        }
                    }
                    if region.min != region.max {
                        search.probe(beyond(p, region, domain, tol / 32.))?;
                    }
                }
                Err(Error::Unknown) => (),
                Err(Error::Unsupported) => {
                    retained = retained.min(radius.lo);
                    continue;
                }
                Err(e) => return Err(e),
            }
            // A quarter-width floor leaves room for a cell diagonal and
            // probe offset. Only the explicit gap test declares convergence.
            if let Some(parts) = children(region, tol * 0.25) {
                for (i, part) in parts.into_iter().enumerate() {
                    let mut child = Cell::new(part, p, (cells, i));
                    // Rounding can reduce a child's computed bound. The
                    // parent's bound holds throughout both children too.
                    child.radius.lo = child.radius.lo.max(radius.lo);
                    if child.radius.lo < search.upper() {
                        queue.push(child);
                    }
                }
            } else {
                retained = retained.min(radius.lo);
            }
        }
    }
}
