// Written for solidcorex. Apache-2.0.
// Ported from solidcore `solidcore/crates/solidcore-kernel/src/eval/ray_spline.rs` (pin
// 08ddd4cd09), which has no upstream: the parts the regularity proof uses (`Axis`, `Grid`'s
// `new`, `get`, `copy_span` and `insert`).
// Changes: the pin's own interval type is `Ivl` with its one-ulp operations; `&mut usize` work
// is a `Budget`; `SplineError` is `FormsError` (an invalid spline `Invalid`, a cap `TooLarge`,
// the work `Exhausted`). The ray query's trim parity and nonnegativity proof are not needed
// here.
//! Outward-rounded knot insertion that cuts a clamped tensor of homogeneous controls into its
//! native Bézier tiles, every coefficient an interval holding the exact one.

use scx_num::budget::Budget;
use scx_num::interval::Ivl;

use super::{OP, at, charge, reserved};
use crate::error::{FormsError, Result, invalid};

/// The most controls of a tensor (the pin's `ray_spline::MAX_CONTROLS`).
pub(super) const MAX_CONTROLS: usize = 16_384;
/// The highest degree of a tile in either direction (the pin's `ray_tensor::MAX_DEGREE`).
pub(super) const MAX_DEGREE: usize = 16;
/// The most knots of an axis (the pin's `MAX_KNOTS`).
const MAX_KNOTS: usize = MAX_CONTROLS + MAX_DEGREE + 1;
/// The most native spans of an axis (the pin's `MAX_SPANS`).
const MAX_SPANS: usize = 4_096;

/// Homogeneous coefficient enclosures `X, Y, Z, W` (the pin's `ray_tensor::Control`).
pub(super) type Control = [Ivl; 4];

fn bad(why: &'static str) -> FormsError {
    invalid(OP, why)
}

const fn too_large() -> FormsError {
    FormsError::TooLarge { op: OP }
}

/// One native span of an axis: its first control and its knot range.
pub(super) struct Span {
    /// The index of its first control.
    pub(super) start: usize,
    /// Its parameter range.
    pub(super) range: [f64; 2],
}

/// The knots of one direction of a tensor, refined as knots are inserted.
pub(super) struct Axis {
    degree: usize,
    knots: Vec<f64>,
}

impl Axis {
    /// The degree.
    pub(super) const fn degree(&self) -> usize {
        self.degree
    }

    /// A clamped axis of `count` controls on `knots`: degree `1..=`[`MAX_DEGREE`], ends of
    /// multiplicity `degree + 1`, interior knots of multiplicity at most the degree.
    pub(super) fn new(knots: &[f64], count: usize, budget: &mut Budget) -> Result<Self> {
        let degree = Self::validate(knots, count, budget)?;
        let mut owned = reserved(knots.len())?;
        owned.extend_from_slice(knots);
        Ok(Self {
            degree,
            knots: owned,
        })
    }

    /// The degree and domain of a nondecreasing finite knot vector for `count` controls.
    fn basis(knots: &[f64], count: usize, budget: &mut Budget) -> Result<(usize, [f64; 2])> {
        if count > MAX_CONTROLS || knots.len() > MAX_KNOTS {
            return Err(too_large());
        }
        charge(budget, knots.len())?;
        let degree = knots
            .len()
            .checked_sub(count + 1)
            .filter(|n| (1..=MAX_DEGREE).contains(n))
            .ok_or_else(|| bad("invalid spline degree"))?;
        if count <= degree
            || knots.iter().any(|k| !k.is_finite())
            || knots.windows(2).any(|k| matches!(k, [a, b] if a > b))
        {
            return Err(bad("invalid spline knots"));
        }
        let lo = *knots
            .get(degree)
            .ok_or_else(|| bad("invalid spline knots"))?;
        let hi = *knots
            .get(count)
            .ok_or_else(|| bad("invalid spline knots"))?;
        if lo >= hi {
            return Err(bad("empty spline domain"));
        }
        Ok((degree, [lo, hi]))
    }

    fn validate(knots: &[f64], count: usize, budget: &mut Budget) -> Result<usize> {
        let (degree, [lo, hi]) = Self::basis(knots, count, budget)?;
        let unclamped =
            |end: Option<&[f64]>, value: f64| end.is_none_or(|e| e.iter().any(|&k| k != value));
        if unclamped(knots.get(..=degree), lo) || unclamped(knots.get(count..), hi) {
            return Err(bad("spline knots must be clamped"));
        }
        for run in knots.chunk_by(|a, b| a == b) {
            let first = run.first().copied().unwrap_or(lo);
            let limit = degree + usize::from(first == lo || first == hi);
            if run.len() > limit {
                return Err(bad("invalid spline knot multiplicity"));
            }
        }
        Ok(degree)
    }

    /// Its parameter domain.
    pub(super) fn domain(&self) -> Result<[f64; 2]> {
        match (self.knots.first(), self.knots.last()) {
            (Some(&a), Some(&b)) => Ok([a, b]),
            _ => Err(bad("empty spline knots")),
        }
    }

    /// Every interior knot of `domain` raised to multiplicity `degree` in `grid` along
    /// `direction`, and the native spans that cover `domain`, in order.
    pub(super) fn spans(
        &mut self,
        grid: &mut Grid,
        direction: usize,
        domain: [f64; 2],
        budget: &mut Budget,
    ) -> Result<Vec<Span>> {
        let count = *grid
            .size
            .get(direction)
            .ok_or_else(|| bad("invalid spline axis"))?;
        if count <= self.degree || self.knots.len() != count + self.degree + 1 {
            return Err(bad("spline knots do not match the controls"));
        }
        let [lo, hi] = self.domain()?;
        let [start, end] = domain;
        if !(lo <= start && start < end && end <= hi) {
            return Err(bad("domain outside the spline"));
        }
        charge(budget, self.knots.len())?;
        let mut values = reserved(self.knots.len() + 2)?;
        values.push(start);
        values.extend(self.knots.iter().copied().filter(|&t| start < t && t < end));
        values.push(end);
        values.dedup();
        // Insertion at each retained span boundary extracts exactly the piece inside the
        // raw domain. It does not round the requested domain endpoint.
        for value in values.into_iter().filter(|&t| lo < t && t < hi) {
            let mut multiplicity = self.knots.partition_point(|&k| k <= value)
                - self.knots.partition_point(|&k| k < value);
            while multiplicity < self.degree {
                grid.insert(self, direction, value, budget)?;
                multiplicity += 1;
            }
        }
        charge(budget, self.knots.len())?;
        let count = *grid
            .size
            .get(direction)
            .ok_or_else(|| bad("invalid spline axis"))?;
        let mut spans = reserved(self.knots.len().min(MAX_SPANS))?;
        for (i, w) in self
            .knots
            .windows(2)
            .enumerate()
            .skip(self.degree)
            .take(count - self.degree)
        {
            let &[a, b] = w else {
                return Err(bad("invalid spline knots"));
            };
            if start <= a && a < b && b <= end {
                if spans.len() >= MAX_SPANS {
                    return Err(too_large());
                }
                spans.push(Span {
                    start: i - self.degree,
                    range: [a, b],
                });
            }
        }
        if spans.first().is_none_or(|span| span.range[0] != start)
            || spans.last().is_none_or(|span| span.range[1] != end)
            || spans
                .windows(2)
                .any(|p| matches!(p, [a, b] if a.range[1] != b.range[0]))
        {
            return Err(bad("spans do not cover the domain"));
        }
        Ok(spans)
    }
}

/// A tensor of homogeneous control enclosures, `U` varying fastest.
pub(super) struct Grid {
    size: [usize; 2],
    controls: Vec<Control>,
}

impl Grid {
    /// `size[0] × size[1]` controls, at most [`MAX_CONTROLS`].
    pub(super) fn new(size: [usize; 2], controls: Vec<Control>) -> Result<Self> {
        let count = size[0].checked_mul(size[1]).ok_or_else(too_large)?;
        if count > MAX_CONTROLS {
            return Err(too_large());
        }
        if count == 0 || count != controls.len() {
            return Err(bad("invalid control grid"));
        }
        Ok(Self { size, controls })
    }

    /// The control at `[i, j]`.
    pub(super) fn get(&self, at: [usize; 2]) -> Result<Control> {
        if at.iter().zip(self.size).any(|(&i, count)| i >= count) {
            return Err(bad("control index"));
        }
        self.controls
            .get(at[1] * self.size[0] + at[0])
            .copied()
            .ok_or_else(|| bad("control index"))
    }

    /// The `size` block of controls from `start` into `target`, `U` fastest.
    pub(super) fn copy_span(
        &self,
        start: [usize; 2],
        size: [usize; 2],
        target: &mut [Control],
    ) -> Result<()> {
        if size.contains(&0)
            || size[0].checked_mul(size[1]) != Some(target.len())
            || start
                .into_iter()
                .zip(size)
                .zip(self.size)
                .any(|((start, count), limit)| {
                    start.checked_add(count).is_none_or(|end| end > limit)
                })
        {
            return Err(bad("tile outside the control grid"));
        }
        for (i, out) in target.iter_mut().enumerate() {
            *out = self.get([start[0] + i % size[0], start[1] + i / size[0]])?;
        }
        Ok(())
    }

    /// Boehm's insertion of `knot` once along `direction`, in outward-rounded intervals.
    fn insert(
        &mut self,
        axis: &mut Axis,
        direction: usize,
        knot: f64,
        budget: &mut Budget,
    ) -> Result<()> {
        let mut size = self.size;
        let size_axis = size
            .get_mut(direction)
            .ok_or_else(|| bad("invalid spline axis"))?;
        *size_axis = size_axis.checked_add(1).ok_or_else(too_large)?;
        let count = size[0] * size[1];
        if count > MAX_CONTROLS || axis.knots.len() >= MAX_KNOTS {
            return Err(too_large());
        }
        charge(budget, 12 * count + axis.knots.len())?;
        let mut controls = reserved(count)?;
        let span = axis
            .knots
            .partition_point(|&k| k <= knot)
            .checked_sub(1)
            .ok_or_else(|| bad("knot outside the spline"))?;
        let degree = axis.degree;
        let mut alphas = [at(0.0); MAX_DEGREE];
        let first = (span + 1)
            .checked_sub(degree)
            .ok_or_else(|| bad("knot outside the spline"))?;
        for (i, a) in (first..=span).zip(&mut alphas) {
            let lo = *axis.knots.get(i).ok_or_else(|| bad("knot index"))?;
            let hi = *axis
                .knots
                .get(i + degree)
                .ok_or_else(|| bad("knot index"))?;
            if !(lo <= knot && knot <= hi && lo < hi) {
                return Err(bad("knot outside its span"));
            }
            *a = if knot == lo || knot == hi {
                at(f64::from(u8::from(knot == hi)))
            } else {
                let num = at(knot).sub_ulp(at(lo));
                let den = at(hi).sub_ulp(at(lo));
                num.div_ulp(den)
                    .meet(Ivl::new(0.0, 1.0))
                    .ok_or_else(|| bad("knot ratio outside the unit interval"))?
            };
        }
        for index in 0..count {
            let here = [index % size[0], index / size[0]];
            let i = *here
                .get(direction)
                .ok_or_else(|| bad("invalid spline axis"))?;
            if i + degree <= span {
                controls.push(self.get(here)?);
                continue;
            }
            let mut previous = here;
            *previous
                .get_mut(direction)
                .ok_or_else(|| bad("invalid spline axis"))? =
                i.checked_sub(1).ok_or_else(|| bad("control index"))?;
            let before = self.get(previous)?;
            controls.push(if i > span {
                before
            } else {
                let after = self.get(here)?;
                let alpha = *alphas.get(i - first).ok_or_else(|| bad("knot index"))?;
                let beta = at(1.0).sub_ulp(alpha);
                let mut blended = [at(0.0); 4];
                for (out, (before, after)) in blended.iter_mut().zip(before.into_iter().zip(after))
                {
                    // Unit weights and equal coordinates are fixed by this convex blend, even
                    // if the knot ratio is unrepresentable.
                    let hull = before.hull(after);
                    *out = before
                        .mul_ulp(beta)
                        .add_ulp(after.mul_ulp(alpha))
                        .meet(hull)
                        .unwrap_or(hull);
                }
                blended
            });
        }
        axis.knots.try_reserve(1).map_err(|_| too_large())?;
        axis.knots.insert(span + 1, knot);
        self.size = size;
        self.controls = controls;
        Ok(())
    }
}
