// Written for solidcorex. Apache-2.0.
//! Turn an immutable certified height mesh into one tensor-product surface.
//! Simple interior knots give a shared tangent across biquadratic spans.
//! The quilt is C1 in both directions. No solid is inferred.
mod panels;

use scx_field::{Error, charge};
use scx_field_mesh::sheet::Sheet;
use scx_num::{
    budget::{Budget, Stop},
    interval::Ivl,
    vector3d::Axis,
};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};

/// A spline graph with a two-sided bound to the original zero set inside
/// the sheet domain. Coordinates and the error are in millimetres.
pub struct Quilt {
    axis: Axis,
    surface: NurbsSurface<3>,
    bound: f64,
    upward: bool,
    // Includes the source brackets and all active control heights.
    heights: [f64; 2],
    // Same enclosure per knot rectangle in row-major order.
    span_heights: Vec<Ivl>,
}

impl Quilt {
    /// Height axis of the source sheet. The transverse order is given by
    /// [`Axis::cyclic_to_last`].
    #[must_use]
    pub const fn height_axis(&self) -> Axis {
        self.axis
    }

    /// Surface in model coordinates. The U and V domains run from zero to the corresponding span count.
    #[must_use]
    pub const fn surface(&self) -> &NurbsSurface<3> {
        &self.surface
    }
    /// Upper bound on height separation over the transverse rectangle.
    #[must_use]
    pub const fn bound(&self) -> f64 {
        self.bound
    }
    /// Bound the maximum height separation from the supplied graph
    /// `z = a + bx + cy + dxy` in local coordinates `[x, y, z]` given by
    /// [`Axis::cyclic_to_last`], over the full rectangle. This comparison
    /// does not establish that a given field represents that graph.
    ///
    /// The quilt has unit weights, x depends only on u and y only on v.
    /// By partition of unity and distributivity, evaluating a bilinear
    /// function at its XY controls gives the exact tensor coefficients
    /// of the composed function. The residual is thus a convex combination
    /// of the coefficient differences. Enclose each with interval arithmetic.
    ///
    /// # Errors
    ///
    /// Nonfinite input, overflow, exhausted work or cancellation.
    pub fn bilinear_error(
        &self,
        coefficients: [f64; 4],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<f64, Error> {
        if !coefficients.into_iter().all(f64::is_finite) {
            return Err(Error::Invalid);
        }
        let [a, b, c, d] = coefficients.map(Ivl::from);
        let mut worst = 0_f64;
        for &point in self.surface.points().points() {
            charge(budget, stop, 1)?;
            let [x, y, z] = self.axis.cyclic_to_last(point).map(Ivl::from);
            let base = a.add_ulp(b.mul_ulp(x));
            let slope = c.add_ulp(d.mul_ulp(x));
            let residual = z.sub_ulp(base.add_ulp(slope.mul_ulp(y)));
            if !residual.is_finite() {
                return Err(Error::Unknown);
            }
            worst = worst.max(residual.mag());
        }
        Ok(worst)
    }

    /// True if the UV cross product points toward positive field values.
    #[must_use]
    pub const fn upward(&self) -> bool {
        self.upward
    }
}

fn knots(n: usize) -> Result<KnotVector, Error> {
    let end = (n - 1) / 2;
    let mut k = vec![0.; 3];
    for i in 1..end {
        k.push(i as f64);
    }
    k.extend([end as f64; 3]);
    KnotVector::new(2, k).map_err(|_| Error::Defect)
}

/// Fit sampled heights with one clamped biquadratic spline.
/// For the scalar quadratic through a, m, b the middle Bernstein coefficient
/// is 2m - (a+b)/2. Keep these handles and the endpoints. Simple interior
/// knots replace internal joins by adjacent handle averages, so the
/// surface need not interpolate internal samples.
/// The proof uses the actual stored coefficients, including rounding.
///
/// # Errors
///
/// Invalid allowance, nonfinite control points, insufficient allowance,
/// construction failure, exhausted budget or cancellation.
pub fn quilt(
    sheet: &Sheet,
    allowance: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Quilt, Error> {
    if !allowance.is_finite() || allowance <= 0. {
        return Err(Error::Invalid);
    }
    let [nx, ny] = sheet.shape();
    charge(budget, stop, (nx * ny) as u64)?;
    let axis = sheet.height_axis();
    let mut points: Vec<_> = sheet
        .mesh()
        .vertices
        .iter()
        .map(|&p| axis.cyclic_to_last(p))
        .collect();
    for stride in [1, ny] {
        for i in 0..nx {
            for j in 0..ny {
                if (if stride == 1 { j } else { i }) % 2 == 0 {
                    continue;
                }
                charge(budget, stop, 1)?;
                let k = i * ny + j;
                let z = |k: usize| points.get(k).map(|p| p[2]).ok_or(Error::Defect);
                let m = z(k)?;
                let control = m + (m - z(k - stride)?.midpoint(z(k + stride)?));
                if !control.is_finite() {
                    return Err(Error::Unknown);
                }
                points.get_mut(k).ok_or(Error::Defect)?[2] = control;
            }
        }
    }
    let mut bound = 0_f64;
    let mut heights = [f64::INFINITY, f64::NEG_INFINITY];
    let mut span_heights = Vec::new();
    // The two XY control sequences strictly increase and are independent.
    // The active control indices on span i/2 are i-1, i+1, i+3 in
    // the original grid, clamped at the endpoints. Their XY rectangle
    // contains the whole span even for unequal row and column spacing.
    // Include all source cells in that rectangle, not just the central four.
    for i in (0..nx - 1).step_by(2) {
        for j in (0..ny - 1).step_by(2) {
            charge(budget, stop, 1)?;
            let mut lo = f64::INFINITY;
            let mut hi = f64::NEG_INFINITY;
            for r in i.saturating_sub(1)..=(i + 3).min(nx - 1) {
                for c in j.saturating_sub(1)..=(j + 3).min(ny - 1) {
                    let k = r * ny + c;
                    let z = points.get(k).ok_or(Error::Defect)?[2];
                    let root = sheet.brackets().get(k).ok_or(Error::Defect)?;
                    lo = lo.min(z).min(root.lo);
                    hi = hi.max(z).max(root.hi);
                }
            }
            span_heights.push(Ivl::new(lo, hi));
            heights = [heights[0].min(lo), heights[1].max(hi)];
            bound = bound.max((hi - lo).next_up());
            if bound > allowance {
                return Err(Error::Unknown);
            }
        }
    }
    charge(budget, stop, (nx * ny) as u64)?;
    let keep = |i: usize, n: usize| i == 0 || i + 1 == n || i % 2 == 1;
    let mut net_points = Vec::new();
    for (i, row) in points.chunks_exact(ny).enumerate() {
        charge(budget, stop, 0)?;
        if keep(i, nx) {
            for (j, &p) in row.iter().enumerate() {
                if keep(j, ny) {
                    net_points.push(axis.cyclic_from_last(p));
                }
            }
        }
    }
    let net = Net::new(nx / 2 + 2, ny / 2 + 2, net_points).map_err(|_| Error::Defect)?;
    let surface =
        NurbsSurface::new(knots(nx)?, knots(ny)?, net, None).map_err(|_| Error::Unknown)?;
    charge(budget, stop, 0)?;
    Ok(Quilt {
        axis,
        surface,
        bound,
        upward: sheet.upward(),
        heights,
        span_heights,
    })
}
