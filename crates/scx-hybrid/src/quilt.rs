// Written for solidcorex. Apache-2.0.
//! Turn an immutable certified height mesh into one tensor-product surface.
//! Simple interior knots give a shared tangent across biquadratic spans.
//! The quilt is C1 in both directions. No solid is inferred.
mod field;
mod panels;

pub use field::{CapField, graph_between_caps};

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
    // Root enclosures between successive transverse controls.
    source_blocks: Net<Ivl>,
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
    let (nu, nv) = (nx / 2 + 2, ny / 2 + 2);
    // Keep both ends and all odd samples. Between consecutive retained
    // controls lie either one or two source intervals on each axis.
    let index = |i: usize, n: usize| (2 * i).saturating_sub(1).min(n - 1);
    charge(budget, stop, (nx * ny) as u64)?;
    let mut net_points = Vec::with_capacity(nu * nv);
    let mut blocks = Vec::with_capacity((nu - 1) * (nv - 1));
    for u in 0..nu {
        charge(budget, stop, 0)?;
        let i = index(u, nx);
        for v in 0..nv {
            let j = index(v, ny);
            let p = *points.get(i * ny + j).ok_or(Error::Defect)?;
            net_points.push(axis.cyclic_from_last(p));
            if u == 0 || v == 0 {
                continue;
            }
            charge(budget, stop, 1)?;
            let mut range = *sheet.brackets().get(i * ny + j).ok_or(Error::Defect)?;
            for r in index(u - 1, nx)..=i {
                for c in index(v - 1, ny)..=j {
                    range = range.hull(*sheet.brackets().get(r * ny + c).ok_or(Error::Defect)?);
                }
            }
            blocks.push(range);
        }
    }
    let net = Net::new(nu, nv, net_points).map_err(|_| Error::Defect)?;
    let source_blocks = Net::new(nu - 1, nv - 1, blocks).map_err(|_| Error::Defect)?;
    let mut bound = 0_f64;
    let mut heights = [f64::INFINITY, f64::NEG_INFINITY];
    // Each span projects inside its 3 x 3 active control rectangle.
    // Its four blocks contain all underlying cells even on unequal grids.
    for u in 0..nu - 2 {
        for v in 0..nv - 2 {
            charge(budget, stop, 1)?;
            let mut range = *source_blocks.get(u, v).ok_or(Error::Defect)?;
            for r in u..=u + 1 {
                for c in v..=v + 1 {
                    range = range.hull(*source_blocks.get(r, c).ok_or(Error::Defect)?);
                }
            }
            for r in u..=u + 2 {
                for c in v..=v + 2 {
                    let p = *net.get(r, c).ok_or(Error::Defect)?;
                    range = range.hull(Ivl::from(axis.cyclic_to_last(p)[2]));
                }
            }
            heights = [heights[0].min(range.lo), heights[1].max(range.hi)];
            bound = bound.max((range.hi - range.lo).next_up());
            if bound > allowance {
                return Err(Error::Unknown);
            }
        }
    }
    let surface =
        NurbsSurface::new(knots(nx)?, knots(ny)?, net, None).map_err(|_| Error::Unknown)?;
    charge(budget, stop, 0)?;
    Ok(Quilt {
        axis,
        surface,
        bound,
        upward: sheet.upward(),
        heights,
        source_blocks,
    })
}
