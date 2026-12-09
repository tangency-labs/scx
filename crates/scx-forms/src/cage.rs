// Written for solidcorex. Apache-2.0.
// Ported from solidcore `solidcore/crates/solidcore-ops/src/form_cage.rs` (pin 08ddd4cd09), which has no upstream.
// Changes: the cage itself is scx-forms-model's (PF2556), re-exported here; only the ops'
// cubic tensor fit, which builds a NURBS surface, stays in this crate.
//! Control cages: scx-forms-model's [`scx_forms_model::cage`] (primitives, offsets, ruled
//! strips, [`extrusion`], [`projection`]), re-exported, and the cubic tensor fit
//! ([`fit_cubic_tensor`]).

use scx_num::vector3d::Point3;
use scx_nurbs_surface::{Net, NurbsSurface};

use crate::error::{Result, invalid};

pub use scx_forms_model::cage::*;

/// `v / |v|`, or `None` for a vector not finite or too short (the pin's `unit` and
/// `VecExt::normalized`, one implementation with [`crate::curves::segment_direction`]).
pub(crate) use scx_forms_model::segment_direction as unit;

/// The fewest and most parameters per axis of a cubic tensor fit (the pin's `4..=65`).
const TENSOR_PARAMETERS: core::ops::RangeInclusive<usize> = 4..=65;

/// The cubic surface through a complete square grid of samples, the same parameters on both
/// axes (the pin's ops `fit_cubic_tensor` and `spline_interpolation::cubic_tensor`, whose
/// averaged knots are [`scx_nurbs_surface::fit::interpolate`]'s). `samples` are in net
/// order, row `i` the `u` index (the pin's V-fast order).
///
/// # Errors
///
/// [`crate::FormsError::Invalid`] for an incomplete grid or one of more than 65 or fewer than 4
/// parameters a side, [`crate::FormsError::Interpolation`] where the fit refuses the parameters.
pub fn fit_cubic_tensor(samples: &[Point3], parameters: &[f64]) -> Result<NurbsSurface<3>> {
    let n = parameters.len();
    if !TENSOR_PARAMETERS.contains(&n) || n.checked_mul(n) != Some(samples.len()) {
        return Err(invalid(
            "cage",
            "a cubic tensor fit requires a complete bounded grid",
        ));
    }
    let grid = Net::new(n, n, samples.iter().map(|p| p.to_array()).collect())?;
    Ok(scx_nurbs_surface::fit::interpolate(
        &grid,
        parameters,
        parameters,
        (3, 3),
    )?)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The pin's `spline_interpolation::cubic_tensor_reproduces_an_affine_patch_and_keeps_axis_order`,
    /// over the ops `fit_cubic_tensor`: controls in net order, row `i` the `u` index.
    #[test]
    fn cubic_tensor_reproduces_an_affine_patch_and_keeps_axis_order() {
        use scx_nurbs_surface::ParamAxis;
        let parameter = [0.0, 0.25, 0.75, 1.0];
        let at = |u: f64, v: f64| Point3::new(u, 2.0 * v, 3.0 * u - v);
        let samples: Vec<_> = parameter
            .into_iter()
            .flat_map(|u| parameter.map(|v| at(u, v)))
            .collect();
        let fit = fit_cubic_tensor(&samples, &parameter).unwrap();
        for axis in [ParamAxis::U, ParamAxis::V] {
            assert_eq!(
                fit.knot_vector(axis).knots(),
                [0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]
            );
        }
        for i in 0..4 {
            for j in 0..4 {
                let control = fit.points().get(i, j).unwrap();
                let expected = at(f64::from(i as u8) / 3.0, f64::from(j as u8) / 3.0);
                assert!((Point3::from(*control) - expected).length() < 1e-12);
            }
        }
        assert!(fit_cubic_tensor(&samples[1..], &parameter).is_err());
        assert!(fit_cubic_tensor(&samples[..9], &parameter[..3]).is_err());
    }
}
