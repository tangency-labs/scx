// Written for solidcorex. Apache-2.0.
//! The lab's turned solids (PF7134, [`scx_lab::revolved`]) on the pin: the profile's pieces as
//! `solidcore_ops::sweep::Curve`s placed in the solid's half plane ([`Revolved::frame`], the
//! same numbers scx gets), the arcs of one circle joined (`sweep::join_profile_arcs`, as
//! SolidCraft's Revolve feature does by default) and turned a full turn by
//! `solidcore_ops::sweep::revolve`, capped. Built in world coordinates.

use scx_lab::revolved::{Revolved, Turned};
use scx_num::math::Affine;
use scx_num::vector3d::Vec3;
use solidcore_ops as ops;
use solidcore_ops::Body;

/// `r` built on the pin in world coordinates.
///
/// # Errors
///
/// [`ops::Error::Argument`] for a degenerate frame or a profile that makes no region; the
/// pin's joining's and revolve's errors.
pub fn make(r: &Revolved) -> ops::Result<Body> {
    let f = r.frame().ok_or(ops::Error::Argument)?;
    let pieces = r.profile.pieces().ok_or(ops::Error::Argument)?;
    let profile = ops::sweep::join_profile_arcs(&crate::swept::placed(pieces, &f))?;
    ops::sweep::revolve(
        &profile,
        f.origin().to_array(),
        f.y().as_vec().to_array(),
        2.0 * core::f64::consts::PI,
        true,
    )
}

/// The turn `t` as the pin's matrix.
/// `None` for an axis with no direction.
#[must_use]
pub fn matrix(t: &Turned) -> Option<[[f64; 4]; 4]> {
    t.map().map(|m| rows(&m))
}

/// `m` as the pin's matrix: its rows the images of the axes and of the origin.
pub(crate) fn rows(m: &Affine) -> [[f64; 4]; 4] {
    let row = |v: Vec3, w: f64| [v.x, v.y, v.z, w];
    [
        row(m.x_axis(), 0.0),
        row(m.y_axis(), 0.0),
        row(m.z_axis(), 0.0),
        row(m.translation_part(), 1.0),
    ]
}
