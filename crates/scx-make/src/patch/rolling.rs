// Written for solidcorex. Apache-2.0.
//! The field of a ball rolling along a side ([`Neighbour::Ball`]), read from what the caller gave
//! and nothing made from it: the side's own curve `R` less the centre's cubic `c`, at one
//! parameter.
//!
//! The patch's boundary is not quite that curve: its ends are the loop's corners, halfway to
//! the next side's, and its middle a rounded cut. A normal taken at the patch's own point would
//! be of another field, which on a small ball may lean from this one by as much as is allowed.
//! So the patch is proved against `R - c` itself, the field the caller proves its round against:
//! the two angles add with nothing left between them.

use scx_algo::bernstein::{Bernstein2, Bounded, Bounded3, Poly3};
use scx_num::certified::gamma;
use scx_num::vector3d::{Point3, Vec3};

use super::{H, Neighbour, PatchError, Side, defect, homogeneous};

/// The field along a side beside a ball, over the side's own parameter from 0 to 1 in the
/// loop's direction.
#[derive(Debug, Clone)]
pub(super) struct Rolling {
    /// The side's homogeneous control points, one Bezier piece.
    rail: Vec<H>,
    /// The centre's cubic.
    centre: [Point3; 4],
}

impl Rolling {
    /// The field of `side` beside `nb`, already turned the loop's way: `None` where `nb` is no
    /// ball, or the side is not one Bezier piece with equal end weights. Unequal ones are put in
    /// standard form at another parameter than the centre's ([`super::standard`]).
    pub(super) fn new(side: &Side, nb: &Neighbour) -> Result<Option<Self>, PatchError> {
        let Neighbour::Ball { centre } = *nb else {
            return Ok(None);
        };
        let rail = homogeneous(&side.rail)?.points().to_vec();
        let one = side.rail.knots().len() == 2 * rail.len();
        let level = matches!((rail.first(), rail.last()), (Some(a), Some(b)) if a[3] == b[3]);
        Ok((one && level).then_some(Self { rail, centre }))
    }

    /// `R - c` at the parameter `t`, not of unit length.
    pub(super) fn at(&self, t: f64) -> Result<Vec3, PatchError> {
        let rail = |f: fn(&H) -> f64| polar(self.rail.iter().map(f).collect(), t, t, 0);
        let part = |f: fn(&Point3) -> f64| polar(self.centre.iter().map(f).collect(), t, t, 0);
        let w = rail(|p| p[3])?;
        Ok(Vec3::new(
            rail(|p| p[0])? / w - part(|c| c.x)?,
            rail(|p| p[1])? / w - part(|c| c.y)?,
            rail(|p| p[2])? / w - part(|c| c.z)?,
        ))
    }

    /// `w R - w c` over `[a, b]` of the parameter as a polynomial with its rounding bound,
    /// `w` the side's weight, above zero: the field's direction.
    pub(super) fn over(&self, a: f64, b: f64) -> Result<Bounded3, PatchError> {
        let bern = |_| defect("a Bernstein operation");
        let cut = |c: Vec<f64>| -> Result<Bounded, PatchError> {
            let n = c.len().saturating_sub(1);
            let big = c.iter().fold(0.0_f64, |m, x| m.max(x.abs()));
            let k = (0..=n)
                .map(|j| polar(c.clone(), a, b, j))
                .collect::<Result<Vec<f64>, _>>()?;
            // each of `n` rounds takes a difference, two products and a sum of terms no larger
            // than `big`; the parameters themselves, and the weight times the point the side is
            // evaluated from, are off by a rounding
            Ok(Bounded {
                f: Bernstein2::new(0, n, k).map_err(bern)?,
                err: gamma(8 * n + 4) * big * (1.0 + gamma(4)) + f64::MIN_POSITIVE,
            })
        };
        let rail = |f: fn(&H) -> f64| cut(self.rail.iter().map(f).collect());
        let part = |f: fn(&Point3) -> f64| cut(self.centre.iter().map(f).collect());
        let c = Poly3::new(part(|c| c.x)?, part(|c| c.y)?, part(|c| c.z)?);
        Poly3::new(rail(|p| p[0])?, rail(|p| p[1])?, rail(|p| p[2])?)
            .sub(&c.mul_each(&rail(|p| p[3])?).map_err(bern)?)
            .map_err(bern)
    }
}

/// The blossom of the Bezier coefficients `c` at `b` taken `j` times and `a` the rest: the
/// `j`th coefficient over `[a, b]`.
fn polar(mut c: Vec<f64>, a: f64, b: f64, j: usize) -> Result<f64, PatchError> {
    for round in 0..c.len().saturating_sub(1) {
        let t = if round < j { b } else { a };
        c = c
            .windows(2)
            .filter_map(|w| match *w {
                [x, y] => Some((1.0 - t) * x + t * y),
                _ => None,
            })
            .collect();
    }
    c.first().copied().ok_or(defect("a curve without points"))
}
