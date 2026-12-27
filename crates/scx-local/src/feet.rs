// Written for solidcorex. Apache-2.0.
//! The feet a replacement's plan has found on NURBS curves, kept for the plan (research 87
//! `QK1`).
//!
//! A plan inverts one edge curve at one vertex point from several places (the edge, the
//! vertex's nearest piece, the contact and the turn test): in the slowest moves 72 of 96
//! inversions repeat one before. The search is deterministic, so a repeat of the same curve,
//! point and domain has the same answer; it is returned from here, bit for bit. Only answers
//! are kept: a search that failed (its budget spent, stopped) runs again when asked again.

use std::sync::Arc;

use scx_curve::{Curve, CurveError};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::invert::{Foot, Inversion};
use scx_num::vector3d::Point3;

/// One kept answer: the curve (held, so its allocation stays its own while kept), the
/// query's bits and the foot.
struct Kept {
    curve: Curve,
    point: [u64; 3],
    domain: Option<[u64; 2]>,
    foot: Inversion,
}

/// The feet found on NURBS curves during one plan.
#[derive(Default)]
pub(crate) struct Feet {
    kept: Vec<Kept>,
}

fn same(a: &Curve, b: &Curve) -> bool {
    match (a, b) {
        (Curve::Nurbs(x), Curve::Nurbs(y)) => Arc::ptr_eq(x, y) || x == y,
        _ => false,
    }
}

impl Feet {
    /// [`Curve::invert_within`], answered from the kept feet when the same NURBS curve,
    /// point and domain were asked before.
    pub(crate) fn invert(
        &mut self,
        curve: &Curve,
        p: Point3,
        domain: Option<&Extent1d>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Inversion, CurveError> {
        if !matches!(curve, Curve::Nurbs(_)) {
            return curve.invert_within(p, domain, budget, stop);
        }
        let point = [p.x.to_bits(), p.y.to_bits(), p.z.to_bits()];
        let dom = domain.map(|d| [d.min().to_bits(), d.max().to_bits()]);
        if let Some(k) = self
            .kept
            .iter()
            .find(|k| k.point == point && k.domain == dom && same(&k.curve, curve))
        {
            return Ok(k.foot);
        }
        let foot = curve.invert_within(p, domain, budget, stop)?;
        self.kept.push(Kept {
            curve: curve.clone(),
            point,
            domain: dom,
            foot,
        });
        Ok(foot)
    }
    /// The nearest point of `curve` to `p` ([`Self::invert`]), `None` where the curve has no
    /// inversion. A search that was stopped or ran out has not looked, so it is an error and
    /// never `None`.
    pub(crate) fn nearest(
        &mut self,
        curve: &Curve,
        p: Point3,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Foot>, CurveError> {
        match self.invert(curve, p, None, budget, stop) {
            Ok(i) => Ok(Some(i.into_foot())),
            Err(e @ (CurveError::Stopped | CurveError::Exhausted(_))) => Err(e),
            Err(_) => Ok(None),
        }
    }
}
