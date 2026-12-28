// Written for solidcorex (docs/research/88-pin-port-inventory.md, PF5146). Apache-2.0.
//! A held chamfer is built and cut on its net. Both the blend operation and exchange
//! can read its closed form with the same proof over the finished face.

use std::sync::Arc;

use scx_brep::Face;
use scx_brep::op::Cx;
use scx_num::budget::Budget;
use scx_num::interval::round_up;
use scx_num::units::{Accuracy, Length};
use scx_nurbs::Approach;
use scx_surface::certificate::{Analytic, Proof, on_analytic};
use scx_surface::{Definition, Surface};

/// The closed form face `f`'s blend net keeps (PF5146) with the proved bound of the
/// face's distance from it; `None` for a face that is not a held chamfer's net on two lines
/// and where the net is not proved within the approximation tolerance of its closed form.
#[must_use]
pub fn kept_chamfer(f: Face<'_>, cx: &Cx<'_>) -> Option<(Surface, Length)> {
    let Surface::Procedural(p) = f.surface() else {
        return None;
    };
    let Definition::Blend(b) = p.definition() else {
        return None;
    };
    let surface = b.kept()?;
    let bound = spline_on_analytic(f, &surface, cx)?;
    Some((surface, bound))
}

/// The proved bound of the distance of spline face `f` from `to`, where it is within the
/// approximation tolerance of it and has the same side out. A NURBS face is read over its
/// `uv` box; a procedural one (a blend's net, row `PF5146`) by its net there, the gap of
/// its points from the net's ([`scx_surface::Procedural::net_pad`], 0 for a blend's placed
/// net) added to the bound. Any other kind, and a net that states an estimate: `None`.
#[must_use]
pub fn spline_on_analytic(f: Face<'_>, to: &Surface, cx: &Cx<'_>) -> Option<Length> {
    let kind = Analytic::of(to)?;
    let region = f.uv_box()?;
    let (whole, pad) = match f.surface() {
        Surface::Nurbs(_) => (f.surface().clone(), 0.0),
        Surface::Procedural(p) => {
            // an estimate bounds nothing, in any mode (row PF7071): no caller asks of an offset
            if p.pad_is_estimate() {
                return None;
            }
            let (net, pad) = p.net_over(&region)?;
            (Surface::Nurbs(Arc::clone(net)), pad)
        }
        _ => return None,
    };
    let Surface::Nurbs(piece) = whole.restrict(region).ok()? else {
        return None;
    };
    let tol = Accuracy::new(cx.doc.resolution().approx())?;
    let mut budget = Budget::new(1 << 20);
    let Proof::Proved { bound } = on_analytic(&piece, &kind, tol, &mut budget, cx.stop).ok()?
    else {
        return None;
    };
    let bound = if pad > 0.0 {
        Length::from_mm(round_up(bound.mm() + pad))
    } else {
        bound
    };
    let (mid, side) = (region.evaluate(0.5, 0.5), [Approach::Above; 2]);
    let foot = to
        .invert(f.surface().point(mid), None, None, &mut budget, cx.stop)
        .ok()?;
    let (n, m) = (
        f.surface().normal(mid, side)?,
        to.normal(foot.foot().at, side)?,
    );
    (n.as_vec().dot(m.as_vec()) > 0.0).then_some(bound)
}
