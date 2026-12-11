// Written for solidcorex. Apache-2.0.
//! The general case: a NURBS surface of degree 1 in `t` (module docs of [`super`]).

use scx_brep::FaceId;
use scx_brep::op::Cx;
use scx_nurbs::{CompatibleCurves, KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis, closure};

use super::{Join, RuledError, RuledRefusal, RuledSide, Which};
use crate::Made;
use crate::face_nurbs::nurbs_sheet;
use crate::nurbs_form::{FormFault, exact_form};

const fn defect(why: &'static str) -> RuledError {
    RuledError::Defect { why }
}

/// The exact NURBS form of `side` ([`crate::nurbs_form::exact_form`]), its faults as this
/// constructor's errors.
fn form(side: &RuledSide, which: Which) -> Result<NurbsCurve<3>, RuledError> {
    exact_form(&side.curve, side.interval).map_err(|f| match f {
        FormFault::Nurbs(e) => RuledError::Compatible(e),
        FormFault::Interval => RuledError::Refused(RuledRefusal::Interval(which)),
    })
}

pub(super) fn ruled(
    a: &RuledSide,
    b: &RuledSide,
    join: Join,
    cx: &mut Cx<'_>,
) -> Result<Made<FaceId>, RuledError> {
    let fa = form(a, Which::First)?;
    let mut fb = form(b, Which::Second)?;
    if join == Join::Reversed {
        fb = fb.reversed();
    }
    let both = CompatibleCurves::from_curves(&[fa, fb]).map_err(RuledError::Compatible)?;
    let (Some(ca), Some(cb)) = (both.curve(0), both.curve(1)) else {
        return Err(defect("two compatible sections"));
    };
    let mut points = Vec::with_capacity(2 * ca.points().len());
    for (p, q) in ca.points().iter().zip(cb.points()) {
        points.push(*p);
        points.push(*q);
    }
    let weights = match (ca.weights(), cb.weights()) {
        (Some(wa), Some(wb)) => {
            let mut w = Vec::with_capacity(2 * wa.len());
            for (p, q) in wa.iter().zip(wb) {
                w.push(*p);
                w.push(*q);
            }
            Some(w)
        }
        _ => None,
    };
    let rows = ca.points().len();
    let net_err = RuledError::Surface;
    let net = Net::new(rows, 2, points).map_err(net_err)?;
    let wnet = match weights {
        Some(w) => Some(Net::new(rows, 2, w).map_err(RuledError::Surface)?),
        None => None,
    };
    let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).map_err(RuledError::Compatible)?;
    let surface =
        NurbsSurface::new(ca.knot_vector().clone(), kv, net, wnet).map_err(RuledError::Surface)?;
    // The sides `t = 0` and `t = 1` one curve within the zone, proved on the net: every ruling
    // is a point and the surface has no area (the pin refuses it too, a kernel status).
    let zone = cx.doc.resolution().zone().mm();
    if closure::ends_within(&surface, ParamAxis::V, zone) {
        return Err(RuledError::Refused(RuledRefusal::NoArea));
    }
    // The sheet of the whole surface: its boundary curves the surface's own iso curves, exact,
    // and a ruling at an end where the two sides meet (within the zone, proved on its two
    // control points) a pole, a collapsed edge at one vertex, as the pin's face drops that
    // degenerate side (`CreateFaceFromSurface` on the ruled surface's whole box).
    nurbs_sheet(surface, None, cx).map_err(RuledError::Make)
}
