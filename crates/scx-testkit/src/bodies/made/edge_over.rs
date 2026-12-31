// Written for solidcorex. Apache-2.0.
//! A straight edge written over a parameter of any scale.

use std::sync::Arc;

use scx_brep::{Brep, Document, EdgeId, EdgeShape, Face, UseGeom};
use scx_curve::{Curve, Curve2};
use scx_num::extent1d::Extent1d;
use scx_nurbs::{KnotVector, NurbsCurve};

/// `body` with its straight edge `edge`, and the edge's pcurves, as splines over `[0, s]` through the ends they had: of
/// degree 1, which run at the length over `s`, or where `rests` of degree 2, which slow down to a derivative of 0 at `s`.
///
/// `None` for an edge that is no curve, an `s` that is no scale, and a body that does not finish.
#[must_use]
pub fn edge_over(body: &Brep, edge: EdgeId, s: f64, rests: bool) -> Option<Brep> {
    let over = Extent1d::new(0.0, s)?;
    let (degree, knots) = if rests {
        (2, vec![0.0, 0.0, 0.0, s, s, s])
    } else {
        (1, vec![0.0, 0.0, s, s])
    };
    let knots = KnotVector::new(degree, knots).ok()?;
    let mut draft = body.clone().edit();
    let shape = &mut draft.edge_mut(edge)?.shape;
    let EdgeShape::Curve { curve, interval } = shape else {
        return None;
    };
    let at = |t: f64| {
        let p = curve.point(t);
        [p.x, p.y, p.z]
    };
    let line = poles(at(interval.min()), at(interval.max()), rests);
    let curve = NurbsCurve::new(knots.clone(), line, None).ok()?;
    let curve = Curve::Nurbs(Arc::new(curve));
    *shape = EdgeShape::Curve {
        curve,
        interval: over,
    };
    for face in body.faces().map(Face::id) {
        let uses = draft.face_mut(face)?.loops.iter_mut();
        for u in uses.flat_map(|l| &mut l.uses).filter(|u| u.edge == edge) {
            let UseGeom::Pcurve { curve, interval } = &u.geom else {
                return None;
            };
            let at = |t: f64| {
                let p = curve.point(t);
                [p.x, p.y]
            };
            let line = poles(at(interval.min()), at(interval.max()), rests);
            let curve = NurbsCurve::new(knots.clone(), line, None).ok()?;
            u.geom = UseGeom::Pcurve {
                curve: Curve2::Nurbs(Arc::new(curve)),
                interval: over,
            };
        }
    }
    Some(draft.finish(&Document::default()).ok()?.0)
}

/// The poles of the way from `p` to `q`, the last twice where it `rests` there.
fn poles<const D: usize>(p: [f64; D], q: [f64; D], rests: bool) -> Vec<[f64; D]> {
    if rests { vec![p, q, q] } else { vec![p, q] }
}
