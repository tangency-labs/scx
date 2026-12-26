// Written for solidcorex. Apache-2.0.
//! Alternative fits for missing pcurves on an open spline patch.
//!
//! A generated line's origin and rate can round so its exact endpoint runs
//! outside the patch even though both evaluated ends lie on it. Fitting a
//! spline through points on a side can also put control points beyond it.
//! Neither is a reason to shorten the stored trim's reach. Try a new fit
//! with the same endpoints and certify it against the unchanged 3-D edge.

use std::collections::BTreeSet;
use std::sync::Arc;

use scx_brep::{Draft, EdgeShape, EdgeUse, FittedUse, UseGeom, Written};
use scx_curve::{Curve, Curve2};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Cert, Claim, Method, Reads, Recorded};
use scx_num::extent2d::Extent2d;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::Point2;
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::ParamAxis;
use scx_surface::{Aim, Surface, pcurve_edge_gap};

use super::FaceIn;

fn inside(g: &UseGeom, d: Extent2d) -> bool {
    g.stays(ParamAxis::U, d.x_min(), true)
        && g.stays(ParamAxis::U, d.x_max(), false)
        && g.stays(ParamAxis::V, d.y_min(), true)
        && g.stays(ParamAxis::V, d.y_max(), false)
}

/// Constrain one coordinate of a polynomial spline. Demand a strictly
/// monotone control polygon in the other, so the result is a graph and
/// cannot double back. Both ends must be in the patch already.
fn graph(pc: &NurbsCurve<2>, d: Extent2d) -> Option<NurbsCurve<2>> {
    let mut points = pc.points().to_vec();
    let (a, b) = (*points.first()?, *points.last()?);
    let (axis, lo, hi) = if points.iter().any(|&[u, _]| u < d.x_min() || u > d.x_max()) {
        (ParamAxis::U, d.x_min(), d.x_max())
    } else {
        (ParamAxis::V, d.y_min(), d.y_max())
    };
    let along = |p: &[f64; 2]| match axis {
        ParamAxis::U => p[1],
        ParamAxis::V => p[0],
    };
    let increasing = along(&a) < along(&b);
    if !points.array_windows::<2>().all(|[p, q]| {
        if increasing {
            along(p) < along(q)
        } else {
            along(p) > along(q)
        }
    }) {
        return None;
    }
    // Restrict the alternative to a side the original fit already meets at
    // an end. A curve bowing outside between two interior ends stays as is.
    let (p, q) = match axis {
        ParamAxis::U => (a[0], b[0]),
        ParamAxis::V => (a[1], b[1]),
    };
    for [x, y] in &mut points {
        let t = match axis {
            ParamAxis::U => x,
            ParamAxis::V => y,
        };
        let new = t.clamp(lo, hi);
        if new != *t && new != p && new != q {
            return None;
        }
        *t = new;
    }
    NurbsCurve::new(pc.knot_vector().clone(), points, None).ok()
}

/// A candidate must prove both exact containment and the full edge gap.
/// Even a successful fit gets a fresh proof after its controls change.
fn candidate(
    u: &EdgeUse,
    surface: &Surface,
    edge: &Curve,
    d: Extent2d,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<(UseGeom, Recorded)> {
    let UseGeom::Pcurve { curve, interval } = &u.geom else {
        return None;
    };
    let (lo, hi) = (interval.min(), interval.max());
    let ends = [curve.point(lo), curve.point(hi)];
    if !ends
        .iter()
        .all(|&p| p.is_finite() && d.contains_point(p, 0.0))
        || ends[0] == ends[1]
    {
        return None;
    }
    // A use with a recorded gap keeps at least that accuracy.
    let mut aim = res.approx().mm();
    if let Some(bound) = &u.bound {
        aim = aim.min(bound.acc.length().mm());
    }
    let pts = ends.map(Point2::to_array);
    let pc = match curve {
        Curve2::Line(l) if l.direction().x == 0.0 || l.direction().y == 0.0 => {
            // Store the two ends themselves, with the same edge parameter.
            let k = KnotVector::new(1, vec![lo, lo, hi, hi]).ok()?;
            NurbsCurve::new(k, pts.to_vec(), None).ok()?
        }
        Curve2::Nurbs(n)
            if n.domain() == *interval && n.knot_vector().is_clamped() && n.weights().is_none() =>
        {
            graph(n, d)?
        }
        _ => return None,
    };
    let pc = Curve2::Nurbs(Arc::new(pc));
    if [pc.point(lo), pc.point(hi)] != ends {
        return None;
    }
    let geom = UseGeom::Pcurve {
        curve: pc.clone(),
        interval: *interval,
    };
    if !inside(&geom, d) {
        return None;
    }
    let g = pcurve_edge_gap(
        surface,
        &pc,
        edge,
        interval,
        Aim::Against(aim),
        budget,
        stop,
    )
    .ok()?;
    if g.exceeds(aim) != Some(false) {
        return None;
    }
    let bound = Length::from_mm(g.upper());
    let acc = Accuracy::new(bound)?;
    let cert = Cert {
        claim: Claim::PcurveOnSurface,
        bound,
        method: Method::Interval,
        reads: Reads::NONE,
    };
    Some((
        geom,
        Recorded {
            acc,
            basis: Basis::Certified(cert),
        },
    ))
}

/// Only a single loop of distinct edges on an open patch. Keep the original
/// loop and its proofs unless every replacement succeeds. This runs before
/// the assembler checks the loop's orientation and checks the resulting body.
pub(super) fn constrain(
    draft: &Draft,
    face: &FaceIn,
    written: &mut Written,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) {
    let Surface::Nurbs(net) = &face.surface else {
        return;
    };
    let [record] = written.records.as_mut_slice() else {
        return;
    };
    if !face.given.is_empty()
        || net.period(ParamAxis::U).is_some()
        || net.period(ParamAxis::V).is_some()
    {
        return;
    }
    let d = net.domain();
    if record.uses.iter().all(|u| inside(&u.geom, d)) {
        return;
    }
    let mut seen = BTreeSet::new();
    let mut proposed = record.clone();
    let mut changes = Vec::new();
    for u in &mut proposed.uses {
        if !seen.insert(u.edge) {
            return;
        }
        if inside(&u.geom, d) {
            continue;
        }
        let UseGeom::Pcurve {
            curve: pc,
            interval: over,
        } = &u.geom
        else {
            return;
        };
        let Some(view) = draft.edge(u.edge) else {
            return;
        };
        let Some(EdgeShape::Curve { curve, interval }) = view.shape() else {
            return;
        };
        if over != interval
            || (matches!(pc, Curve2::Nurbs(_))
                && !written
                    .fitted
                    .iter()
                    .any(|f| f.edge == u.edge && f.fits > 0))
        {
            return;
        }
        let Some((geom, bound)) = candidate(u, &face.surface, curve, d, res, budget, stop) else {
            return;
        };
        changes.push(FittedUse {
            edge: u.edge,
            bound: bound.acc.length().mm(),
            proved: true,
            deferred: false,
            fits: 1,
            raise: None,
        });
        u.geom = geom;
        u.bound = Some(Arc::new(bound));
    }
    if changes.is_empty()
        || !matches!(
            (record.is_outer(&face.surface), proposed.is_outer(&face.surface)),
            (Some(a), Some(b)) if a == b
        )
    {
        return;
    }
    *record = proposed;
    for change in changes {
        written.proofs.retain(|p| p.edge() != change.edge);
        written.fitted.retain(|f| f.edge != change.edge);
        written.fitted.push(change);
    }
}

#[cfg(test)]
mod tests {
    use scx_brep::EdgeId;
    use scx_curve::{Line, Line2};
    use scx_num::extent1d::Extent1d;
    use scx_num::frame::Sense;
    use scx_num::vector2d::Vec2;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_nurbs::Approach;
    use scx_nurbs_surface::{Net, NurbsSurface};

    use super::*;

    fn unit_knots() -> KnotVector {
        KnotVector::new(1, vec![0., 0., 1., 1.]).unwrap()
    }

    // x=10u, y=10v on the unit square.
    fn flat() -> Surface {
        let net = Net::new(
            2,
            2,
            vec![[0., 0., 0.], [0., 10., 0.], [10., 0., 0.], [10., 10., 0.]],
        )
        .unwrap();
        Surface::Nurbs(Arc::new(
            NurbsSurface::new(unit_knots(), unit_knots(), net, None).unwrap(),
        ))
    }

    fn trim(curve: Curve2, lo: f64, hi: f64) -> EdgeUse {
        let interval = Extent1d::new(lo, hi).unwrap();
        EdgeUse::new(
            EdgeId::from_raw(0),
            Sense::Forward,
            UseGeom::Pcurve { curve, interval },
        )
    }

    fn attempt(
        surface: &Surface,
        edge: &Curve,
        u: &EdgeUse,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Option<UseGeom> {
        let Surface::Nurbs(n) = surface else {
            return None;
        };
        let d = n.domain();
        assert!(!inside(&u.geom, d));
        let (geom, record) = candidate(u, surface, edge, d, Resolution::DEFAULT, budget, stop)?;
        assert!(inside(&geom, d));
        assert!(matches!(record.basis, Basis::Certified(_)));
        assert!(record.acc.length().mm() <= Resolution::DEFAULT.approx().mm());
        Some(geom)
    }

    #[test]
    fn line_end_evaluates_to_one_but_stored_rate_times_ten_exceeds_one() {
        let line = Line2::new(Point2::new(0., 0.), Vec2::new(0.1, 0.)).unwrap();
        assert_eq!(line.point(10.).x, 1.);
        let u = trim(Curve2::Line(line), 0., 10.);
        let edge = Curve::Line(Line::new(Point3::new(0., 0., 0.), Vec3::new(1., 0., 0.)).unwrap());
        let mut budget = Budget::new(1 << 18);
        let fitted = attempt(&flat(), &edge, &u, &mut budget, &Stop::new()).unwrap();
        assert!(budget.used() > 0);
        assert!(matches!(fitted,UseGeom::Pcurve{curve:Curve2::Nurbs(ref n),..} if n.degree()==1));
        let past = trim(Curve2::Line(line), 0., 10.001);
        assert!(attempt(&flat(), &edge, &past, &mut budget, &Stop::new()).is_none());
    }

    // A cubic whose control polygon dips past v=0. In this example the
    // curve itself is strictly outside at the midpoint.
    fn cubic(y: f64) -> (EdgeUse, Curve) {
        let k = KnotVector::new(3, vec![0., 0., 0., 0., 1., 1., 1., 1.]).unwrap();
        let controls = vec![[0., 0.], [0.25, y], [0.75, y], [1., 0.]];
        let n = NurbsCurve::new(k.clone(), controls, None).unwrap();
        assert!(n.point_enclosed_at(0.5, Approach::Above)[1].hi < 0.);
        let u = trim(Curve2::Nurbs(Arc::new(n)), 0., 1.);
        let ends = vec![[0., 0., 0.], [2.5, 0., 0.], [7.5, 0., 0.], [10., 0., 0.]];
        let edge = Curve::Nurbs(Arc::new(NurbsCurve::new(k, ends, None).unwrap()));
        (u, edge)
    }

    #[test]
    fn regenerated_cubic_needs_a_new_full_edge_proof() {
        let (u, edge) = cubic(-f64::EPSILON);
        let surface = flat();
        let mut budget = Budget::new(1 << 18);
        let stop = Stop::new();
        let fitted = attempt(&surface, &edge, &u, &mut budget, &stop).unwrap();
        assert!(fitted.stays(ParamAxis::V, 0., false));
        assert!(attempt(&surface, &edge, &u, &mut Budget::new(0), &stop).is_none());
        stop.set();
        assert!(attempt(&surface, &edge, &u, &mut budget, &stop).is_none());
    }

    #[test]
    fn controls_must_make_a_graph_and_meet_the_side_at_an_end() {
        let d = Extent2d::from_bounds(0., 0., 1., 1.).unwrap();
        let k = KnotVector::new(3, vec![0., 0., 0., 0., 1., 1., 1., 1.]).unwrap();
        for points in [
            vec![[0., 0.], [0.75, -0.1], [0.25, 0.], [1., 0.]],
            vec![[0., 0.1], [0.25, -0.1], [0.75, 0.], [1., 0.1]],
        ] {
            let curve = NurbsCurve::new(k.clone(), points, None).unwrap();
            assert!(graph(&curve, d).is_none());
        }
    }

    #[test]
    fn real_excursion_between_matching_ends_cannot_be_cut_off() {
        let (u, _) = cubic(-0.25);
        let k = KnotVector::new(3, vec![0., 0., 0., 0., 1., 1., 1., 1.]).unwrap();
        let pts = vec![
            [0., 0., 0.],
            [2.5, -2.5, 0.],
            [7.5, -2.5, 0.],
            [10., 0., 0.],
        ];
        let edge = Curve::Nurbs(Arc::new(NurbsCurve::new(k, pts, None).unwrap()));
        assert!(attempt(&flat(), &edge, &u, &mut Budget::new(1 << 18), &Stop::new()).is_none());
    }
}
