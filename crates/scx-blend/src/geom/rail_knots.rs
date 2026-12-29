// Written for solidcorex. Apache-2.0.
//! The contact rail on a C1 wall can have two distinct parameter rates
//! even when the surface has just one tangent plane. A knot of the blend
//! net can land a rounding to one side of that line. Reading the rate of
//! that piece for both Hermite handles bends the short incoming span.
//! Locate the crossing itself, keeping the traced knots and the exact
//! stations of the run untouched.

use scx_num::budget::Budget;
use scx_num::vector2d::Point2;
use scx_nurbs_surface::ParamAxis;
use scx_surface::Surface;
use scx_surface::blend::{Blend, KnotLine, Support};

use super::{FootNode, GeomError, RailBreak, at4, near_kink};

/// Only extra nodes of the net, between the two adjacent rail nodes.
/// The ordinary lift of both neighbouring spans reads the new station's
/// error and rate bounds before the pcurve is accepted.
pub(super) fn split_rates(
    blend: &Blend,
    support: usize,
    nodes: &mut [FootNode],
    trace: &[RailBreak],
    zone: f64,
    budget: &mut Budget,
) -> Result<(), GeomError> {
    let Some(s @ Surface::Nurbs(wall)) = blend.supports().get(support).map(Support::surface) else {
        return Ok(());
    };
    if blend.held_along()
        || [ParamAxis::U, ParamAxis::V]
            .iter()
            .any(|&a| wall.period(a).is_some())
    {
        return Ok(());
    }
    let place = |n: &FootNode| Point2::new(at4(n.x, 2 * support), at4(n.x, 2 * support + 1));
    for i in 1..nodes.len().saturating_sub(1) {
        let Some([a, n, b]) = nodes.get_mut(i - 1..=i + 1) else {
            continue;
        };
        if n.station.is_some()
            || trace
                .get(trace.partition_point(|k| k.t < n.t))
                .is_some_and(|k| k.t == n.t)
        {
            continue;
        }
        let Some((line, coordinate)) = crossing(wall, support, a, b) else {
            continue;
        };
        if !blend.on_line(n.t, n.x, (coordinate, line.knot))
            || !near_kink(s, &[(line.axis, line.knot)], place(n), zone)
        {
            continue;
        }
        budget.charge(1)?;
        if let Some(new) = joint(blend, [a, n, b], line, coordinate)
            && (s.point(place(&new)) - s.point(place(n))).length() <= zone
        {
            *n = new;
        }
    }
    Ok(())
}

/// Require a single interior line across the two spans. A second
/// crossing, a crease or a touch is not this case.
fn crossing(
    wall: &scx_nurbs_surface::NurbsSurface<3>,
    support: usize,
    a: &FootNode,
    b: &FootNode,
) -> Option<(KnotLine, usize)> {
    let mut found = None;
    for (offset, axis) in [ParamAxis::U, ParamAxis::V].into_iter().enumerate() {
        let i = 2 * support + offset;
        let (p, q) = (at4(a.x, i), at4(b.x, i));
        let kv = wall.knot_vector(axis);
        let knots = kv.knots();
        let k = knots.partition_point(|&x| x <= p.min(q));
        let Some(&v) = knots.get(k).filter(|&&v| v < p.max(q)) else {
            continue;
        };
        let end = knots.partition_point(|&x| x < p.max(q));
        if found.is_some()
            || !(kv.domain().min() < v && v < kv.domain().max())
            || end - k + 1 != kv.degree()
            || knots.get(end.checked_sub(1)?) != Some(&v)
        {
            return None;
        }
        found = Some((
            KnotLine {
                support,
                axis,
                knot: v,
            },
            i,
        ));
    }
    found
}

/// A nearby sample only seeds the solve. The pinned interval must
/// fit between the neighbours, and the two-sided solve must return
/// the exact knot with nonzero speeds in the direction of travel.
fn joint(blend: &Blend, [a, n, b]: [&FootNode; 3], line: KnotLine, i: usize) -> Option<FootNode> {
    let [u, v, p, q] = n.x;
    let seed = [Point2::new(u, v), Point2::new(p, q)];
    let station = blend.station_from(n.t, seed).ok()?;
    let pin = blend.knot_crossing(line, &station).ok()?;
    if !(a.t < pin.t.lo && pin.t.hi < b.t) {
        return None;
    }
    let t = pin.t.mid();
    let got = blend.feet_sides_bounded(t, seed, [true; 2], None).ok()?;
    // Never switch branches at a fold. The joint and the sided
    // station must agree in all four parameters.
    for ((value, error), range) in got.x.into_iter().zip(got.moved).zip(pin.x) {
        let at = scx_num::interval::Ivl::from(value) + scx_num::interval::Ivl::new(-error, error);
        if !(at.lo <= range.hi && range.lo <= at.hi) {
            return None;
        }
    }
    let sign = (at4(b.x, i) - line.knot).signum();
    if at4(got.x, i) != line.knot
        || !got
            .sides
            .iter()
            .zip(got.spread)
            .all(|(d, e)| sign * at4(*d, i) > at4(e, i))
    {
        return None;
    }
    let [below, above] = got.sides;
    Some(FootNode {
        t,
        x: got.x,
        below,
        above,
        station: Some(got),
    })
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]
    use super::*;
    use scx_curve::{Curve, Curve2, Line, Line2};
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector2d::Vec2;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_nurbs::{Approach, KnotVector};
    use scx_nurbs_surface::{Net, NurbsSurface};
    use scx_surface::Plane;
    use scx_surface::blend::{Section, Side, Size, Support};
    use std::sync::Arc;

    /// A unit ball between y=0 and z= +/- x^2/100, with its centre
    /// held at x=t. The graph changes curvature at x=0. The contact
    /// speeds there are 1/(1-0.02) and 1/(1+0.02), respectively.
    fn round() -> Blend {
        let points = [(-2., 0.04), (-1., 0.), (1., 0.), (2., -0.04)]
            .into_iter()
            .flat_map(|(x, z)| [-1., 4.].map(|y| [x, y, z]))
            .collect();
        let ku = KnotVector::new(2, vec![-2., -2., -2., 0., 2., 2., 2.]).unwrap();
        let kv = KnotVector::new(1, vec![0., 0., 1., 1.]).unwrap();
        let n = NurbsSurface::new(ku, kv, Net::new(4, 2, points).unwrap(), None).unwrap();
        let wall = Surface::Nurbs(Arc::new(n));
        let floor = Surface::Plane(Plane::new(
            Frame::new(Point3::ORIGIN, Vec3::Y, Vec3::X).unwrap(),
        ));
        let rail = Curve2::Line(Line2::new(Point2::ORIGIN, Vec2::new(1., 0.)).unwrap());
        let supp = [wall, floor].map(|s| Support::new(Arc::new(s), Side::Front, rail.clone()));
        Blend::new(
            supp,
            Curve::Line(Line::new(Point3::ORIGIN, Vec3::X).unwrap()),
            Size::Constant(Length::from_mm(1.)),
            Section::Circle,
        )
        .unwrap()
    }

    fn sample(b: &Blend, t: f64) -> FootNode {
        let seed = [Point2::new(0., 0.4), Point2::new(0., -1.)];
        let (x, d) = b.feet_jet(t, seed, Approach::Above).unwrap();
        FootNode {
            t,
            x,
            below: d,
            above: d,
            station: None,
        }
    }

    #[test]
    fn one_sided_rates_change_at_the_crossing_in_either_rounding_direction() {
        let b = round();
        for t in [-1e-12, 0., 1e-12] {
            let mut nodes = [-0.01, t, 0.01].map(|t| sample(&b, t));
            split_rates(&b, 0, &mut nodes, &[], 1e-5, &mut Budget::new(1)).unwrap();
            let n = nodes[1];
            assert!(n.station.is_some());
            assert_eq!(n.x[0], 0.);
            assert!((n.below[0] - 1. / 0.98).abs() < 1e-12);
            assert!((n.above[0] - 1. / 1.02).abs() < 1e-12);
        }
    }

    #[test]
    fn a_trace_knot_an_endpoint_and_an_unrelated_sample_keep_their_rates() {
        let b = round();
        let mut budget = Budget::new(0);
        let mut nodes = [-0.01, 1e-12, 0.01].map(|t| sample(&b, t));
        let trace = [RailBreak::at(nodes[1].t)];
        split_rates(&b, 0, &mut nodes, &trace, 1e-5, &mut budget).unwrap();
        assert!(nodes[1].station.is_none());
        assert!(split_rates(&b, 0, &mut nodes, &[], 1e-5, &mut budget).is_err());
        for ts in [[-0.01, -1e-12, 0.], [-0.01, 1e-6, 0.01]] {
            let mut nodes = ts.map(|t| sample(&b, t));
            split_rates(&b, 0, &mut nodes, &[], 1e-5, &mut Budget::new(0)).unwrap();
            assert!(nodes[1].station.is_none());
        }
    }
}
