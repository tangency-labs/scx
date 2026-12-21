// Written for solidcorex. Apache-2.0.
//! A planar shared trim can separate a cylindrical round from a
//! spline corner, even at a pole where the spline collapses.

use scx_brep::{EdgeId, EdgeShape, Face};
use scx_curve::Curve;
use scx_num::{
    budget::{Budget, Stop},
    interval::Ivl,
    vector3d::{Point3, Vec3},
};
use scx_surface::Surface;

// The scan and the general intersector spend one pair share. A miss
// still pays for every visited span, hull and gap subdivision. The
// optional proof alone cannot distinguish a miss from a refused tick.
pub(super) fn scan(
    budget: &mut Budget,
    stop: &Stop,
    proof: impl FnOnce(&mut Budget) -> Option<()>,
) -> Result<bool, super::Halt> {
    let found = proof(budget).is_some();
    stop.check().map_err(|_| super::Halt::Cancelled)?;
    if budget.used() > budget.limit() {
        return Err(super::Halt::Exhausted);
    }
    Ok(found)
}

/// Bound travel along a generator. For plane normal n and ruling
/// direction z the absolute rate per unit length is
/// |n.z| / (|n| |z|). A parallel ruling proves nothing.
fn travel(n: Vec3, z: Vec3, past: f64, reach: f64) -> Option<f64> {
    let n = n.map(Ivl::from);
    let z = z.map(Ivl::from);
    let dot = z.dot(n);
    let speed = dot.lo.max(-dot.hi);
    if !speed.is_finite() || speed <= 0. || !past.is_finite() || !reach.is_finite() {
        return None;
    }
    let along = (Ivl::from(past) + Ivl::from(reach)) * n.norm() * z.norm() / Ivl::from(speed);
    along.hi.is_finite().then_some(along.hi)
}

/// A cylinder and a spline patch meeting along an oblique planar
/// edge. Walk a cylinder ruling from a common point towards the
/// spline side. In that direction signed height increases strictly.
/// The finite face must end by its greatest boundary height. Thus
/// the overlap of the two height ranges divided by the ruling's
/// normal speed bounds the distance to the wall's boundary. The first
/// exit may be through a side edge instead of the shared trim.
pub(super) fn near_trim(
    a: Face<'_>,
    b: Face<'_>,
    shared: &[EdgeId],
    allowed: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<()> {
    let &[id] = shared else { return None };
    let (wall, c, patch, net) = match (a.surface(), b.surface()) {
        (Surface::Cylinder(c), Surface::Nurbs(n)) => (a, c, b, n),
        (Surface::Nurbs(n), Surface::Cylinder(c)) => (b, c, a, n),
        _ => return None,
    };
    let edge = wall.uses().find(|u| u.edge().id() == id)?.edge();
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return None;
    };
    let Curve::Nurbs(trim) = curve else {
        return None;
    };
    if edge.fins().len() != 2 {
        return None;
    }
    let mut step = || {
        stop.check().ok()?;
        budget.charge(1).ok()
    };
    step()?;
    // Three samples only propose a plane. Prove the bound using all
    // enclosed control points, one nonempty span at a time so even a
    // long traced trim can be interrupted.
    let (a, b) = (interval.min(), interval.max());
    let o = curve.point(a);
    let chord = curve.point(b) - o;
    let across = curve.point(a.midpoint(b)) - o;
    let n = chord.cross(across).normalized()?.as_vec();
    wall.uv_box()?;
    let z = c.frame().z().as_vec();
    let norm = n.map(Ivl::from).norm();
    let origin = o.map(Ivl::from);
    let signed = |p: Point3<Ivl>| (p - origin).dot(n.map(Ivl::from)) / norm;
    let mut low = 0f64;
    let mut high = 0f64;
    let ks = trim.knots();
    let mut from = a;
    let inside = ks.get(ks.partition_point(|&u| u <= a)..ks.partition_point(|&u| u < b))?;
    for to in inside.iter().copied().chain([b]) {
        if to <= from {
            continue;
        }
        step()?;
        let (points, err) = curve.hull_points(from, to)?;
        if points.is_empty() || !err.is_finite() {
            return None;
        }
        let pad = Ivl::new(-err, err);
        for p in points {
            let h = signed(p.map(|x| Ivl::from(x) + pad));
            if !h.is_finite() || h.hi > allowed || -h.lo > allowed {
                return None;
            }
            low = low.max(-h.lo);
            high = high.max(h.hi);
        }
        from = to;
    }
    for u in wall.uses() {
        step()?;
        if u.edge().id() == id {
            continue;
        }
        let EdgeShape::Curve { curve, interval } = u.edge().shape() else {
            return None;
        };
        let (a, b) = (interval.min(), interval.max());
        let h = if matches!(curve, Curve::Line(_)) {
            let x = signed(curve.enclose_over(a, a));
            let y = signed(curve.enclose_over(b, b));
            Ivl::new(x.lo.min(y.lo), x.hi.max(y.hi))
        } else {
            signed(curve.enclose_over(a, b))
        };
        if !h.lo.is_finite() || !h.hi.is_finite() {
            return None;
        }
        low = low.max(-h.lo);
        high = high.max(h.hi);
        if low > allowed && high > allowed {
            return None;
        }
    }
    // A wall bounded below by -low meets the net only up to the
    // net's greatest height. Reverse both signs for the upper bound.
    // As in hulls_in_domain, a continued or wrapped net cannot
    // be bounded by the patches in its original domain alone.
    let uv = patch.uv_box()?;
    let d = net.domain();
    if !(d.min().x <= uv.min().x
        && uv.max().x <= d.max().x
        && d.min().y <= uv.min().y
        && uv.max().y <= d.max().y)
    {
        return None;
    }
    let zo = origin.x * Ivl::from(n.x) + origin.y * Ivl::from(n.y) + origin.z * Ivl::from(n.z);
    let mut above = 0f64;
    let mut below = 0f64;
    net.visit_hulls_over(&uv, |hull| {
        step()?;
        let h = (hull.range_along(n) - zo) / norm;
        if !h.is_finite() {
            return None;
        }
        above = above.max(h.hi);
        below = below.max(-h.lo);
        if (above > allowed || low > allowed) && (below > allowed || high > allowed) {
            return None;
        }
        Some(())
    })?;
    let mut gap = 0f64;
    // No recorded bound does not imply a zero gap. Measure every
    // use, including the shared trim. The gap enters twice, once
    // for the height range and once to reach the edge in space.
    for u in wall.uses() {
        step()?;
        let scx_brep::UseGeom::Pcurve {
            curve: q,
            interval: on,
        } = u.geom()
        else {
            return None;
        };
        let EdgeShape::Curve { curve, interval } = u.edge().shape() else {
            return None;
        };
        if on != interval {
            return None;
        }
        // Reserve half the allowance for travel. The gap enters
        // twice, so try to bound it by a quarter. The final test
        // uses the measured gap and accounts for the slope.
        let cap = allowed * 0.25;
        gap = gap.max(super::band::image_gap(
            wall.surface(),
            q,
            curve,
            (on.min(), on.max()),
            cap,
            cap,
            &mut step,
        )?);
    }
    for (past, reach) in [(above, low), (below, high)] {
        if reach > allowed {
            continue;
        }
        let dist = travel(n, z, past, (Ivl::from(reach) + Ivl::from(gap)).hi)?;
        if (Ivl::from(dist) + Ivl::from(gap)).hi <= allowed {
            return Some(());
        }
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn a_late_miss_leaves_only_the_balance_for_intersection() {
        let mut budget = Budget::new(11);
        assert!(budget.charge(2).is_ok());
        let proved = scan(&mut budget, &Stop::new(), |share| {
            for _ in 0..7 {
                share.charge(1).ok()?;
            }
            None
        });
        assert!(matches!(proved, Ok(false)));
        assert_eq!(budget.used(), 9);
        assert!(budget.charge(2).is_ok());
        assert!(budget.charge(1).is_err());
    }

    #[test]
    fn a_refused_tick_ends_the_pair_and_cancellation_keeps_spent_work() {
        let stop = Stop::new();
        let mut budget = Budget::new(2);
        let result = scan(&mut budget, &stop, |share| {
            share.charge(2).ok()?;
            share.charge(1).ok()
        });
        assert!(matches!(result, Err(super::super::Halt::Exhausted)));
        let mut budget = Budget::new(3);
        let result = scan(&mut budget, &stop, |share| {
            share.charge(2).ok()?;
            stop.set();
            None
        });
        assert!(matches!(result, Err(super::super::Halt::Cancelled)));
        assert_eq!(budget.used(), 2);
    }

    #[test]
    fn travel_includes_both_sides_and_the_slope() {
        let n = Vec3::new(3., 0., 4.);
        let allowance = 1e-5;
        for z in [Vec3::Z, -Vec3::Z] {
            let d = travel(n, z, 3e-6, 4e-6);
            assert!(d.is_some_and(|x| (8.75e-6..allowance).contains(&x)));
            assert!(travel(n, z, 4.1e-6, 4e-6).is_some_and(|x| x > allowance));
        }
        assert!(travel(n, Vec3::Y, 0., 0.).is_none());
    }
}
