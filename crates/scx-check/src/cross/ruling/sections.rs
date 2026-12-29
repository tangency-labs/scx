// Written for solidcorex. Apache-2.0.
//! How close the entire cylinder/patch intersection must be to a chain
//! of boundary edges in space. This reads the net, not a fit to the crossing.
//! The pcurves only suggest which edge point to compare with a section.

use super::{
    Budget, Curve, Curve2, EdgeId, EdgeShape, Face, Ivl, Jet1, ParamAxis, Patch, Stop, Surface,
    UseGeom, Vec3, radial_width,
};

struct Wall<'a> {
    patch: &'a Surface,
    across: Ivl,
    across_u: bool,
    z: Vec3<Ivl>,
    o: Vec3<Ivl>,
    r2: Ivl,
    allowed: f64,
}

// t on a space edge, v along the patch. Between two such points use
// their affine correspondence. Only v has to cover the whole interval.
type Anchor = (f64, f64);

impl Wall<'_> {
    // Use u for travel across the wall, v for travel along it.
    fn read(&self, u: Ivl, v: Ivl, budget: &mut Budget) -> Option<Jet1> {
        budget.charge(1).ok()?;
        let (x, y) = if self.across_u { (u, v) } else { (v, u) };
        let mut j = Patch::jet1_tight_over_pieces(self.patch, x, y, budget).ok()??;
        if !self.across_u {
            std::mem::swap(&mut j.su, &mut j.sv);
        }
        Some(j)
    }

    /// Let F = |(S - O) x Z|². For each v and any crossing at (w,v)
    /// we have F(w,v) in r². The mean value theorem bounds w-u by
    /// `(r² - F(u,v))/F_u`, using every span between u and w. Once more,
    /// `S(w,v)-E(t)` lies in `S(u,v)-E(t) + (w-u) S_u`. Enclose both
    /// differences at u about the same middle to cancel common travel.
    /// No assumption that the crossing exists, or follows the pcurve.
    fn covers(
        &self,
        edge: &Curve,
        [(t0, v0), (t1, v1)]: [Anchor; 2],
        u: Ivl,
        budget: &mut Budget,
    ) -> Option<bool> {
        let v = Ivl::new(v0, v1);
        let all = self.read(self.across, v, budget)?;
        let radial = |p: Vec3<Ivl>| (p - self.o).cross(self.z);
        let rate = |j: Jet1, d: Vec3<Ivl>| Ivl::from(2.) * radial(j.p).dot(d.cross(self.z));
        let gradient = rate(all, all.su);
        if !gradient.is_finite() || gradient.mig() <= 0. {
            return Some(false);
        }
        let half = Ivl::from(0.5);
        let t = Ivl::new(t0.min(t1), t0.max(t1));
        let mid = |a, b| (Ivl::from(a) + Ivl::from(b)) * half;
        let j = self.read(u, v, budget)?;
        let m = self.read(u, mid(v0, v1), budget)?;
        let q = radial(m.p);
        let dt = Ivl::from(t1) - Ivl::from(t0);
        let dv = Ivl::from(v1) - Ivl::from(v0);
        let h = Ivl::new(-0.5, 0.5);
        let f = q.dot(q) + rate(j, j.sv) * dv * h;
        let off = (self.r2 - f) / gradient;
        if !off.is_finite() {
            return Some(false);
        }
        let span = u + off;
        if span.lo > self.across.hi || span.hi < self.across.lo {
            return Some(true);
        }
        budget.charge(2).ok()?;
        let e = edge.point_over(mid(t0, t1));
        let d = edge.enclose_derivs_over::<1>(t).d[0];
        let miss = m.p - e.to_vec() + (j.sv * dv - d * dt) * h + all.su * off;
        let distance = miss.norm();
        Some(distance.is_finite() && distance.hi <= self.allowed)
    }

    fn trace(
        &self,
        edge: &Curve,
        pc: &Curve2,
        ends: [Anchor; 2],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Option<()> {
        let mut pending = vec![(ends, 0)];
        while let Some((part, depth)) = pending.pop() {
            stop.check().ok()?;
            budget.charge(1).ok()?;
            let [(a, x), (b, y)] = part;
            let t = a.midpoint(b);
            let p = pc.point(t);
            if !p.is_finite() {
                return None;
            }
            let (across, along) = if self.across_u {
                (p.x, p.y)
            } else {
                (p.y, p.x)
            };
            let u = Ivl::from(across.clamp(self.across.lo, self.across.hi));
            if self.covers(edge, part, u, budget) == Some(true) {
                continue;
            }
            // Limit the optional search. A miss goes to ordinary intersection.
            if depth >= 24 || t == a || t == b || budget.remaining() == 0 {
                return None;
            }
            let m = (t, along.clamp(x, y));
            pending.push(([(a, x), m], depth + 1));
            pending.push(([m, (b, y)], depth + 1));
        }
        Some(())
    }
}

/// A split chain on a cylinder, including one crossing a periodic cut.
/// Only the principal sheet of a continuous net is treated here.
pub(in crate::cross) fn prove(
    a: Face<'_>,
    b: Face<'_>,
    shared: &[EdgeId],
    allowed: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<()> {
    // Preserve most of the grant for the general intersector if this
    // sufficient condition fails. Charge the work on a miss as on a hit.
    let mut own = Budget::new(budget.remaining() / 8);
    let result = run(a, b, shared, allowed, &mut own, stop);
    budget.record(own.used().min(own.limit()));
    result
}

fn run(
    a: Face<'_>,
    b: Face<'_>,
    shared: &[EdgeId],
    allowed: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<()> {
    let (c, patch, n) = match (a.surface(), b.surface()) {
        (Surface::Cylinder(c), Surface::Nurbs(n)) => (c, b, n),
        (Surface::Nurbs(n), Surface::Cylinder(c)) => (c, a, n),
        _ => return None,
    };
    if shared.is_empty() || !std::ptr::eq(n.as_ref(), n.formula()) {
        return None;
    }
    let across_u = match [n.period(ParamAxis::U), n.period(ParamAxis::V)] {
        [None, Some(_)] => true,
        [Some(_), None] => false,
        [None, None] if shared.len() > 1 => n.degree(ParamAxis::U) <= n.degree(ParamAxis::V),
        _ => return None,
    };
    let uv = patch.uv_cover()?;
    let domain = n.domain();
    if uv.x_min() < domain.x_min()
        || uv.x_max() > domain.x_max()
        || uv.y_min() < domain.y_min()
        || uv.y_max() > domain.y_max()
    {
        return None;
    }
    for axis in [ParamAxis::U, ParamAxis::V] {
        stop.check().ok()?;
        budget.charge(n.knots(axis).len() as u64).ok()?;
        n.knot_vector(axis).check_continuous().ok()?;
    }
    let x = Ivl::new(uv.x_min(), uv.x_max());
    let y = Ivl::new(uv.y_min(), uv.y_max());
    let (across, along) = if across_u { (x, y) } else { (y, x) };
    if !across.is_finite() || !along.is_finite() || along.lo >= along.hi {
        return None;
    }
    let wall = Wall {
        patch: patch.surface(),
        across,
        across_u,
        z: c.frame().z().as_vec().map(Ivl::from),
        o: c.frame().origin().map(Ivl::from).to_vec(),
        r2: radial_width(c)?.square(),
        allowed,
    };
    // If the partner cylinder itself is split, an edge at the end of
    // this run can belong to its other half. Any real boundary of the
    // patch bounds the crossing score. A seam does not. Choose runs
    // on the same side as the joint only to avoid trying the far rim.
    let near_high = |pc: &Curve2, at: f64| {
        let p = pc.point(at);
        p.is_finite().then(|| {
            if across_u {
                p.x > across.mid()
            } else {
                p.y > across.mid()
            }
        })
    };
    let mut high = None;
    for u in patch.uses() {
        budget.charge(shared.len() as u64).ok()?;
        if shared.contains(&u.edge().id())
            && let UseGeom::Pcurve { curve, interval } = u.geom()
        {
            high = Some(near_high(curve, interval.mid())?);
            break;
        }
    }
    let high = high?;
    let mut runs = Vec::new();
    for u in patch.uses() {
        stop.check().ok()?;
        budget.charge(1).ok()?;
        if super::super::seam(u.edge(), patch) {
            continue;
        }
        let UseGeom::Pcurve {
            curve: pc,
            interval: over,
        } = u.geom()
        else {
            continue;
        };
        if near_high(pc, over.mid())? != high {
            continue;
        }
        let EdgeShape::Curve { curve, interval } = u.edge().shape() else {
            continue;
        };
        let Curve::Nurbs(q) = curve else { continue };
        if interval.min() < q.domain().min() || interval.max() > q.domain().max() {
            return None;
        }
        budget.charge(q.knots().len() as u64).ok()?;
        q.knot_vector().check_continuous().ok()?;

        if interval != over {
            return None;
        }
        let mut ends = [interval.min(), interval.max()].map(|t| {
            let p = pc.point(t);
            (t, if across_u { p.y } else { p.x })
        });
        if !ends.iter().all(|(t, v)| t.is_finite() && v.is_finite()) {
            return None;
        }
        if ends[0].1 > ends[1].1 {
            ends.reverse();
        }
        runs.push((ends, curve, pc));
    }
    // Even approximate ends, or ends leaving gaps, only choose the
    // partition. Its first and last values and every join are exact.
    runs.sort_by(|x, y| x.0[0].1.total_cmp(&y.0[0].1));
    if runs.is_empty() {
        return None;
    }
    let mut lo = along.lo;
    for (i, (mut ends, edge, pc)) in runs.iter().copied().enumerate() {
        let hi = runs
            .get(i + 1)
            .map_or(along.hi, |r| r.0[0].1.clamp(lo, along.hi));
        ends[0].1 = lo;
        ends[1].1 = hi;
        // A singleton at the periodic cut reads both adjacent spans,
        // even where only one side belongs to the interval's interior.
        for anchor in ends {
            if anchor.1 == along.lo || anchor.1 == along.hi {
                wall.trace(edge, pc, [anchor; 2], budget, stop)?;
            }
        }
        wall.trace(edge, pc, ends, budget, stop)?;
        lo = hi;
    }
    (lo == along.hi).then_some(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_curve::Line;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};

    // A section along x, y = 0, with z the other parameter. The
    // cylinder x² + y² = 1 meets this patch at x = 1.
    fn section(xs: [f64; 3], across_u: bool, edge_x: f64) -> bool {
        let line = KnotVector::new(1, vec![0., 0., 1., 1.]).unwrap();
        let split = KnotVector::new(1, vec![0., 0., 0.5, 1., 1.]).unwrap();
        let (u, v, net) = if across_u {
            let p = xs
                .into_iter()
                .flat_map(|x| [[x, 0., 0.], [x, 0., 1.]])
                .collect();
            (split, line, Net::new(3, 2, p).unwrap())
        } else {
            let p = [0., 1.]
                .into_iter()
                .flat_map(|z| xs.map(|x| [x, 0., z]))
                .collect();
            (line, split, Net::new(2, 3, p).unwrap())
        };
        let s = Surface::Nurbs(NurbsSurface::new(u, v, net, None).unwrap().into());
        let wall = Wall {
            patch: &s,
            across: Ivl::new(0., 1.),
            across_u,
            z: Vec3::new(0., 0., 1.).map(Ivl::from),
            o: Vec3::new(0., 0., 0.).map(Ivl::from),
            r2: Ivl::from(1.),
            allowed: 1e-5,
        };
        let edge = Curve::Line(
            Line::new(
                scx_num::vector3d::Point3::new(edge_x, 0., 0.),
                Vec3::new(0., 0., 1.),
            )
            .unwrap(),
        );
        wall.covers(
            &edge,
            [(0., 0.), (1., 1.)],
            Ivl::from(1.),
            &mut Budget::unlimited(),
        ) == Some(true)
    }

    #[test]
    fn only_a_crossing_near_the_space_edge_is_covered() {
        for u in [true, false] {
            assert!(section([1.2, 1.1, 1.], u, 1. + 9e-6));
            assert!(!section([1.2, 1.1, 1.], u, 1. + 11e-6));
            // An interior intersection, and another crossing on the
            // way back to a perfect shared edge. Neither is cleared.
            assert!(!section([1.2, 1., 0.8], u, 0.8));
            assert!(!section([1.2, 0.9, 1.], u, 1.));
        }
    }
}
