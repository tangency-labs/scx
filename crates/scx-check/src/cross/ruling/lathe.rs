// Written for solidcorex. Apache-2.0.
//! Project onto the tangent to the shared meridian, then onto a
//! meridional chord. Bound secants from derivative enclosures and the
//! size of every jump between rational quadrants. Any gap in the set of
//! shared intervals is charged explicitly at the largest speed.
use super::flatt::lifted;
use super::winrail::{X, iv};
use scx_brep::{EdgeShape, Face, UseGeom};
use scx_curve::{Curve2, arcs::Arcs};
use scx_num::{
    budget::{Budget, Stop},
    interval::Ivl as I,
};
use scx_nurbs::Approach::{Above, Below};
use scx_surface::Surface;
pub(super) struct Sweep {
    pub p: X,
    pub q: X,
    pub base: X,
}
impl Sweep {
    pub fn at(&self, t: f64, side: scx_nurbs::Approach) -> X {
        let a = Arcs::turn(1.);
        let (c, s) = a.cos_sin(iv(t), a.piece(t, side));
        self.base + self.p * c + self.q * s
    }
    pub fn slope(&self, lo: f64, hi: f64, d: X) -> Option<(I, I, I)> {
        self.rates(lo, hi, d).map(|(k, j, s, _)| (k, j, s))
    }
    pub fn rates(&self, lo: f64, hi: f64, d: X) -> Option<(I, I, I, I)> {
        let mut lower = f64::INFINITY;
        if !(lo >= -2. && hi <= 2. && lo <= hi && hi - lo < 0.5) {
            return None;
        }
        let mut k = 0f64;
        let mut speed = 0f64;
        let mut jump = iv(0.);
        let a = Arcs::turn(1.);
        for i in -8..=8 {
            let t = f64::from(i) * 0.25;
            if t >= lo && t <= hi {
                let (ca, sa) = a.cos_sin(iv(t), a.piece(t, Above));
                let (cb, sb) = a.cos_sin(iv(t), a.piece(t, Below));
                jump = jump + (self.p * (ca - cb) + self.q * (sa - sb)).norm();
            }
            if t + 0.25 <= lo || t >= hi {
                continue;
            }
            for j in 0..16 {
                let x = lo.max(t + f64::from(j) / 64.);
                let y = hi.min(t + f64::from(j + 1) / 64.);
                if x >= y {
                    continue;
                }
                let (c, s) = a.cos_sin_taylor::<2>(I::new(x, y), a.piece(t + 0.125, Above))[1];
                let v = self.p * c + self.q * s;
                // Project the basis before applying the interval coefficients.
                // This retains the cancellation of near-normal components.
                let slope = self.p.dot(d) * c + self.q.dot(d) * s;
                if !slope.is_finite() || slope.lo <= 0. {
                    return None;
                }
                lower = lower.min(slope.lo);
                k = k.max((v.norm() / slope).hi);
                speed = speed.max(v.norm().hi);
            }
        }
        if !lower.is_finite() || !k.is_finite() || !jump.is_finite() {
            return None;
        }
        Some((iv(k), jump, iv(speed), iv(lower)))
    }
}
pub(super) fn unit(v: X) -> Option<X> {
    Some(
        v.map(scx_num::interval::Ivl::mid)
            .normalized()?
            .as_vec()
            .map(iv),
    )
}
pub(super) fn distance(f: Face<'_>, point: X) -> Option<I> {
    let mut bound = f64::INFINITY;
    for v in f.uses() {
        // Only a physical boundary contributes to crossing depth.
        // Subdivision can introduce an interior vertex on a seam.
        if super::super::seam(v.edge(), f) {
            continue;
        }
        let EdgeShape::Curve { curve, interval } = v.edge().shape() else {
            continue;
        };
        for t in [interval.min(), interval.max()] {
            let d = (curve.enclose_over(t, t).to_vec() - point).norm();
            if d.is_finite() {
                bound = bound.min(d.hi);
            }
        }
    }
    bound.is_finite().then_some(iv(bound))
}
pub(super) fn prove(
    w: Face<'_>,
    f: Face<'_>,
    limit: f64,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<f64> {
    let Surface::Torus(t) = w.surface() else {
        return None;
    };
    let uv = w.uv_whole()?;
    let center = t.frame().origin().to_vec().map(iv);
    let net = lifted(f, center)?.0;
    let mut ranges = Vec::new();
    let mut uses = Vec::new();
    let mut station = None;
    let mut covered = std::collections::BTreeSet::new();
    for u in w
        .uses()
        .filter(|v| f.uses().any(|e| e.edge().id() == v.edge().id()))
    {
        if u.edge().fins().len() != 2 {
            return None;
        }
        let EdgeShape::Curve { interval: rail, .. } = u.edge().shape() else {
            continue;
        };
        let UseGeom::Pcurve {
            curve: Curve2::Nurbs(p),
            interval,
        } = u.geom()
        else {
            return None;
        };
        if p.domain() != *interval && !covered.contains(&u.edge().id()) {
            covered.extend(super::run::coverage(u, f, budget, stop)?);
        }
        if interval != rail
            || p.weights().is_some()
            || !p.knot_vector().is_clamped()
            || p.knots()
                .get(p.degree() + 1..p.points().len())?
                .windows(p.degree() + 1)
                .any(|a| a.first() == a.last())
        {
            return None;
        }
        let a = p.points().first()?;
        let b = p.points().last()?;
        let h = *station.get_or_insert(a[0]);
        if !p.points().iter().all(|p| p[0] == h) {
            return None;
        }
        ranges.push((a[1].min(b[1]), a[1].max(b[1])));
        uses.push(u);
    }
    ranges.sort_by(|a, b| a.0.total_cmp(&b.0));
    let (lo, mut hi) = *ranges.first()?;
    let mut gap = 0f64;
    for &(a, b) in ranges.iter().skip(1) {
        gap = gap.max((iv(a) - iv(hi)).hi);
        hi = hi.max(b);
    }
    let u = station?;
    let x = t.frame().x().as_vec().map(iv);
    let y = t.frame().y().as_vec().map(iv);
    let z = t.frame().z().as_vec().map(iv) * iv(t.sense().sign());
    let az = Sweep {
        p: x,
        q: y,
        base: x * iv(0.),
    };
    let d = az.at(u, Above);
    let ax = unit(z.cross(d))?;
    let ax = ax
        * iv(if ax.dot(az.at(uv.mid().x, Above) - d).hi > 0. {
            1.
        } else {
            -1.
        });
    let r = iv(t.minor().mm());
    let big = iv(t.major().mm());
    let meridian = Sweep {
        p: d * r,
        q: z * r,
        base: d * big,
    };
    let start = meridian.at(lo, Above);
    let end = meridian.at(hi, Above);
    let ay = unit(end - start)?;
    let mut poles = Vec::new();
    let mut front = 0f64;
    let mut before = 0f64;
    let mut after = 0f64;
    for p in net.into_iter().flatten() {
        let a = p.q();
        let projections = [a.dot(ax), (start - a).dot(ay), (a - end).dot(ay)];
        if !projections.iter().all(|x| x.is_finite()) {
            return None;
        }
        poles.push(a);
        front = front.max(projections[0].hi);
        before = before.max(projections[1].hi);
        after = after.max(projections[2].hi);
    }
    budget.charge(32).ok()?;
    stop.check().ok()?;
    let sig = if u <= uv.mid().x { 1. } else { -1. };
    let (ku, ju, su) = az.slope(u.min(uv.x_min()), u.max(uv.x_max()), ax * iv(sig))?;
    let (kv, jv, sv) = meridian.slope(lo.min(uv.y_min()), hi.max(uv.y_max()), ay)?;
    let reach = big + iv(2.) * r;
    if (big - iv(2.) * r).lo <= 0. {
        return None;
    }
    let leak = if sig > 0. {
        iv(u) - iv(uv.x_min())
    } else {
        iv(uv.x_max()) - iv(u)
    };
    let disp = iv(d.dot(ax).mag()) * reach + iv(z.dot(ax).mag()) * iv(2.) * r;
    let travel = ju * reach;
    let du = ku * (iv(front) + disp + travel * ax.norm()) + travel;
    let du = du.hull(iv(leak.hi.max(0.)) * su * reach + travel);
    let bound = |p: f64, v: I| {
        iv((kv * (iv(p) + du * ay.norm() + jv * ay.norm()) + jv)
            .hi
            .min((iv(v.hi.max(0.)) * sv + jv).hi))
    };
    let err = iv(limit) * iv(0.5);
    let prev = iv(lo) - iv(uv.y_min());
    let mut before = bound(before, prev) + err;
    let dv = bound(after, iv(uv.y_max()) - iv(hi)).hull(iv(gap) * sv + jv);
    if (du + before).hi > limit && prev.hi > 0. {
        // The end tangent gives a tighter secant estimate for a short arc
        // extending behind the station. Distance to the endpoint itself is
        // measured on the 3D boundary, rather than via the trim allowance.
        let slope = unit(start - meridian.at(uv.y_min(), Above))?;
        let (mut k, j, _) = meridian.slope(uv.y_min(), lo, slope)?;
        let mut delta = 0f64;
        for p in poles {
            let p = (start - p).dot(slope);
            if !p.is_finite() {
                return None;
            }
            delta = delta.max(p.hi);
        }
        // Retain a smaller end interval only if the projection bound
        // on its complement excludes every possible contact.
        let mut left = uv.y_min();
        for _ in 0..6 {
            let m = (left + lo) * 0.5;
            let lower = (start - meridian.at(m, Above)).dot(slope).lo;
            let upper = (iv(delta) + (du + j) * slope.norm()).hi;
            if !lower.is_finite() || !upper.is_finite() || lower <= upper {
                break;
            }
            left = m;
        }
        k = iv(k.hi.min(meridian.slope(left, lo, slope)?.0.hi));
        let v = k * (iv(delta) + (du + j) * slope.norm()) + j;
        let endpoint = distance(w, start + center)?;
        if v.is_finite() && (v + endpoint).hi < before.hi {
            before = v + endpoint;
        }
    }
    let result = du + (dv + err).hull(before);

    if !result.is_finite() {
        return None;
    }
    if result.hi > limit {
        // At fixed latitude, go from a potential crossing toward the
        // meridian and on to the near side of the parameter box. The
        // first part has path length <= du by monotone projection with
        // the jumps charged separately. Beyond the station, account
        // for the entire overhang, including the jumps at the station.
        // If already in the overhang the latter alone suffices.
        // A real boundary must be reached, though it need not be the
        // shared edge. Check every possible exit, including collapses.
        let overhang = iv(leak.hi.max(0.)) * su * reach + travel;
        return super::merit::boundary(w, du + overhang, limit, zone, budget, stop);
    }
    for u in uses {
        if !crate::gaps::trim_within(u, err.lo, zone, budget, stop).ok()? {
            return None;
        }
    }
    Some(result.hi)
}

#[cfg(test)]
mod seam_tests {
    use super::*;
    use scx_brep::Document;
    use scx_num::{
        frame::Frame,
        units::Length,
        vector3d::{Point3, Vec3},
    };
    use scx_testkit::bodies::made::{cut_torus, torus};

    #[test]
    fn only_a_physical_endpoint_can_bound_a_crossing() {
        let doc = Document::default();
        for off in [0., 630000.] {
            let frame =
                Frame::new(Point3::new(off, -off, off), Vec3::new(1., -2., 3.), Vec3::X).unwrap();
            let mm = Length::from_mm;
            for r in [1., 4.] {
                let b = torus(&frame, mm(4.), mm(r), &doc).unwrap().body;
                let f = b.faces().next().unwrap();
                let p = b.vertices().next().unwrap().point().to_vec().map(iv);
                let d = distance(f, p);
                assert!(
                    f.uses()
                        .all(|u| matches!(u.edge().shape(), EdgeShape::Collapsed)
                            || super::super::super::seam(u.edge(), f))
                );
                assert!(
                    super::super::merit::boundary(
                        f,
                        iv(0.),
                        1e-5,
                        1e-5,
                        &mut Budget::unlimited(),
                        &Stop::new()
                    )
                    .is_none()
                );
                assert!(d.is_none());
            }
            let m = cut_torus(&frame, mm(4.), mm(1.), mm(0.5), &doc).unwrap();
            let f = m.body.face(m.faces.torus).unwrap();
            let e = f
                .uses()
                .find(|u| super::super::super::seam(u.edge(), f))
                .unwrap()
                .edge();
            let EdgeShape::Curve { interval, .. } = e.shape() else {
                panic!()
            };
            let mut work = m.body.edit();
            let (v, _) = work.split_edge(e.id(), interval.mid()).unwrap();
            let split = work.finish(&doc).unwrap().0;
            let f = split.face(f.id()).unwrap();
            let p = split.vertex(v).unwrap().point().to_vec().map(iv);
            let d = distance(f, p).unwrap().hi;
            assert!(d > 0.5);
            let other = f
                .uses()
                .find(|u| !super::super::super::seam(u.edge(), f))
                .unwrap();
            let q = other.edge().start().point().to_vec().map(iv);
            assert!(distance(f, q).unwrap().hi < 1e-5);
        }
    }
}
