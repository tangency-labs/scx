// Written for solidcorex. Apache-2.0.
//! A tangent ruled patch can kiss a torus at its axial extremum.
//! In the frame's dual coordinates, the height deficit bounds the
//! radial displacement by a square root. A second projection confines
//! the azimuth. Compare with a shared vertex in space, including its
//! actual stored coordinates, even when a short rim has collapsed.
use super::azimuth::{Sweep, unit};
use super::controls::{X, iv, vec};
use scx_brep::Face;
use scx_curve::arcs::Arcs;
use scx_num::{
    budget::{Budget, Stop},
    interval::Ivl as I,
};
use scx_nurbs::Approach::Above;
use scx_nurbs_surface::ParamAxis::{U, V};
use scx_surface::Surface;
fn pair(
    w: Face<'_>,
    f: Face<'_>,
    limit: f64,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
    reverse: bool,
) -> Option<f64> {
    let Surface::Torus(t) = w.surface() else {
        return None;
    };
    let uv = w.uv_whole()?;
    if uv.y_min() < -2. || uv.y_max() > 2. {
        return None;
    }
    let m = f.surface().exact_net()?;
    let dom = m.domain();
    let b = f.uv_whole()?;
    if !std::ptr::eq(m, m.formula())
        || m.degree(U) != 1
        || m.degree(V) != 3
        || m.period(U).is_some()
        || m.period(V).is_some()
        || m.points().nrows() != 2
        || m.weights().is_some()
        || !m.knot_vector(V).is_clamped()
        || !m.knot_vector(U).is_clamped()
    {
        return None;
    }
    let o = t.frame().origin().to_vec().map(iv);
    let [x, y, z] = [t.frame().x(), t.frame().y(), t.frame().z()].map(|v| v.as_vec().map(iv));
    let z = z * iv(t.sense().sign());
    let az = Sweep {
        p: x,
        q: y,
        base: x * iv(0.),
    };
    budget.charge(40).ok()?;
    stop.check().ok()?;
    let (u, sig) = if reverse {
        (uv.x_max(), -1.)
    } else {
        (uv.x_min(), 1.)
    };
    let d = az.at(u, Above);
    let ax = unit(z.cross(d) * iv(t.sense().sign() * sig))?;
    let ay = x.cross(y) / x.cross(y).dot(z);
    let r = iv(t.minor().mm());
    let big = iv(t.major().mm());
    let reach = big + iv(2.) * r;
    if (big - iv(2.) * r).lo <= 0. {
        return None;
    }
    let h = (I::new(b.x_min(), b.x_max()) - iv(dom.x_min())) / (iv(dom.x_max()) - iv(dom.x_min()));
    let mut peak = None;
    let mut front = 0f64;
    let mut add = |a: X, b: X| {
        // The ruled interpolant is affine in h. Evaluate both ends
        // separately so a and b are not counted twice near h=1.
        let v = |p: X| {
            let at = |t: I| a.dot(p) * (iv(1.) - t) + b.dot(p) * t;
            at(iv(h.lo)).hull(at(iv(h.hi)))
        };
        let g = v(ay);
        peak = Some(peak.map_or(g, |r: I| r.hull(g)));
        front = front.max(v(ax).hi);
    };
    budget.charge(m.points().ncols() as u64).ok()?;
    stop.check().ok()?;
    for (&a, &b) in m.points().row(0)?.iter().zip(m.points().row(1)?) {
        add(vec(a) - o, vec(b) - o);
    }
    for (a, b) in [(b.y_min(), dom.y_min()), (dom.y_max(), b.y_max())] {
        if a >= b {
            continue;
        }
        let row =
            |i| super::controls::centered_piece::<4>(m.knots(V), m.points().row(i)?, a, b, Some(o));
        for (a, b) in row(0)?.into_iter().zip(row(1)?) {
            add(a, b);
        }
    }
    let peak = peak?;
    if !peak.is_finite() || peak.mig() == 0. || front > limit {
        return None;
    }
    let a = Arcs::turn(1.);
    let mut norm = iv(1.);
    for k in 0..4 {
        let q = (f64::from(k) + 0.5) * 0.25;
        let (x, y) = a.cos_sin(iv(q), a.piece(q, Above));
        norm = norm.hull(x.square() + y.square());
    }
    let h = iv(peak.mig());
    let rho = iv((r.square() * norm - h.square()).hi.max(0.)).sqrt();
    let height = (r - h).hull(r * norm.sqrt() - r);
    let axis = z * iv(peak.lo.signum());
    let ref_point = o + d * big + axis * r;
    let point = super::azimuth::distance(w, ref_point)?.hi;
    budget.charge(48).ok()?;
    stop.check().ok()?;
    let (ku, ju, _) = az.slope(uv.x_min(), uv.x_max(), ax * iv(sig))?;
    let disp = iv(d.dot(ax).mag()) * reach + iv(z.dot(ax).mag()) * iv(2.) * r;
    let travel = ju * reach;
    let du = ku * (iv(front) + disp + travel * ax.norm()) + travel;
    let result = du + iv(height.mag()) * axis.norm() + d.norm() * rho + iv(point);

    if result.is_finite() && result.hi <= limit {
        return Some(result.hi);
    }
    boundary(w, du, limit, zone, budget, stop)
}
pub(super) fn boundary(
    w: Face<'_>,
    du: I,
    limit: f64,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<f64> {
    // Cutting the meridian at the side of the UV box need not
    // terminate at the shared vertex. At fixed latitude the swept
    // displacement up to the first boundary is bounded by the same
    // positive azimuthal projection and the sum of all piece jumps.
    // The boundary must be real and its trim-to-edge gap certified.
    // A periodic seam is not a physical boundary. A collapsed
    // use is acceptable only if its entire image is proved close
    // to the endpoint of a non-degenerate boundary curve.
    if !du.is_finite() || du.hi >= limit {
        return None;
    }
    let room = (iv(limit) - du).lo;
    if room <= 0. || !room.is_finite() {
        return None;
    }
    let mut count = 0usize;
    for u in w.uses() {
        let scx_brep::UseGeom::Pcurve { curve, interval } = u.geom() else {
            return None;
        };
        if u.edge().fins().filter(|fin| fin.face == w.id()).count() != 1 {
            return None;
        }
        budget.charge(1).ok()?;
        stop.check().ok()?;
        match u.edge().shape() {
            scx_brep::EdgeShape::Curve { .. } => {
                if !crate::gaps::trim_within(u, room, zone, budget, stop).ok()? {
                    return None;
                }
                count += 1;
            }
            scx_brep::EdgeShape::Collapsed => {
                let cost = (w.uses().count() as u64)
                    .saturating_mul(2)
                    .saturating_add(1);
                let mut fits = |lo, hi| {
                    let t = curve.enclose_over(lo, hi);
                    if !t.x.is_finite() || !t.y.is_finite() {
                        return None;
                    }
                    let bx =
                        scx_num::extent2d::Extent2d::from_bounds(t.x.lo, t.y.lo, t.x.hi, t.y.hi)?;
                    if !w.surface().jet_parts_within(bx, 16) {
                        return None;
                    }
                    let pt = w.surface().jet_over(bx)?.p;
                    let measured = super::azimuth::distance(w, pt)?;
                    Some(measured.is_finite() && measured.hi <= room)
                };
                cover(
                    interval.min(),
                    interval.max(),
                    &mut 31,
                    &mut fits,
                    budget,
                    stop,
                    cost,
                )?;
            }
        }
    }
    (count > 0).then_some(limit)
}
// Only try this additional bound with enough work left for the
// standard search. Both azimuth directions share one grant.
const WORK: u64 = 1 << 14;
pub(in crate::cross) fn prove(
    a: Face<'_>,
    b: Face<'_>,
    limit: f64,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<()> {
    if budget.remaining() < 2 * WORK || !limit.is_finite() || limit <= 0. {
        return None;
    }
    let mut share = Budget::new(WORK);
    let ok = trial(a, b, limit, zone, &mut share, stop);
    budget.record(share.used().min(WORK));
    ok.filter(|_| share.used() <= WORK).map(|_| ())
}
fn trial(
    a: Face<'_>,
    b: Face<'_>,
    limit: f64,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<f64> {
    let (w, f, m) = match (a.surface(), b.surface()) {
        (Surface::Torus(_), Surface::Nurbs(n)) => (a, b, n),
        (Surface::Nurbs(n), Surface::Torus(_)) => (b, a, n),
        _ => return None,
    };
    if m.degree(U) != 1 || m.degree(V) != 3 {
        return None;
    }
    for face in [w, f] {
        super::trims_read(
            face.uses().map(scx_brep::Use::geom),
            &mut super::paid(budget, stop),
        )?;
        if face.record().is_bounded_region() != Some(true)
            || face.uses().any(|u| super::super::seam(u.edge(), face))
        {
            return None;
        }
    }
    search(w, f, limit, zone, budget, stop)
}
fn search(
    w: Face<'_>,
    f: Face<'_>,
    limit: f64,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<f64> {
    pair(w, f, limit, zone, budget, stop, false)
        .or_else(|| pair(w, f, limit, zone, budget, stop, true))
}
// A collapsed use is not itself a curve in space. Prove that every
// parameter in it reaches an endpoint of a real boundary arc. Each
// child may use a different such endpoint. The closed intervals cover
// the entire parent, including the split parameter. Running out of
// resolution, work, or an enclosure forfeits this sufficient test.
fn cover(
    lo: f64,
    hi: f64,
    parts: &mut u32,
    fits: &mut impl FnMut(f64, f64) -> Option<bool>,
    budget: &mut Budget,
    stop: &Stop,
    cost: u64,
) -> Option<()> {
    stop.check().ok()?;
    if !(lo.is_finite() && hi.is_finite() && lo <= hi) {
        return None;
    }
    *parts = parts.checked_sub(1)?;
    budget.charge(cost).ok()?;
    if fits(lo, hi)? {
        return Some(());
    }
    let mid = lo.midpoint(hi);
    if !(lo < mid && mid < hi) {
        return None;
    }
    cover(lo, mid, parts, fits, budget, stop, cost)?;
    cover(mid, hi, parts, fits, budget, stop, cost)
}

#[cfg(test)]
mod collapsed_tests {
    use super::*;
    #[test]
    fn endpoints_cover_a_short_use_but_never_hide_a_gap_in_the_middle() {
        for center in [0., 630000., -693000.] {
            let lo = center - 1.;
            let hi = center + 1.;
            for radius in [1f64.next_down(), 1., 1f64.next_up()] {
                // The two actual endpoints sit at lo and hi. Each half
                // has its own nearest endpoint. At radius < 1 they
                // cannot enclose the middle, despite matching both ends.
                let mut fits = |a: f64, b: f64| Some((b - lo).min(hi - a) <= radius);
                let mut budget = Budget::unlimited();
                let result = cover(lo, hi, &mut 31, &mut fits, &mut budget, &Stop::new(), 3);
                assert_eq!(result.is_some(), radius >= 1.);
                if result.is_some() {
                    assert_eq!(budget.used(), 9);
                }
            }
        }
    }
    #[test]
    fn failed_children_do_not_count_as_complete_certificates() {
        let mut fits = |a: f64, b: f64| Some(b - a <= 1.);
        let stop = Stop::new();
        assert!(
            cover(
                -1.,
                1.,
                &mut 2,
                &mut fits,
                &mut Budget::unlimited(),
                &stop,
                3
            )
            .is_none()
        );
        assert!(cover(-1., 1., &mut 3, &mut fits, &mut Budget::new(8), &stop, 3).is_none());
        assert!(
            cover(
                -1.,
                1.,
                &mut 3,
                &mut |_, _| None,
                &mut Budget::new(9),
                &stop,
                3
            )
            .is_none()
        );
        assert!(
            cover(
                1.,
                1f64.next_up(),
                &mut 31,
                &mut |_, _| Some(false),
                &mut Budget::new(9),
                &stop,
                3
            )
            .is_none()
        );
        assert!(cover(-1., 1., &mut 3, &mut fits, &mut Budget::new(9), &stop, 3).is_some());
        stop.set();
        assert!(cover(-1., 1., &mut 3, &mut fits, &mut Budget::new(9), &stop, 3).is_none());
    }
}
