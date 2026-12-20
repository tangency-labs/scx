// Written for solidcorex. Apache-2.0.
//! A circular round between perpendicular cylinders of equal radius.
//! The two inward offsets meet on two ellipses. Solve the station plane
//! on one ellipse, retaining the actual (rounded) spine coefficients.

use super::{
    Blend, Circle, Enclosed, Feet, Hom, Ivl, K, Layout, Point3, Section, Ser, Size, Surface, Vec3,
    controls, lifted,
};
use scx_num::trig::Trig;

fn coordinate(v: Vec3) -> bool {
    [Vec3::X, Vec3::Y, Vec3::Z]
        .into_iter()
        .any(|e| v == e || v == -e)
}

pub(super) fn over(
    blend: &Blend,
    layout: Layout,
    ends: [(&Enclosed, f64); 2],
    ts: Ivl,
    o: Vec3,
) -> Option<Vec<Hom<Ser>>> {
    if !matches!(layout, Layout::Arc | Layout::TwoArcs) || blend.touches() {
        return None;
    }
    let (Section::Circle, Size::Constant(r)) = (blend.section(), blend.size()) else {
        return None;
    };
    let scx_curve::Curve::Ellipse(e) = blend.spine().single()? else {
        return None;
    };
    let [first, second] = blend.supports();
    let (Surface::Cylinder(a), Surface::Cylinder(b)) = (first.surface(), second.surface()) else {
        return None;
    };
    let origin = e.frame().origin();
    for (s, c) in [(first, a), (second, b)] {
        let f = c.frame();
        if s.side().sign() * c.sense().sign() >= 0.
            || ![f.x(), f.y(), f.z()]
                .into_iter()
                .all(|v| coordinate(v.as_vec()))
        {
            return None;
        }
        let z = f.z().as_vec();
        if (origin - f.origin()).cross(z) != Vec3::ZERO {
            return None;
        }
    }
    let (x, y) = (a.frame().z().as_vec(), b.frame().z().as_vec());
    let z = x.cross(y);
    // The four rational quarter arcs rotate by the represented
    // (1/sqrt(2), 1/sqrt(2)). Include its norm as well as exact unity.
    let scale =
        (Ivl::from(2.).sqrt() * Ivl::from(core::f64::consts::FRAC_1_SQRT_2)).hull(Ivl::from(1.));
    let radius = Ivl::from(a.radius().mm()) * scale;
    let h = radius - Ivl::from(r.mm());
    if !coordinate(z) || a.radius() != b.radius() || !(h.lo > 0.) {
        return None;
    }
    let orig = lifted::<Ivl>(origin - Point3::ORIGIN);
    let ex = e.frame().x().as_vec();
    let ey = e.frame().y().as_vec();
    let sign = |dir: Vec3, w: Vec3| lifted::<Ivl>(dir * dir.dot(w).signum());
    let (x, y, z) = (sign(x, ex), sign(y, ex), sign(z, ey * e.sense().sign()));
    let u = x + y;
    let v = z;
    let p = lifted::<Ivl>(ex) * Ivl::from(e.semi_x().mm());
    let q = lifted::<Ivl>(ey) * Ivl::from(e.sense().sign() * e.semi_y().mm());
    // E(phi) = h (u cos(phi) + v sin(phi)) is an exact branch relative
    // to origin. The first foot has radial coordinates (y,z), the
    // second (x,z). Check both certified end sections are on this branch
    // and within 1/8 radian of t (cos(1/8) < 0.999).
    for (end, t) in ends {
        let foot = |[i, j, k, w]: Hom<Ivl>| {
            Vec3::new(i / w, j / w, k / w) + (lifted::<Ivl>(end.origin) - orig)
        };
        let fa = foot(*end.q.first()?);
        let fb = foot(*end.q.last()?);
        let ca = fa.dot(y) / radius;
        let cb = fb.dot(x) / radius;
        let sa = fa.dot(z) / radius;
        let (st, ct) = Ivl::from(t).sin_cos();
        if !((ca * cb).lo > 0. && (ct * ca + st * sa).lo > 0.999) {
            return None;
        }
    }
    // g(d,t) = (E(t+d)-F(t)).F'(t), F the stored spine. For every
    // t in the interval, positive g_d on the whole box and a Newton
    // image strictly inside prove a unique zero there.
    let (st, ct) = ts.sin_cos();
    let df = q * ct - p * st;
    let (s, c) = (ts + Ivl::new(-0.125, 0.125)).sin_cos();
    let slope = ((v * c - u * s) * h).dot(df);
    if !(slope.lo > 0.) {
        return None;
    }
    let (du, dv) = (u * h - p, v * h - q);
    let mut d0 = -((du * ct + dv * st).dot(df)) / slope;
    if !(d0.mag() < 0.125) {
        return None;
    }
    // The first enclosure proves the branch but it can be too wide
    // to store the end itself on a spine with a nonzero correction.
    // Contract about the midpoint, using the derivative on the current box.
    if ts.lo == ts.hi {
        for _ in 0..4 {
            let at = Ivl::from(d0.mid());
            let (s, c) = (ts + at).sin_cos();
            let g = ((u * c + v * s) * h - (p * ct + q * st)).dot(df);
            let (s, c) = (ts + d0).sin_cos();
            let derivative = ((v * c - u * s) * h).dot(df);
            if !(derivative.lo > 0.) {
                return None;
            }
            let next = at - g / derivative;
            let (lo, hi) = (d0.lo.max(next.lo), d0.hi.min(next.hi));
            if !(lo <= hi) {
                return None;
            }
            if lo == d0.lo && hi == d0.hi {
                break;
            }
            d0 = Ivl::new(lo, hi);
        }
    }
    let (s, c) = (ts + d0).sin_cos();
    if !(c.lo > 0. || c.hi < 0.) {
        return None;
    }
    let slope = ((v * c - u * s) * h).dot(df);
    if !(slope.lo > 0.) {
        return None;
    }
    // Solve the implicit series one coefficient at a time. Form the
    // residual from the coefficient differences and half-angle identities
    // so the interval for the whole spine does not count its travel twice.
    let t = Ser::of(core::array::from_fn(|k| match k {
        0 => ts,
        1 => Ivl::from(1.),
        _ => Ivl::from(0.),
    }));
    let (st, ct) = t.sin_cos();
    let lift = |a: Vec3<Ivl>| a.map(Ser::constant);
    let df = lift(q) * ct - lift(p) * st;
    let residual = (lift(du) * ct + lift(dv) * st).dot(df);
    let along = lift(u * h).dot(df);
    let up = lift(v * h).dot(df);
    let mut coeff = [Ivl::from(0.); K];
    coeff[0] = d0;
    for k in 1..K {
        let half = Ser::of(coeff).to_order(k + 1) * Ser::constant(Ivl::from(0.5));
        let (sh, _) = half.sin_cos();
        let (s, c) = (t + half).sin_cos();
        let g = residual + (sh + sh) * (c * up - s * along);
        *coeff.get_mut(k)? = -g.at(k) / slope;
    }
    let (s, c) = (t + Ser::of(coeff)).sin_cos();
    let top = lift(v) * s;
    let centre = lift(orig - lifted::<Ivl>(o)) + (lift(u) * c + top) * Ser::constant(h);
    let normals = [y, x].map(|dir| -(lift(dir) * c + top));
    let r = Ser::constant(Ivl::from(r.mm()));
    let feet = Feet {
        f: normals.map(|m| centre - m * r),
        c: centre,
        r,
        m: normals,
        vanishes: true,
        circle: Circle::Great,
    };
    controls(layout, &feet, Vec3::ZERO)
}
