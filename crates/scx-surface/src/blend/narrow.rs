// Written for solidcorex. Apache-2.0.
//! A lower bound on a varying ball's progress over a narrow touch arc (row PF7169).
//!
//! Where a round runs into a point at which its two faces are tangent, its touch arc
//! narrows to a point and the station's system turns singular: the feet's series
//! ([`super::net`]) spreads as one over the arc's width, so the progress read from it is
//! proved only on spans that shrink with the square of the distance to that point. The
//! progress itself stays well away from zero there. This bound says so from the feet's box
//! alone, without the system's inverse.
//!
//! **The identity.** Let `c(t)` be the centre, `r(t)` the radius, `v = |c'|`, `q = r' / v`
//! and `u` a unit vector from the centre to a point of the touch circle, so `u . c' = -r'`.
//! The progress there is `f = v^2 - r'^2 - r r'' - r u . c''` ([`super::Blend::balls_fold`]).
//!
//! - At a foot `u` is a support's normal, and `u . c' = -r'` holds along the run. Its
//!   derivative takes `r''` and `c''` out: `f = v^2 - r'^2 + r u' . c'`. The foot moves in the
//!   tangent plane by `(I - r W)^-1` of the centre's own motion there, whose length squared is
//!   `v^2 - r'^2` (`W` the support's curvature toward the ball), so
//!   `f = mu (v^2 - r'^2)` with `mu` between the values of `1 / (1 - r k)` at the two
//!   principal curvatures `k`.
//! - Between the feet, `u` is a mix of the two feet's with weights `w1, w2 >= 0`,
//!   `w1 + w2 = 1 + e`, less `e` times the circle's middle, where `h` is half the arc's angle
//!   and `e <= 1 / cos h - 1`. So, over `v^2` and with a dash per unit of the centre's own
//!   length in place of `t`,
//!
//!   `f / v^2 = (1 - q^2) (w1 mu1 + w2 mu2 - e) + e r q'`.
//!
//! The last term alone holds second derivatives, and `e` falls as `h^2`. `q = r' (c' . C') / G`
//! over `v`, `G = c' . C' = C'^2 - (c - C) . C''` (the station's plane differentiated, `C` the
//! spine), so `q'` needs the turn of the centre's path. That turn is had from its parts
//! along the two feet's normals: it grows as `1 / h` at worst, so `e` times it still falls
//! with `h`. No step divides by `h`.
//!
//! Every station with its feet in the box is bounded, whichever branch it is on.

// `!(x > 0.0)` is the test that refutes a NaN too.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;
use scx_nurbs::Approach;

use super::Blend;
use super::net::Ser;
use super::station::{self, SizeAt};

/// A certified lower bound on the progress over `|c'|^2`, at every point of the touch arc of
/// every station at a `t` of `ts` whose feet's parameters lie in the box `y` (module docs),
/// each support's patch homed at `home`. `None` where the box leaves a home piece, a ball in it
/// may reach a support's centre of curvature, or a term is not enclosed. For a ball of one
/// radius off both supports.
pub(super) fn progress_over(blend: &Blend, ts: Ivl, home: [f64; 4], y: [Ivl; 4]) -> Option<f64> {
    let (zero, one, two) = (Ivl::from(0.0), Ivl::from(1.0), Ivl::from(2.0));
    let up_to = |x: Ivl| Ivl::new(0.0, x.mag());

    let t = Ser::of(core::array::from_fn(|k| match k {
        0 => ts,
        1 => one,
        _ => zero,
    }));
    let SizeAt::Radii(rs, _) = station::size_at(blend.size(), t) else {
        return None;
    };
    let (r, rp, rpp) = (rs.at(0), up_to(rs.at(1)), up_to(rs.at(2) * two));
    if !(r.lo > 0.0) {
        return None;
    }

    // the feet: their normals toward the ball, and `mu`'s range over both
    let [h1, h2] = station::homes_on(home, station::OFF_LINES);
    let [u1, v1, u2, v2] = y;
    let foot = |s: &super::Support, h: station::Home, u: Ivl, v: Ivl| {
        if !h.holds(s.surface(), u, v) {
            return None;
        }
        let j = h.patch(s)?.jet(u, v)?;
        let f = station::foot(&j, s.side().sign());
        let [e, g, k] = [j.su.dot(j.su), j.su.dot(j.sv), j.sv.dot(j.sv)];
        let [l, m, n] = [j.suu.dot(f.m), j.suv.dot(f.m), j.svv.dot(f.m)];
        let w = e * k - g.square();
        if !(w.lo > 0.0) {
            return None;
        }
        let mean = (e * n - two * g * m + k * l) / (two * w);
        let gauss = (l * n - m.square()) / w;
        // the principal curvatures' difference is real: below zero is the box's width
        let gap2 = mean.square() - gauss;
        let gap = Ivl::new(gap2.lo.max(0.0), gap2.hi.max(0.0)).sqrt();
        let (least, most) = (one - r * (mean + gap), one - r * (mean - gap));
        (least.lo > 0.0).then(|| (f.p, f.m, Ivl::new((one / most).lo, (one / least).hi)))
    };
    let [s1, s2] = blend.supports();
    let (p1, m1, mu1) = foot(s1, h1, u1, v1)?;
    let (_, m2, mu2) = foot(s2, h2, u2, v2)?;
    let mu = mu1.hull(mu2);

    // the spine, and `G`
    let j = station::spine_over::<3>(blend, ts, Approach::Above);
    let [d1, d2, d3] = j.d;
    let c = p1 + m1 * r - Vec3::new(j.point.x, j.point.y, j.point.z);
    let g = d1.dot(d1) - c.dot(d2);
    if !(g.lo > 0.0) {
        return None;
    }
    let s = d1.norm();
    let slope = rp * s / g;

    // `q` from above and `sqrt(1 - q^2)` from below: the centre's path makes the angle
    // `asin q` with the plane square to a foot's normal, and the spine an angle of sine `nu`
    let nu = up_to(m1.dot(d1)).hi.min(up_to(m2.dot(d1)).hi);
    let nu = Ivl::from(nu) / s;
    // at the steepest slope: `sqrt(1 - q^2)`'s bound falls as the slope rises
    let steep = Ivl::from(slope.hi);
    let hyp = (one + steep.square()).sqrt();
    let (sin_b, cos_b) = (steep / hyp, one / hyp);
    let sin_a = nu * sin_b;
    if !(sin_a.hi < 1.0) {
        return None;
    }
    let cos_a = (one - sin_a.square()).sqrt();
    let w = Ivl::new((cos_b * cos_a - sin_b * sin_a).lo, 1.0);
    if !(w.lo > 0.0) {
        return None;
    }

    // half the arc's angle: the feet's normals' chord over the touch circle's radius
    let sin_h = Ivl::from((m1 - m2).norm().hi) / (two * Ivl::from(w.lo));
    if !(sin_h.hi < 1.0) {
        return None;
    }
    let sin_h = Ivl::new(0.0, sin_h.hi);
    let cos_h = (one - sin_h.square()).sqrt();
    let e = sin_h.square() / (cos_h * (one + cos_h));
    let half_tan = sin_h / (one + cos_h);

    // `|q'|` times `e`: what the law and the spine give, then the path's turn along the
    // normals' middle and across it, whose `1 / sin h` is taken into `e`
    let per_v = s / g;
    let (c_n, d2_n, d3_n) = (c.norm(), d2.norm(), d3.norm());
    let g_t = per_v * (Ivl::from(3.0) * up_to(d1.dot(d2)) + c_n * d3_n) + d2_n;
    let own = s * (per_v * rpp / g + rp * g_t / g.square()) + rp * d2_n * per_v / g;
    let along = slope * up_to(mu - one) / (r * cos_h);
    let across =
        slope * Ivl::from((Ivl::from(mu.hi) - Ivl::from(mu.lo)).hi) * half_tan / (two * r * cos_h);
    let mid = up_to((m1 + m2).dot(d1) / two);
    let turn = one - rp * mid / (g * w.square() * cos_h.square());
    if !(turn.lo > 0.0) {
        return None;
    }
    let second = r * (e * (own + along) + across) / turn;

    let mu_lo = Ivl::from(mu.lo);
    let first = mu_lo - Ivl::new(0.0, e.hi) * up_to(Ivl::new(0.0, (one - mu_lo).hi.max(0.0)));
    if !(first.lo > 0.0) {
        return None;
    }
    let lo = (w.square() * Ivl::from(first.lo)).lo - second.hi;
    // one more rounding, of the difference of two bounds
    let lo = lo.next_down();
    lo.is_finite().then_some(lo)
}

/// A box proposed for the run's feet from the station's `a` to the end's `end`: the two feet's
/// hull, widened on every side by its own longest reach on that support, and cut to each
/// support's piece `a` is on. `None` where no part is on that piece.
///
/// A proposal, not an enclosure: nothing here shows that the exact run, or its closing piece
/// ([`Blend::tangent_close`]), stays in it, and a box cut at a knot line may leave out `end`
/// itself. What is proved over it is proved of the balls whose feet lie in it and of no other.
pub(super) fn closing_box(blend: &Blend, a: [f64; 4], end: [f64; 4]) -> Option<[Ivl; 4]> {
    let [s1, s2] = blend.supports();
    let side = |s: &super::Support, a: [f64; 2], b: [f64; 2]| {
        let reach = (a[0] - b[0]).abs().max((a[1] - b[1]).abs());
        let around = |p: f64, q: f64| Ivl::new(p.min(q) - reach, p.max(q) + reach);
        super::breaks::on_piece(
            s.surface(),
            Point2::new(a[0], a[1]),
            around(a[0], b[0]),
            around(a[1], b[1]),
        )
    };
    let [a1, a2, a3, a4] = a;
    let [b1, b2, b3, b4] = end;
    let [u1, v1] = side(s1, [a1, a2], [b1, b2])?;
    let [u2, v2] = side(s2, [a3, a4], [b3, b4])?;
    Some([u1, v1, u2, v2])
}
