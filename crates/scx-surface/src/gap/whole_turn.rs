// Written for solidcorex. Apache-2.0.
//! Closed forms over a whole turn of a circle or ellipse against a cylinder: how far it stands from
//! the wall, and how far from the image of a sinusoid in the wall's uv ([`AngleWave2`]). No search:
//! both distances are trigonometric polynomials whose vector coefficients are taken in intervals, so
//! the rounding is of the coefficients and not of the parameter.
//!
//! The search ([`super::pcurve_edge_gap`]) ends at a share of the tolerance; two walls of one radius
//! whose axes a rounding parts meet in ellipses that are on both to `1e-13` (row PF7179), and a record
//! of theirs is to say so.

use scx_curve::{AngleWave2, Curve};
use scx_num::interval::{Ivl, round_up};
use scx_num::trig::Trig;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};

use super::{Kind, each, radii, vec3};
use crate::common::Axes;
use crate::cylinder::Cylinder;

type V = [Ivl; 3];

/// One ulp outward a step, and none for an exact zero or one.
fn dot(a: V, b: V) -> Ivl {
    let [x, y, z] = each(a, b, Ivl::mul_ulp);
    x.add_ulp(y).add_ulp(z)
}

fn times(v: V, k: Ivl) -> V {
    v.map(|x| x.mul_ulp(k))
}

fn plus(a: V, b: V) -> V {
    each(a, b, Ivl::add_ulp)
}

fn less(a: V, b: V) -> V {
    each(a, b, Ivl::sub_ulp)
}

fn between(p: Point3, q: Point3) -> V {
    [(p.x, q.x), (p.y, q.y), (p.z, q.z)].map(|(a, b)| Ivl::from(a).sub_ulp(Ivl::from(b)))
}

fn hypot(a: Ivl, b: Ivl) -> Ivl {
    (a.square() + b.square()).sqrt()
}

/// `(o, A, B)` of a circle or ellipse `o + A cos t + B sin t`, as it is stored: its frame's axes are
/// taken as they are, whatever their own rounding.
fn conic(curve: &Curve) -> Option<(Point3, V, V)> {
    let (f, a, b) = match curve {
        Curve::Circle(c) => {
            let r = c.radius().mm();
            (c.frame(), r, r * c.sense().sign())
        }
        Curve::Ellipse(e) => (
            e.frame(),
            e.semi_x().mm(),
            e.semi_y().mm() * e.sense().sign(),
        ),
        _ => return None,
    };
    let by = |v: Vec3, k: f64| times(vec3(v), Ivl::from(k));
    Some((f.origin(), by(*f.x(), a), by(*f.y(), b)))
}

/// The largest `|A cos t + B sin t|^2` less its mean over a turn, and that mean, `(|A|^2 + |B|^2) / 2`:
/// the square is the mean and `((|A|^2 - |B|^2) / 2) cos 2t + A.B sin 2t`.
fn swing(a: V, b: V) -> (Ivl, Ivl) {
    let half = Ivl::from(0.5);
    let (aa, bb) = (dot(a, a), dot(b, b));
    let mean = half.mul_ulp(aa.add_ulp(bb));
    (hypot(half.mul_ulp(aa.sub_ulp(bb)), dot(a, b)), mean)
}

/// How far a circle or ellipse stands, at most, from the wall of radius `r` about the line through `o`
/// along `z`, over its whole turn. The curve is the stored one, not the section it was made for.
/// `None` for any other curve, or where no bound is finite.
///
/// Across the axis ([`super::About`]) the curve is `C + U cos t + V sin t`, and its squared distance from
/// the axis less `r^2` is
///
/// `(|C|^2 + (|U|^2 + |V|^2) / 2 - r^2) + (|U|^2 - |V|^2) / 2 cos 2t + U.V sin 2t + 2 C.U cos t + 2 C.V sin t`,
///
/// within `m`, the sum of the three parts' sizes. The distance `rho` then has
/// `|rho - r| = |rho^2 - r^2| / (rho + r) <= m / (r + sqrt(r^2 - m))`.
#[must_use]
pub fn conic_off_wall(curve: &Curve, (o, z): (Point3, Vec3), r: Length) -> Option<Length> {
    let r = r.mm();
    let (at, a, b) = conic(curve)?;
    let along = Ivl::from(1.0).div_ulp(dot(vec3(z), vec3(z)).sqrt_ulp());
    let rows = radii(Kind::Cylinder { r }, z).map(vec3);
    let across = |v: V| rows.map(|w| dot(v, w).mul_ulp(along));
    let [c, u, v] = [between(at, o), a, b].map(across);
    let (twice, mean) = swing(u, v);
    let rr = Ivl::from(r).mul_ulp(Ivl::from(r));
    let flat = mean.sub_ulp(rr).add_ulp(dot(c, c));
    let once = Ivl::from(2.0) * hypot(dot(c, u), dot(c, v));
    let m = Ivl::from(flat.mag()) + twice + once;
    let off = m / (Ivl::from(r) + (rr - m).sqrt());
    (m.hi <= rr.lo && off.hi.is_finite()).then(|| Length::from_mm(off.hi))
}

/// How far the image of `wave` through `wall` stands, at most, from the circle or ellipse `curve` at the
/// same parameter, over the whole turn and any more of them: the bound of a use of that pcurve. The
/// two are the stored ones; what evaluating either rounds by is the reader's. `None` for any other curve, a
/// wave of another wall's arcs, or where no bound is finite.
///
/// [`crate::pcurve_of`]'s sinusoid is phased by the ellipse's major axis and turns evenly, which is the
/// ellipse's own azimuth only where its centre is on the axis: beside it the two part along the wall too,
/// which a distance from the wall does not see.
///
/// The image's angle is `phi + s t`, so with `e` and `e'` the radial and the turning direction at `phi`
/// it is `o + h z + (r e + p z) cos t + (s r e' + q z) sin t`. Less the curve it is `P + A cos t + B sin t`,
/// at most `|P| + sqrt((|A|^2 + |B|^2) / 2 + hypot((|A|^2 - |B|^2) / 2, A.B))` long.
#[must_use]
pub fn wave_gap(wall: &Cylinder, wave: &AngleWave2, curve: &Curve) -> Option<Length> {
    if wave.arcs() != wall.arcs() {
        return None;
    }
    let (at, a, b) = conic(curve)?;
    let axes = Axes::new(wall.frame(), wall.sense());
    let r = Ivl::from(wall.radius().mm());
    let (sn, cs) = Ivl::from(wave.start()).sin_cos();
    let [x, y, z] = [axes.x, axes.y, axes.z].map(vec3);
    let turned = |c: Ivl, s: Ivl| plus(times(x, r.mul_ulp(c)), times(y, r.mul_ulp(s)));
    let up = |k: f64| times(z, Ivl::from(k));
    let (p, q) = wave.amplitudes();
    let s = Ivl::from(wave.sense().sign());
    let mid = plus(between(axes.o, at), up(wave.mean()));
    let a = less(plus(turned(cs, sn), up(p)), a);
    let b = less(plus(times(turned(-sn, cs), s), up(q)), b);
    let (twice, mean) = swing(a, b);
    let gap = round_up(dot(mid, mid).sqrt().hi + (mean + twice).sqrt().hi);
    gap.is_finite().then(|| Length::from_mm(gap))
}
