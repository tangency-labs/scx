// Written for solidcorex. Apache-2.0.
//! Where an edge along a meridian of one spindle torus crosses a part of another (rows PF7135,
//! PF7136): the zeros of the difference of their forms along its arc.
//!
//! Two spindles a hair apart are within the coincidence of each other over a long stretch of a
//! seam, and a search by distance places its crossing anywhere there, or calls it a touch. The
//! difference `D` ([`super::difference`]) keeps its own size along the arc however near the two
//! are, and it is what the faces' section is traced on, so an edge's crossings found on it are the
//! ends of that section.
//!
//! Sampled, `D` is the form the section is traced on, with the nodes the definitions allow
//! ([`Difference::traced`]), one form for both orders of the pair: what is proved there is proved of
//! that form, and a caller that takes the answer, an empty one too, owes that the surfaces cross
//! where it does ([`Owed::BandNode`](scx_num::cert::Owed::BandNode), row PF7135). Under
//! [`Proofs::Prove`] it is the recorded tori's own ([`Difference::of`]), its sign counts how far
//! either surface may lie from its torus, and what is proved is proved of the two surfaces (row
//! PF8449).
//!
//! The arc is one rational quadratic, `D` along it a polynomial of degree 6 with a bound of its
//! coefficients' error. Each crossing given is a proved change of `D`'s sign within [`NEAR`] of the
//! coincidence, and `D` is proved to keep its sign between them.
//!
//! That is proved of the rational arc on `[0, 1]`. What is given is a parameter of the curve asked
//! about, so the curve's own point there, enclosed, is held to the arc's by as much again, and the
//! curve's ends to the arc's ([`Arc::stands_off`]): the arc's making, a shifted angle's rounding and
//! the way back to the parameter are all in that distance.

use scx_algo::bernstein::{Bernstein2, Bounded, RootLimits, bernstein_roots};
use scx_curve::{Circle, Curve};
use scx_num::cert::Proofs;
use scx_num::expansion::Expansion;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::vector3d::Vec3;
use scx_nurbs::NurbsCurve;
use scx_surface::{SpindleTorus, TorusPart};

use super::difference::{Difference, SpindlePair};
use super::net::up;
use super::zeros::{casteljau_err, restrict1};

/// The longest circle's arc read, in radians: a meridian of a lemon from apex to apex is under
/// half a turn, and the weight of a rational quadratic's middle point falls to 0 there.
const WIDEST: f64 = 3.0;

/// How near a crossing's place is proved on the arc, and the curve's point at its parameter to that
/// place, over the coincidence.
const NEAR: f64 = 1.0 / 8.0;

/// The rounding of a weight, over it.
const WEIGHT: f64 = 8.0 * f64::EPSILON;

/// The most times a stretch between two crossings is halved to prove its sign.
const HALVINGS: u32 = 24;

/// How an arc's own parameter follows from its place on `[0, 1]`.
#[derive(Clone, Copy, Debug)]
enum Along {
    /// A circle's angle: the arc's middle, and the sine and cosine of half of it.
    Angle(f64, f64, f64),
    /// A NURBS curve's parameter: its first, and its length.
    Even(f64, f64),
}

/// An arc as one rational quadratic about the point `c`: three weights, all over 0, and the
/// controls' offsets from `c` by their weights, each component within `err` of its place.
#[derive(Clone, Copy, Debug)]
struct Arc {
    c: [f64; 3],
    z: [Vec3; 3],
    w: [f64; 3],
    err: f64,
    along: Along,
}

impl Arc {
    fn of(curve: &Curve, over: Extent1d) -> Option<Self> {
        let arc = match curve {
            Curve::Circle(c) => Self::circle(c, over),
            Curve::Nurbs(n) => Self::nurbs(n, over),
            _ => None,
        }?;
        let sound = arc.err.is_finite() && arc.w.iter().all(|w| *w > 0.0 && w.is_finite());
        sound.then_some(arc)
    }

    fn circle(c: &Circle, over: Extent1d) -> Option<Self> {
        let half = 0.5 * over.length();
        if !(half > 0.0 && 2.0 * half <= WIDEST) {
            return None;
        }
        let f = c.frame();
        let mid = over.mid();
        let (sin_m, cos_m) = fmath::sin_cos(mid);
        let (sin_h, cos_h) = fmath::sin_cos(half);
        let r = c.radius().mm();
        // The directions to the arc's middle and along it there.
        let (x, y) = (f.x().as_vec(), f.y().as_vec() * c.sense().sign());
        let (to, on) = (x * cos_m + y * sin_m, y * cos_m - x * sin_m);
        let o = f.origin();
        Some(Self {
            c: [o.x, o.y, o.z],
            z: [
                (to * cos_h - on * sin_h) * r,
                to * r,
                (to * cos_h + on * sin_h) * r,
            ],
            w: [1.0, cos_h, 1.0],
            // Two turns of the frame's axes, by the middle's angle and by half the arc's: under 7.
            err: up(8.0 * f64::EPSILON * r),
            along: Along::Angle(mid, sin_h, cos_h),
        })
    }

    /// A NURBS curve of one rational quadratic span, as a revolution's meridian is written: clamped,
    /// so that its three points are the span's own controls.
    fn nurbs(n: &NurbsCurve<3>, over: Extent1d) -> Option<Self> {
        let (&[p0, p1, p2], &[w0, w1, w2]) = (n.points(), n.weights()?) else {
            return None;
        };
        let k = n.knot_vector();
        let d = k.domain();
        let (a, b) = (
            (over.min() - d.min()) / d.length(),
            (over.max() - d.min()) / d.length(),
        );
        if k.degree() != 2 || !k.is_clamped() || !(a >= 0.0 && b <= 1.0 && a < b) {
            return None;
        }
        let c = p1;
        let top = w0.max(w1).max(w2);
        let w = [w0, w1, w2].map(|w| w / top);
        let offset = |p: [f64; 3], w: f64| {
            let ([x, y, z], [cx, cy, cz]) = (p, c);
            Vec3::new((x - cx) * w, (y - cy) * w, (z - cz) * w)
        };
        let [w0, w1, w2] = w;
        let z = [offset(p0, w0), offset(p1, w1), offset(p2, w2)];
        let size = [p0, p1, p2]
            .iter()
            .flatten()
            .fold(0.0_f64, |m, x| m.max(x.abs()));
        let whole = Self {
            c,
            z,
            w,
            err: up(8.0 * f64::EPSILON * size),
            along: Along::Even(over.min(), over.length()),
        };
        whole.part([a, b])
    }

    /// The arc's own parameter at the place `s`.
    fn param(&self, s: f64) -> f64 {
        match self.along {
            Along::Angle(mid, sin_h, cos_h) => {
                let q = 1.0 - s;
                let along = sin_h * (s * s - q * q);
                let out = cos_h * (s * s + q * q) + 2.0 * s * q;
                mid + fmath::atan2(along, out)
            }
            Along::Even(from, len) => from + s * len,
        }
    }

    /// The stretch `[a, b]` of it, as an arc of its own; its parameter is not kept.
    fn part(&self, [a, b]: [f64; 2]) -> Option<Self> {
        let cut = |v: [f64; 3]| -> Option<[f64; 3]> { restrict1(&v, a, b).try_into().ok() };
        let [x, y, z] = [
            cut(self.z.map(|v| v.x))?,
            cut(self.z.map(|v| v.y))?,
            cut(self.z.map(|v| v.z))?,
        ];
        let ([x0, x1, x2], [y0, y1, y2], [z0, z1, z2]) = (x, y, z);
        let size = self.z.iter().fold(0.0_f64, |m, v| m.max(v.length()));
        // Each cut is two rounds of means; an end left as it is is not cut (`restrict1`).
        let cuts = f64::from(u8::from(a > 0.0)) + f64::from(u8::from(b < 1.0));
        Some(Self {
            err: up(self.err + cuts * 4.0 * f64::EPSILON * size),
            z: [
                Vec3::new(x0, y0, z0),
                Vec3::new(x1, y1, z1),
                Vec3::new(x2, y2, z2),
            ],
            w: cut(self.w)?,
            ..*self
        })
    }

    /// The least and the largest weight.
    fn weights(&self) -> (f64, f64) {
        let [a, b, c] = self.w;
        (a.min(b).min(c), a.max(b).max(c))
    }

    /// `c` from the point `o`, exactly.
    fn centre(&self, o: [f64; 3]) -> [Expansion; 3] {
        let ([x, y, z], [ox, oy, oz]) = (self.c, o);
        [
            Expansion::difference(x, ox),
            Expansion::difference(y, oy),
            Expansion::difference(z, oz),
        ]
    }

    /// The controls from the point `o`, enclosed: the arc lies in their hull.
    fn controls(&self, o: [f64; 3]) -> [Vec3<Ivl>; 3] {
        let [x, y, z] = self.centre(o).map(|c| c.enclosure());
        let e = Ivl::new(-self.err, self.err);
        let mut out = [Vec3::new(x, y, z); 3];
        for ((p, z), w) in out.iter_mut().zip(self.z).zip(self.w) {
            // A weight is within a few roundings of its own.
            let w = Ivl::new(w * (1.0 - WEIGHT), w * (1.0 + WEIGHT));
            let part = |c: Ivl, z: f64| c + (Ivl::from(z) + e) / w;
            *p = Vec3::new(part(p.x, z.x), part(p.y, z.y), part(p.z, z.z));
        }
        out
    }

    /// A box of `wide` about the place at `s`, from the point `o`.
    fn about(&self, s: f64, o: [f64; 3], wide: f64) -> [Ivl; 3] {
        let q = 1.0 - s;
        let b = [q * q, 2.0 * s * q, s * s];
        let (mut z, mut w) = (Vec3::ZERO, 0.0);
        for ((b, zi), wi) in b.into_iter().zip(self.z).zip(self.w) {
            z += zi * b;
            w += wi * b;
        }
        let ([x, y, h], [cx, cy, ch]) = (
            [z.x / w, z.y / w, z.z / w],
            self.centre(o).map(|c| c.enclosure()),
        );
        [(cx, x), (cy, y), (ch, h)]
            .map(|(c, x)| c + Ivl::from(x) + Ivl::new(-wide - self.err, wide + self.err))
    }

    /// An upper bound of the distance from `curve`'s point at its parameter `t` to the arc's at the
    /// place `s`, both enclosed.
    fn stands_off(&self, curve: &Curve, t: f64, s: f64) -> f64 {
        let i = Ivl::from;
        let q = i(1.0) - i(s);
        let b = [q.square(), i(2.0) * i(s) * q, i(s).square()];
        let e = Ivl::new(-self.err, self.err);
        let (mut z, mut w) = ([i(0.0); 3], i(0.0));
        for ((b, zi), wi) in b.into_iter().zip(self.z).zip(self.w) {
            for (z, x) in z.iter_mut().zip([zi.x, zi.y, zi.z]) {
                *z = *z + b * (i(x) + e);
            }
            w = w + b * Ivl::new(wi * (1.0 - WEIGHT), wi * (1.0 + WEIGHT));
        }
        let p = curve.point_over(i(t));
        let ([x, y, h], [cx, cy, ch]) = (z.map(|z| z / w), self.c);
        let gap = Vec3::new(p.x - i(cx) - x, p.y - i(cy) - y, p.z - i(ch) - h);
        let far = gap.norm().hi;
        if far.is_nan() { f64::INFINITY } else { far }
    }

    /// An upper bound of the distance from any point of the arc to the torus `t`: from its
    /// controls' own meridian plane, and in it from the part's circle, whose power along the arc is
    /// a quartic over the weights squared. It holds for any arc, and is of the size of rounding for a
    /// meridian of `t`.
    fn off(&self, t: &SpindleTorus) -> f64 {
        let i = Ivl::from;
        let p = self.controls([t.origin.x, t.origin.y, t.origin.z]);
        let scaled = |v: Vec3<Ivl>, k: Ivl| Vec3::new(v.x * k, v.y * k, v.z * k);
        let less = |a: Vec3<Ivl>, b: Vec3<Ivl>| Vec3::new(a.x - b.x, a.y - b.y, a.z - b.z);
        let a = t.axis.map(i);
        let a = scaled(a, i(1.0) / a.norm());
        let [_, mid, _] = p;
        let out = less(mid, scaled(a, mid.dot(a)));
        let out = scaled(out, i(1.0) / out.norm());
        let n = Vec3::new(
            out.y * a.z - out.z * a.y,
            out.z * a.x - out.x * a.z,
            out.x * a.y - out.y * a.x,
        );
        let plane = p.iter().fold(0.0_f64, |m, p| m.max(p.dot(n).mag()));
        let centre = scaled(
            out,
            i(match t.part {
                TorusPart::Lemon => -t.major,
                TorusPart::Apple => t.major,
            }),
        );
        let [p0, p1, p2] = p.map(|p| less(p, centre));
        let [w0, w1, w2] = self.w.map(i);
        let rr = i(t.minor).square();
        let power = |a: Vec3<Ivl>, b: Vec3<Ivl>| a.dot(b) - rr;
        let power = [
            w0 * w0 * power(p0, p0),
            w0 * w1 * power(p0, p1),
            (w0 * w2 * power(p0, p2) + i(2.0) * w1 * w1 * power(p1, p1)) / i(3.0),
            w1 * w2 * power(p1, p2),
            w2 * w2 * power(p2, p2),
        ];
        let most = power.iter().fold(0.0_f64, |m, c| m.max(c.mag()));
        let (least, _) = self.weights();
        let all = (i(plane) + i(most) / (i(least).square() * i(t.minor))).hi;
        if all.is_nan() { f64::INFINITY } else { all }
    }
}

/// The sign of `D` along the stretch `[a, b]` of the arc, where it is proved to keep one: `Some(true)`
/// where positive, `None` where neither is proved. `err` bounds `D`'s error over a stretch.
fn sign_over(
    c: &[f64],
    [a, b]: [f64; 2],
    err: &impl Fn([f64; 2]) -> Option<f64>,
    left: u32,
) -> Option<bool> {
    let p = restrict1(c, a, b);
    let e = err([a, b])?;
    if p.iter().all(|x| *x > e) {
        return Some(true);
    }
    if p.iter().all(|x| *x < -e) {
        return Some(false);
    }
    // Ends told apart, or an end no shorter stretch can tell, hold no one sign.
    let (first, last) = (*p.first()?, *p.last()?);
    if left == 0 || first * last <= 0.0 {
        return None;
    }
    let m = 0.5 * (a + b);
    let first = sign_over(c, [a, m], err, left - 1)?;
    (sign_over(c, [m, b], err, left - 1)? == first).then_some(first)
}

/// Whether the polynomial of Bernstein coefficients `c`, each within `err` of its own, is proved to
/// rise all along `[a, b]`, or to fall: it has at most one zero there.
fn one_way(c: &[f64], [a, b]: [f64; 2], err: f64) -> bool {
    let p = restrict1(c, a.max(0.0), b.min(1.0));
    let least = 2.0 * err;
    let steps = || p.iter().zip(p.iter().skip(1)).map(|(x, y)| y - x);
    steps().all(|d| d > least) || steps().all(|d| d < -least)
}

impl SpindlePair {
    /// The parameters at which the stretch `over` of `curve`, a meridian of the first part, crosses
    /// the second, ascending: every one, the curve's point at each proved to within a quarter of
    /// `reach`, the coincidence, of the crossing. `None` where the form does not decide them: the arc touches the second part or
    /// runs along it, an end of it lies within `reach` of it, `curve` is no meridian of the first, or
    /// its parameters are too coarse to name the places.
    ///
    /// Under [`Proofs::Sample`] they are the crossings of the form the section is traced on, and
    /// nothing is proved of the surfaces: whoever takes the answer owes that, `Some` of none as well
    /// ([`Owed::BandNode`](scx_num::cert::Owed::BandNode)). In
    /// every other mode they are the surfaces' own: between two of them the arc is proved off the
    /// second surface, wherever within their recorded distances from the tori the two lie, and at
    /// each it changes sides, once on the tori themselves. That the surfaces, so near their tori,
    /// change sides no more often there is not proved: several crossings within that small part of
    /// `reach` are read as one place.
    #[must_use]
    pub fn meridian_crossings(
        &self,
        curve: &Curve,
        over: Extent1d,
        reach: f64,
        proofs: Proofs,
    ) -> Option<Vec<f64>> {
        let sampled = matches!(proofs, Proofs::Sample);
        let [own, _] = self.tori();
        let arc = Arc::of(curve, over)?;
        let off = arc.off(own);
        // A meridian but for rounding, not a curve that is only near one.
        if off > NEAR * NEAR * reach {
            return None;
        }
        // The curve's ends are the arc's, but for less than what an end is proved off by below.
        let named = NEAR * reach;
        if arc.stands_off(curve, over.min(), 0.0) > named
            || arc.stands_off(curve, over.max(), 1.0) > named
        {
            return None;
        }
        let (d, o) = if sampled {
            Difference::traced(self)?
        } else {
            (Difference::of(self)?, own.origin)
        };
        let o = [o.x, o.y, o.z];
        let read = |g: fn(&Vec3) -> f64| -> Option<Bounded> {
            Some(Bounded {
                f: Bernstein2::new(2, 0, arc.z.iter().map(g).collect()).ok()?,
                err: arc.err,
            })
        };
        let z = [read(|v| v.x)?, read(|v| v.y)?, read(|v| v.z)?];
        let w = Bounded {
            f: Bernstein2::new(2, 0, arc.w.to_vec()).ok()?,
            err: WEIGHT,
        };
        let g = d.about(&z, &w, &arc.centre(o))?;
        let p = arc.controls(o);
        let coeffs = g.f.coefficients();
        // `D` moves by at most this along a stretch where the arc stands off its own torus, by
        // weights of 1 at most: with the form's slope there, which falls to 0 at an apex.
        let rounding = casteljau_err(&g, 64);
        let err = |at: [f64; 2]| -> Option<f64> {
            let p = arc.part(at)?.controls(o);
            let over = |g: fn(&Vec3<Ivl>) -> Ivl| {
                let [a, b, c] = p.each_ref().map(g);
                a.hull(b).hull(c)
            };
            let y = [over(|v| v.x), over(|v| v.y), over(|v| v.z)];
            let off = if sampled {
                d.own_margin(y, off)
            } else {
                d.margins(y, 0.0, off).0
            };
            Some(up(rounding + off))
        };
        // An end within the coincidence of the other part is a vertex's contact.
        let (light, heavy) = arc.weights();
        for (s, v) in [(0.0, coeffs.first()?), (1.0, coeffs.last()?)] {
            let y = arc.about(s, o, 4.0 * reach);
            let apart = v.abs() > up(d.margins(y, reach, off).0 + err([s, s])?);
            if !apart && !d.by_other_part(y, reach, off) {
                return None;
            }
        }
        // `near` along `[0, 1]` moves the place by at most [`NEAR`] of the coincidence.
        let [a, b, c] = p.map(|p| Vec3::new(p.x.mid(), p.y.mid(), p.z.mid()));
        let step = (b - a).length().max((c - b).length());
        let near = NEAR * reach / (2.0 * step * (heavy / light) * (heavy / light));
        if !(near > 0.0 && near < NEAR) {
            return None;
        }
        let roots = bernstein_roots(coeffs, 0.0, 1.0, RootLimits::DEFAULT);
        let mut from = 0.0;
        let mut last: Option<bool> = None;
        let mut found: Vec<f64> = Vec::with_capacity(roots.places.len());
        for s in roots.places.iter().copied().map(Some).chain([None]) {
            let to = s.map_or(1.0, |s| s - near);
            if to <= from {
                return None;
            }
            let sign = sign_over(coeffs, [from, to], &err, HALVINGS)?;
            if last == Some(sign) {
                return None;
            }
            last = Some(sign);
            if let Some(s) = s {
                if !sampled && !one_way(coeffs, [s - near, s + near], rounding) {
                    return None;
                }
                let y = arc.about(s, o, 2.0 * reach);
                if d.on_field_part(y) {
                    let t = arc.param(s);
                    let after = found.last().copied().unwrap_or_else(|| over.min());
                    if !(after < t && t < over.max() && arc.stands_off(curve, t, s) <= named) {
                        return None;
                    }
                    found.push(t);
                } else if !d.by_other_part(y, reach, off) {
                    return None;
                }
                from = s + near;
            }
        }
        Some(found)
    }
}

#[cfg(test)]
#[path = "tests/spindle_edge.rs"]
mod tests;
