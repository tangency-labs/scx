// Written for solidcorex. Apache-2.0.
//! A ball between a post and a pointed pin. The independent variable is the angle about
//! the pin, measured from the post's axis. In the half plane at that angle the pin's
//! offset is a straight line followed by a circular arc. The post's offset cuts it once.

use super::{Rolling, Station, arc_middle, exact, vector};
use scx_num::interval::Ivl;
use scx_num::series::{GnScalar, Ser, Trunc};
use scx_num::trig::{Ranged, Trig};
use scx_num::vector3d::Vec3;

#[derive(Clone, Copy)]
pub(crate) struct Track {
    /// Pin axis towards its shank, common perpendicular, post axis.
    pub(crate) axes: [Vec3; 3],
    pub(crate) post: f64,
    /// Axial distance to the rim from the intersection of the axes, and rim radius.
    pub(crate) h: f64,
    pub(crate) a: f64,
    pub(crate) half: f64,
    pub(crate) r: f64,
    pub(crate) rim: bool,
}

impl Track {
    /// Enclose the radial coordinate q at s = sin²(t). The post gives the positive
    /// x = sqrt((R+r)² - s q²). Relative to the point where the offset line meets
    /// the arc, the line's residual is (q-qc) cos b - (x-xc) sin b. On the arc
    /// use (h-x)² + (q-a)² - r². Both increase in q and in s, since x < h and
    /// the arc is above a. Require a bracket, including at a change of contact.
    fn radial(self, s: f64) -> Option<Ivl> {
        let [a, h, r, p, s] = [self.a, self.h, self.r, self.post, s].map(Ivl::from);
        let (sin, cos) = Ivl::from(self.half).sin_cos();
        let residual = |v: f64| {
            let q = Ivl::from(v);
            let d = (p + r).sqr() - s * q.sqr();
            if !d.is_positive() {
                return None;
            }
            let dx = h - Trig::sqrt(d);
            Some(if self.rim {
                dx.sqr() + (q - a).sqr() - r.sqr()
            } else {
                (q - a) * cos + dx * sin - r
            })
        };
        let mut lo = if self.rim {
            (a + Ivl::from(0.5) * r * cos).lo
        } else {
            0.0
        };
        let mut hi = (a + r).hi;
        let slope = if self.rim {
            Ivl::from(2.0) * (Ivl::from(lo) - a)
        } else {
            cos
        };
        if !slope.is_positive() || residual(lo)?.hi >= 0.0 || residual(hi)?.lo <= 0.0 {
            return None;
        }
        loop {
            let mid = lo.midpoint(hi);
            if mid == lo || mid == hi {
                return Some(Ivl::checked(lo, hi));
            }
            let value = residual(mid)?;
            if value.lo > 0.0 {
                hi = mid;
            } else if value.hi < 0.0 {
                lo = mid;
            } else {
                // The derivative is at least slope throughout the bracket.
                return Some(Ivl::from(mid) - value / slope);
            }
        }
    }

    /// The two offsets fix each successive Taylor coefficient by the same two by
    /// two system. Its determinant is positive on both pieces of the pin offset.
    fn centre<T: GnScalar + Trig>(self, s: &Ser<T>, tr: Trunc) -> Option<[Ser<T>; 2]> {
        let [a, h, r, p] = [self.a, self.h, self.r, self.post].map(T::of);
        let (sin, cos) = T::of(self.half).sin_cos();
        let s0 = s.at(0, 0);
        let (low, high) = s0.ends();
        let range = Ivl::checked(self.radial(high)?.lo, self.radial(low)?.hi);
        let q0 = T::from_ivl(range).unwrap_or_else(|| T::of(range.mid()));
        let square = (p + r).sqr() - s0 * q0.sqr();
        if !square.is_positive() {
            return None;
        }
        let x0 = Trig::sqrt(square);
        let (gx, gq) = if self.rim {
            (x0 - h, q0 - a)
        } else {
            (-sin, cos)
        };
        let b = q0 * s0;
        let det = x0 * gq - b * gx;
        if !det.is_positive() {
            return None;
        }
        let (mut x, mut q) = (exact(x0), exact(q0));
        for n in 1..=4 {
            let xx = x.mul(&x, tr).at(n, 0);
            let qq = q.mul(&q, tr);
            let f = (xx + qq.mul(s, tr).at(n, 0)) * T::of(0.5);
            let g = if self.rim {
                (xx + qq.at(n, 0)) * T::of(0.5)
            } else {
                T::of(0.0)
            };
            x.set(n, 0, (b * g - gq * f) / det);
            q.set(n, 0, (gx * f - x0 * g) / det);
        }
        Some([x, q])
    }
}

impl Rolling for Track {
    fn station<T: GnScalar + Trig>(&self, t: T) -> Option<Station<T>> {
        let tr = Trunc::new(4, 0).ok()?;
        let (sin, cos) = t.sin_cos();
        let (mut sn, mut cs) = (exact(sin), exact(cos));
        for (i, n) in (1..=4).zip([1.0, 2.0, 3.0, 4.0]) {
            sn.set(i, 0, cs.at(i - 1, 0) / T::of(n));
            cs.set(i, 0, -sn.at(i - 1, 0) / T::of(n));
        }
        let mut s = sn.mul(&sn, tr);
        s.set(0, 0, sin.sqr().clip(0.0, 1.0));
        let [x, q] = self.centre(&s, tr)?;
        let [axis, y, z] = self.axes.map(vector);
        let radial = y.times(&sn, tr).add(&z.times(&cs, tr), tr);
        let along = axis.times(&x, tr);
        let c = along.add(&radial.times(&q, tr), tr);
        let r = T::of(self.r);
        let post = along
            .add(&y.times(&sn.mul(&q, tr), tr), tr)
            .times(&exact(-T::of(1.0) / (T::of(self.post) + r)), tr);
        let pin = if self.rim {
            axis.times(&exact(T::of(self.h)), tr)
                .add(&radial.times(&exact(T::of(self.a)), tr), tr)
                .sub(&c, tr)
                .times(&exact(T::of(1.0) / r), tr)
        } else {
            let (sine, cosine) = T::of(self.half).sin_cos();
            axis.times(&exact(sine), tr)
                .sub(&radial.times(&exact(cosine), tr), tr)
        };
        let (mid, weight) = arc_middle(&c, [&post, &pin], r, tr)?;
        Some(Station {
            points: [
                c.add(&post.times(&exact(r), tr), tr),
                mid,
                c.add(&pin.times(&exact(r), tr), tr),
            ],
            weight,
            centre: c,
            to_ball: post,
            tangent: y.times(&cs, tr).sub(&z.times(&sn, tr), tr),
        })
    }

    // The only changes of branch are the angles that partition the runs.
    // Identify the side at an interior station and prove that the entire
    // span remains on the positive side of the post and short of the shank.
    fn clear(&self, over: &Station<Ivl>, middle: &Station<Ivl>) -> bool {
        let axial =
            |s: &Station<Ivl>| super::coefficient(&s.centre, 0).dot(self.axes[0].map(Ivl::from));
        let h = Ivl::from(self.h);
        let x = axial(over);
        let (sin, _) = Ivl::from(self.half).sin_cos();
        let beyond = axial(middle) - (h - Ivl::from(self.r) * sin);
        x.is_positive()
            && (h - x).is_positive()
            && if self.rim {
                beyond.lo > 0.0
            } else {
                beyond.hi < 0.0
            }
    }

    fn radius(&self) -> f64 {
        self.r
    }
    fn piece(&self, _: f64) -> Self {
        *self
    }
}
