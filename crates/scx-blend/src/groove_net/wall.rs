// Written for solidcorex. Apache-2.0.
//! A pointed pin on a plane (#1103). Measure x from the centre of its rim towards
//! the shaft, q out from the axis. In each meridian the offset plane is
//! k x + l q = r - gap, where k and l are the wall normal's axial and radial
//! components. Its intersection with the pin offset runs along a line, a circle
//! and a second line. Evaluate each over its own interval, including both ends.

use std::f64::consts::{PI, TAU};

use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::series::{GnScalar, Ser, Trunc};
use scx_num::trig::Trig;
use scx_num::vector3d::Vec3;

use super::{Rolling, Station, arc_middle, coefficient, exact, root, vector};

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub(crate) enum Contact {
    Cone,
    Rim,
    Shaft,
}

#[derive(Clone, Copy)]
pub(crate) struct Wall {
    /// Pin axis, direction at a quarter turn, direction of least wall clearance.
    pub(crate) axes: [Vec3; 3],
    pub(crate) normal: Vec3,
    pub(crate) gap: f64,
    pub(crate) a: f64,
    pub(crate) half: f64,
    pub(crate) r: f64,
    pub(crate) contact: Contact,
    /// The resolution: less of the cone or the shaft than this is none.
    pub(crate) res: f64,
}

impl Wall {
    /// At the ends of the rim arc (x,q) is (-r sin b, a+r cos b) or
    /// (0,a+r). Substitution gives both changes as values of l, which
    /// increases from -skew to skew over the first half turn. The cone
    /// portion must stay in one piece: its two ends meet the exact rim.
    ///
    /// A strip of the shaft or a lune of the cone that is nowhere as deep as the resolution
    /// is no face: the ball stays on the rim there. A run on the rim shorter than that
    /// is no edge, and goes to the run beside it.
    pub(crate) fn runs(self) -> Vec<(Contact, f64, f64)> {
        let ([axis, _, start], res) = (self.axes, self.res);
        let k = axis.dot(self.normal);
        let skew = -start.dot(self.normal);
        let (sin, cos) = fmath::sin_cos(self.half);
        let h = self.r - self.gap;
        let shaft = h / (self.a + self.r);
        let cone = (h + k * self.r * sin) / (self.a + self.r * cos);
        if self.past_rim() <= 0.0 {
            return Vec::new();
        }
        // both deepest places are on the meridians of least and of most clearance
        let on_shaft = (h + skew * (self.a + self.r)) / k >= res;
        let on_cone = self.short_of_rim() >= res;
        let mut cuts = vec![0.0, TAU];
        for (l, there) in [(shaft, on_shaft), (cone, on_cone)] {
            if there && -skew < l && l < skew {
                let t = fmath::acos(-l / skew);
                if t * self.a < 0.5 * res {
                    // the rim's run about the start
                    continue;
                }
                if (PI - t) * self.a >= 0.5 * res {
                    cuts.extend([t, TAU - t]);
                }
            }
        }
        if cuts.len() == 2 {
            cuts.push(PI);
        }
        cuts.sort_by(f64::total_cmp);
        let mut runs = Vec::new();
        for (&lo, &hi) in cuts.iter().zip(cuts.iter().skip(1)) {
            let l = -skew * fmath::cos(0.5 * (lo + hi));
            let contact = if on_shaft && l < shaft {
                Contact::Shaft
            } else if on_cone && l > cone {
                Contact::Cone
            } else {
                Contact::Rim
            };
            runs.push((contact, lo, hi));
        }
        runs
    }

    /// How far the foot on the cone, carried on past the rim, stands past it along the ruling of
    /// least clearance: not above 0 where the whole round stays on the cone.
    pub(crate) fn past_rim(self) -> f64 {
        self.foot(self.axes[2].dot(self.normal))
    }

    /// How far the foot on the cone stays short of the rim along the ruling of most clearance.
    fn short_of_rim(self) -> f64 {
        -self.foot(-self.axes[2].dot(self.normal))
    }

    /// The foot on the cone along its ruling, from the rim towards the shaft, where the wall's
    /// normal has the radial part `l`.
    fn foot(self, l: f64) -> f64 {
        let k = self.axes[0].dot(self.normal);
        let (sin, cos) = fmath::sin_cos(self.half);
        // (rim + d along + r n) . normal + gap = r, along = (cos, sin), n = (-sin, cos)
        let short = self.r - self.gap + self.r * k * sin - l * (self.a + self.r * cos);
        short / (k * cos + l * sin)
    }

    fn centre<T: GnScalar + Trig>(self, l: &Ser<T>, tr: Trunc) -> Option<[Ser<T>; 2]> {
        let [a, r, k, gap] = [self.a, self.r, self.axes[0].dot(self.normal), self.gap].map(T::of);
        let h = exact(r - gap);
        let one = T::of(1.0);
        // Invert only positive denominators, including for the enclosure over a span.
        let inverse = |den: &Ser<T>| {
            let u = den.inv_sqrt(tr).ok()?;
            Some(u.mul(&u, tr))
        };
        match self.contact {
            Contact::Shaft => {
                let q = a + r;
                Some([h.sub(&l.scale(q, tr), tr).scale(one / k, tr), exact(q)])
            }
            Contact::Cone => {
                // (q-a) cos b - x sin b = r
                let (s, c) = T::of(self.half).sin_cos();
                let den = exact(k * c).add(&l.scale(s, tr), tr);
                let x = h
                    .scale(c, tr)
                    .sub(&l.scale(a * c + r, tr), tr)
                    .mul(&inverse(&den)?, tr);
                let q = exact(a + r / c).add(&x.scale(s / c, tr), tr);
                Some([x, q])
            }
            Contact::Rim => {
                // The outward intersection of the line with x² + (q-a)² = r².
                let d = exact(k * k).add(&l.mul(l, tr), tr);
                let w = h.sub(&l.scale(a, tr), tr);
                let (v, _) = root(&d.scale(r * r, tr).sub(&w.mul(&w, tr), tr), tr)?;
                let inv = inverse(&d)?;
                let x = w.scale(k, tr).sub(&l.mul(&v, tr), tr).mul(&inv, tr);
                let q = exact(a).add(&l.mul(&w, tr).add(&v.scale(k, tr), tr).mul(&inv, tr), tr);
                Some([x, q])
            }
        }
    }
}

impl Rolling for Wall {
    fn station<T: GnScalar + Trig>(&self, t: T) -> Option<Station<T>> {
        let tr = Trunc::new(4, 0).ok()?;
        let (sin, cos) = t.sin_cos();
        let (mut sn, mut cs) = (exact(sin), exact(cos));
        for (i, n) in (1..=4).zip([1.0, 2.0, 3.0, 4.0]) {
            sn.set(i, 0, cs.at(i - 1, 0) / T::of(n));
            cs.set(i, 0, -sn.at(i - 1, 0) / T::of(n));
        }
        let [axis, y, z] = self.axes.map(vector);
        let radial = y.times(&sn, tr).add(&z.times(&cs, tr), tr);
        let [x, q] = self.centre(&radial.dot(&vector(self.normal), tr), tr)?;
        let c = axis.times(&x, tr).add(&radial.times(&q, tr), tr);
        let r = T::of(self.r);
        let wall = vector(-self.normal);
        let pin = match self.contact {
            Contact::Cone => {
                let (s, b) = T::of(self.half).sin_cos();
                axis.times(&exact(s), tr)
                    .sub(&radial.times(&exact(b), tr), tr)
            }
            Contact::Rim => radial
                .times(&exact(T::of(self.a)), tr)
                .sub(&c, tr)
                .times(&exact(T::of(1.0) / r), tr),
            Contact::Shaft => radial.times(&exact(T::of(-1.0)), tr),
        };
        let (mid, weight) = arc_middle(&c, [&wall, &pin], r, tr)?;
        Some(Station {
            points: [
                c.add(&wall.times(&exact(r), tr), tr),
                mid,
                c.add(&pin.times(&exact(r), tr), tr),
            ],
            weight,
            centre: c,
            to_ball: wall,
            tangent: y.times(&cs, tr).sub(&z.times(&sn, tr), tr),
        })
    }

    fn clear(&self, over: &Station<Ivl>, middle: &Station<Ivl>) -> bool {
        // runs() has split at every branch change that leaves the resolution or more on both
        // sides. Check the branch to within that in its interior, and keep the cone foot strictly
        // above the apex throughout.
        let axis = self.axes[0].map(Ivl::from);
        let x = coefficient(&middle.centre, 0).dot(axis);
        let (sin, cos) = Ivl::from(self.half).sin_cos();
        let beyond = x + Ivl::from(self.r) * sin;
        let res = self.res;
        match self.contact {
            Contact::Cone => {
                beyond.hi < res
                    && (coefficient(&over.points[2], 0).dot(axis) * sin + Ivl::from(self.a) * cos)
                        .is_positive()
            }
            Contact::Rim => beyond.lo > -res && x.hi < res,
            Contact::Shaft => x.lo > -res,
        }
    }

    fn radius(&self) -> f64 {
        self.r
    }
    fn piece(&self, _: f64) -> Self {
        *self
    }
}
