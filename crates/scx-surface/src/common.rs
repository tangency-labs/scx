// Written for solidcorex. Apache-2.0.
//! What the kinds share: the placement in effective axes, the separable form of a surface of
//! revolution, and its jet.
//!
//! Cylinder, cone, sphere and torus are `S(u, v) = O + f(v) D(u) + g(v) Z`, where
//! `D(u) = cos phi(u) X + sin phi(u) Y` and `Z` is the frame's z times the kind's sense
//! (research 63 D14: a mirror keeps the frame right-handed and reverses the sense, so the uv
//! map is unchanged). Then `d^(i+j) S / du^i dv^j = f^(j)(v) D^(i)(u)`, plus `g^(j)(v) Z`
//! when `i = 0`.

use scx_num::frame::{Frame, Sense};
use scx_num::ring::Ring;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};

use scx_curve::arcs::ArcTrig;
use scx_num::eft::two_sum;
use scx_num::jet::SurfaceJet;

/// A frame's origin and axes, z times the sense.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Axes {
    pub(crate) o: Point3,
    pub(crate) x: Vec3,
    pub(crate) y: Vec3,
    pub(crate) z: Vec3,
}

impl Axes {
    pub(crate) fn new(frame: &Frame, sense: Sense) -> Self {
        Self {
            o: frame.origin(),
            x: *frame.x(),
            y: *frame.y(),
            z: *frame.z() * sense.sign(),
        }
    }

    /// `p`'s coordinates along `X`, `Y` and `Z`: the radial pair and the height.
    pub(crate) fn local(&self, p: Point3) -> (f64, f64, f64) {
        let d = p - self.o;
        (d.dot(self.x), d.dot(self.y), d.dot(self.z))
    }

    /// `v`'s parts along `X`, `Y` and `Z`, each with a bound of its error: none along an axis that
    /// is one of the world's, where the part is a coordinate of `v`.
    pub(crate) fn along(&self, v: Vec3) -> ([f64; 3], [f64; 3]) {
        let error = |a: Vec3| {
            let parts = [(v.x, a.x), (v.y, a.y), (v.z, a.z)];
            if parts.iter().all(|(_, a)| *a == 0.0 || a.abs() == 1.0)
                && parts.iter().filter(|(_, a)| *a != 0.0).count() == 1
            {
                return 0.0;
            }
            4.0 * f64::EPSILON * parts.iter().map(|(v, a)| (v * a).abs()).sum::<f64>()
        };
        let axes = [self.x, self.y, self.z];
        (axes.map(|a| v.dot(a)), axes.map(error))
    }

    /// [`Self::local`], each coordinate with a bound of its error: roundings of the distance
    /// from the axes' origin, however far off both stand.
    pub(crate) fn local_within(&self, p: Point3) -> ([f64; 3], [f64; 3]) {
        // `p - o` with its residual, exactly.
        let (x, y, z) = (
            two_sum(p.x, -self.o.x),
            two_sum(p.y, -self.o.y),
            two_sum(p.z, -self.o.z),
        );
        let (at, mut err) = self.along(Vec3::new(x.0, y.0, z.0));
        for (e, a) in err.iter_mut().zip([self.x, self.y, self.z]) {
            *e += (x.1 * a.x).abs() + (y.1 * a.y).abs() + (z.1 * a.z).abs();
            *e *= 1.0 + 8.0 * f64::EPSILON;
        }
        (at, err)
    }

    /// `cos X + sin Y`.
    pub(crate) fn radial(&self, (c, s): (f64, f64)) -> Vec3 {
        self.x * c + self.y * s
    }

    /// `O + f (c X + s Y) + g Z`: [`Self::at_in`] in `f64`, so `point` and `eval` agree to the
    /// bit.
    pub(crate) fn at(&self, cs: (f64, f64), f: f64, g: f64) -> Point3 {
        self.at_in(cs, f, g)
    }

    /// `O + f (c X + s Y) + g Z` in any ring.
    pub(crate) fn at_in<T: Ring>(&self, (c, s): (T, T), f: T, g: T) -> Point3<T> {
        let l = T::lift;
        let fc = f * c;
        let fs = f * s;
        Point3::new(
            l(self.o.x) + fc * l(self.x.x) + fs * l(self.y.x) + g * l(self.z.x),
            l(self.o.y) + fc * l(self.x.y) + fs * l(self.y.y) + g * l(self.z.y),
            l(self.o.z) + fc * l(self.x.z) + fs * l(self.y.z) + g * l(self.z.z),
        )
    }

    /// The axes at one `u`: `D(u)` and its derivatives from the trig `u` there.
    pub(crate) fn at_u<const D: usize>(&self, u: &ArcTrig<D>) -> AxesAt<D> {
        AxesAt {
            o: self.o.to_vec(),
            z: self.z,
            radial: self.radial(u.value),
            derivs: std::array::from_fn(|i| self.radial(u.nth(i + 1))),
        }
    }
}

/// [`Axes`] at one `u`: `O`, `Z` and `D(u) = c X + s Y` with its first `D` derivatives,
/// built once for every `v` sampled there (XT13).
#[derive(Clone, Copy, Debug)]
pub(crate) struct AxesAt<const D: usize> {
    o: Vec3,
    z: Vec3,
    radial: Vec3,
    derivs: [Vec3; D],
}

impl<const D: usize> AxesAt<D> {
    /// `D^(i)(u)`, zero past `D`.
    fn radial(&self, i: usize) -> Vec3 {
        match i.checked_sub(1) {
            None => self.radial,
            Some(k) => self.derivs.get(k).copied().unwrap_or(Vec3::splat(0.0)),
        }
    }

    /// The jet of `O + f(v) D(u) + g(v) Z`, with `fg(j) = (f^(j)(v), g^(j)(v))`.
    pub(crate) fn jet(&self, fg: impl Fn(usize) -> (f64, f64)) -> SurfaceJet<Vec3, D> {
        SurfaceJet::from_fn(|i, j| {
            let (f, g) = fg(j);
            let mut d = self.radial(i) * f;
            if i == 0 {
                d += self.z * g;
            }
            if i == 0 && j == 0 {
                d += self.o;
            }
            d
        })
    }
}

/// A combination of orthonormal axes with unit coefficients, unit within rounding.
pub(crate) fn unit(v: Vec3, fallback: UnitVec3) -> UnitVec3 {
    // `normalized` is `Some` for every vector of length near 1; the fallback is unreachable.
    v.normalized().unwrap_or(fallback)
}

/// The derivative `n` of `x` itself in `x`: `x`, `1`, then `0`.
pub(crate) fn linear(x: f64, n: usize) -> f64 {
    match n {
        0 => x,
        1 => 1.0,
        _ => 0.0,
    }
}

/// `eval_many`'s one check: as many outputs as parameters.
pub(crate) fn check_lengths(uv: &[scx_num::vector2d::Point2], out: &[Point3]) {
    assert_eq!(
        uv.len(),
        out.len(),
        "eval_many: uv and out differ in length"
    );
}
