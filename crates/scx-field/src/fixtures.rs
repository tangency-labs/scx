// Written for solidcorex.
//! Analytic query providers for exercising consumers before the CPU compiler is linked.
//! Interval paths widen every non-exact elementary operation by one representable step
//! (IEEE binary64, nearest rounding with subnormals, correctly rounded square root).
use crate::{Aabb, Error, Field, Interval, Metric, Vec3, check, finite};

/// Analytic sphere provider.
#[derive(Clone, Copy, Debug)]
pub struct Sphere {
    /// Centre.
    pub center: Vec3,
    /// Radius, strictly positive.
    pub radius: f64,
}
/// Analytic axis-aligned box provider.
#[derive(Clone, Copy, Debug)]
pub struct BoxField {
    /// Centre.
    pub center: Vec3,
    /// Positive half lengths.
    pub half: Vec3,
}

fn delta([x, y, z]: Vec3, [a, b, c]: Vec3) -> Vec3 {
    [x - a, y - b, z - c]
}
fn diff(p: Vec3, c: Vec3) -> Result<Vec3, Error> {
    check(finite(p) && finite(c))?;
    let d = delta(p, c);
    if finite(d) {
        Ok(d)
    } else {
        Err(Error::Unknown)
    }
}
fn mag([x, y, z]: Vec3) -> f64 {
    let m = x.abs().max(y.abs()).max(z.abs());
    if m == 0. {
        return 0.;
    }
    let [u, v, w] = [x / m, y / m, z / m];
    m * (u * u + v * v + w * w).sqrt()
}
fn unit(v: Vec3) -> Result<Vec3, Error> {
    let scale = v.into_iter().map(f64::abs).fold(0., f64::max);
    if scale == 0. {
        return Err(Error::Unknown);
    }
    let normalized = v.map(|x| x / scale);
    let r = mag(normalized);
    Ok(normalized.map(|x| x / r))
}
fn scalar(x: f64) -> Result<f64, Error> {
    if x.is_finite() {
        Ok(x)
    } else {
        Err(Error::Unknown)
    }
}
fn up(x: f64) -> Result<f64, Error> {
    scalar(scalar(x)?.next_up())
}
fn down(x: f64) -> Result<f64, Error> {
    Ok(-up(-x)?)
}

// Each axis has an independent nearest and farthest absolute displacement.
// The box formula and the sphere formula both increase monotonically in them.
fn extremes(center: Vec3, b: Aabb) -> Result<(Vec3, Vec3), Error> {
    b.validate()?;
    check(finite(center))?;
    let mut near = [0.; 3];
    let mut far = [0.; 3];
    for (((l, h), a), z) in diff(b.min, center)?
        .into_iter()
        .zip(diff(b.max, center)?)
        .zip(&mut near)
        .zip(&mut far)
    {
        *a = down(l.max(-h))?.max(0.);
        *z = up(h.max(-l))?;
    }
    Ok((near, far))
}
type Round = fn(f64) -> Result<f64, Error>;
fn norm_bound(v: Vec3, upper: bool) -> Result<f64, Error> {
    // Normalize before squaring. Both extremes must remain useful even
    // when a component squared would underflow or overflow binary64.
    use scx_num::interval::Ivl;
    let positive = v.map(|x| x.max(0.));
    let m = largest(positive);
    if m == 0. {
        return Ok(0.);
    }
    let scale = Ivl::from(m);
    let [x, y, z] = positive.map(|a| {
        let t = Ivl::from(a).div_ulp(scale);
        t.mul_ulp(t)
    });
    let norm = x.add_ulp(y).add_ulp(z).sqrt_ulp().mul_ulp(scale);
    if upper {
        scalar(norm.hi)
    } else {
        scalar(norm.lo)
    }
}
impl Sphere {
    fn check_radius(&self) -> Result<(), Error> {
        check(self.radius > 0. && self.radius.is_finite())
    }
}
impl Field for Sphere {
    fn axis_regular_with(
        &self,
        b: Aabb,
        budget: &mut crate::Budget,
        stop: &crate::Stop,
    ) -> Result<bool, Error> {
        crate::charge(budget, stop, 1)?;
        b.validate()?;
        self.check_radius()?;
        check(finite(self.center))?;
        // Squared radius is strictly monotone on either closed half-axis.
        Ok(self
            .center
            .into_iter()
            .zip(b.min)
            .zip(b.max)
            .all(|((c, lo), hi)| c <= lo || c >= hi))
    }
    fn metric(&self) -> Metric {
        Metric::SignedDistance
    }
    fn sample_with(
        &self,
        p: Vec3,
        budget: &mut crate::Budget,
        stop: &crate::Stop,
    ) -> Result<f64, Error> {
        crate::charge(budget, stop, 1)?;
        self.sample(p)
    }
    fn sample(&self, p: Vec3) -> Result<f64, Error> {
        self.check_radius()?;
        scalar(mag(diff(p, self.center)?) - self.radius)
    }
    fn gradient_with(
        &self,
        p: Vec3,
        budget: &mut crate::Budget,
        stop: &crate::Stop,
    ) -> Result<Vec3, Error> {
        crate::charge(budget, stop, 1)?;
        self.gradient(p)
    }
    fn gradient(&self, p: Vec3) -> Result<Vec3, Error> {
        self.check_radius()?;
        unit(diff(p, self.center)?)
    }
    fn bounds_with(
        &self,
        b: Aabb,
        budget: &mut crate::Budget,
        stop: &crate::Stop,
    ) -> Result<Interval, Error> {
        crate::charge(budget, stop, 1)?;
        self.bounds(b)
    }
    fn bounds(&self, b: Aabb) -> Result<Interval, Error> {
        self.check_radius()?;
        let (near, far) = extremes(self.center, b)?;
        Ok(Interval {
            lo: down(norm_bound(near, false)? - self.radius)?,
            hi: up(norm_bound(far, true)? - self.radius)?,
        })
    }
}
fn largest([x, y, z]: Vec3) -> f64 {
    x.max(y).max(z)
}
impl BoxField {
    fn check_half(&self) -> Result<(), Error> {
        check(finite(self.half) && self.half.into_iter().all(|h| h > 0.))
    }
}
impl Field for BoxField {
    fn axis_regular_with(
        &self,
        b: Aabb,
        budget: &mut crate::Budget,
        stop: &crate::Stop,
    ) -> Result<bool, Error> {
        crate::charge(budget, stop, 1)?;
        self.check_half()?;
        let (_, far) = extremes(self.center, b)?;
        // If all other coordinates are strictly interior, the sign is
        // that of a single slab. Stay on one side of its center plane.
        let mut face = false;
        for ((((d, h), c), lo), hi) in far
            .into_iter()
            .zip(self.half)
            .zip(self.center)
            .zip(b.min)
            .zip(b.max)
        {
            if d >= h {
                if face || (lo < c && c < hi) {
                    return Ok(false);
                }
                face = true;
            }
        }
        Ok(true)
    }
    fn metric(&self) -> Metric {
        Metric::SignedDistance
    }
    fn sample_with(
        &self,
        p: Vec3,
        budget: &mut crate::Budget,
        stop: &crate::Stop,
    ) -> Result<f64, Error> {
        crate::charge(budget, stop, 1)?;
        self.sample(p)
    }
    fn sample(&self, p: Vec3) -> Result<f64, Error> {
        self.check_half()?;
        let q = delta(diff(p, self.center)?.map(f64::abs), self.half);
        scalar(mag(q.map(|x| x.max(0.))) + largest(q).min(0.))
    }
    fn gradient_with(
        &self,
        p: Vec3,
        budget: &mut crate::Budget,
        stop: &crate::Stop,
    ) -> Result<Vec3, Error> {
        crate::charge(budget, stop, 1)?;
        self.gradient(p)
    }
    fn gradient(&self, p: Vec3) -> Result<Vec3, Error> {
        self.check_half()?;
        let d = diff(p, self.center)?;
        let q = delta(d.map(f64::abs), self.half);
        let m = largest(q);
        if m > 0. {
            let [x, y, z] = q.map(|a| a.max(0.));
            let [u, v, w] = d;
            return unit([x.copysign(u), y.copysign(v), z.copysign(w)]);
        }
        let mut g = [0.; 3];
        let mut found = false;
        for ((v, t), x) in g.iter_mut().zip(q).zip(d) {
            if t == m {
                if found || x == 0. {
                    return Err(Error::Unknown);
                }
                *v = x.signum();
                found = true;
            }
        }
        Ok(g)
    }
    fn bounds_with(
        &self,
        b: Aabb,
        budget: &mut crate::Budget,
        stop: &crate::Stop,
    ) -> Result<Interval, Error> {
        crate::charge(budget, stop, 1)?;
        self.bounds(b)
    }
    fn bounds(&self, b: Aabb) -> Result<Interval, Error> {
        self.check_half()?;
        let (near, far) = extremes(self.center, b)?;
        let bound = |v, upper: bool| -> Result<f64, Error> {
            let round: Round = if upper { up } else { down };
            let [x, y, z] = delta(v, self.half);
            let q = [round(x)?, round(y)?, round(z)?];
            if largest(q) <= 0. {
                Ok(largest(q))
            } else {
                norm_bound(q, upper)
            }
        };
        Ok(Interval {
            lo: bound(near, false)?,
            hi: bound(far, true)?,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn scaled_bounds_retain_separation() -> Result<(), Error> {
        for r in [1e-250, 1e250] {
            let sphere = Sphere {
                center: [0.; 3],
                radius: r,
            };
            let cuboid = BoxField {
                center: [0.; 3],
                half: [r; 3],
            };
            for shape in [&sphere as &dyn Field, &cuboid] {
                let p = [4. * r, 5. * r, 0.];
                let b = shape.bounds(Aabb { min: p, max: p })?;
                let sample = shape.sample(p)?;
                assert!(b.lo > 0. && b.lo <= sample && sample <= b.hi && b.hi < 7. * r);
            }
        }
        Ok(())
    }
}
