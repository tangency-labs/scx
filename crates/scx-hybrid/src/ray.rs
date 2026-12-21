// Written for solidcorex.
//! Mesh-free isolation of field zeros along a finite ray segment.
//! Requires stable conservative field bounds. No Lipschitz constant or
//! signed-distance assumption is used. Opposite signs imply existence of a
//! zero only when the caller knows that the field is continuous.
use scx_field::{Aabb, Error, Field, Interval, Vec3};
use scx_num::budget::{Budget, Stop};
use scx_num::interval::Ivl;

/// Points are origin + t * direction. Direction need not be normalized.
#[derive(Clone, Copy, Debug)]
pub struct Ray {
    /// Start point at t = 0 in mm.
    pub origin: Vec3,
    /// Displacement in mm per parameter unit.
    pub direction: Vec3,
}

/// Evidence from interval queries at each end of a candidate.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Evidence {
    /// Positive to negative. For a continuous field at least one zero exists.
    Entering,
    /// Negative to positive. For a continuous field at least one zero exists.
    Leaving,
    /// Possible tangency, endpoint, multiple roots or insufficient bounds.
    Unresolved,
}

/// A maximal connected run of intervals that could not be excluded.
/// One run can contain many roots and can be wider than the leaf tolerance.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Candidate {
    /// Closed parameter interval.
    pub range: Interval,
    /// Endpoint signs, never a uniqueness claim.
    pub evidence: Evidence,
}

impl Ray {
    fn enclosure(
        self,
        bounds: &mut impl FnMut(Aabb) -> Result<Interval, Error>,
        t: Interval,
    ) -> Result<Interval, Error> {
        let mut b = Aabb {
            min: [0.; 3],
            max: [0.; 3],
        };
        for ((o, d), (lo, hi)) in self
            .origin
            .into_iter()
            .zip(self.direction)
            .zip(b.min.iter_mut().zip(&mut b.max))
        {
            let x = Ivl::from(o).add_ulp(Ivl::new(t.lo, t.hi).mul_ulp(Ivl::from(d)));
            if !x.is_finite() {
                return Err(Error::Unknown);
            }
            *lo = x.lo;
            *hi = x.hi;
        }
        match bounds(b) {
            Ok(v) if v.lo <= v.hi && v.lo < f64::INFINITY && v.hi > f64::NEG_INFINITY => Ok(v),
            Ok(_) => Err(Error::Invalid),
            Err(Error::Unknown) => Ok(Interval {
                lo: f64::NEG_INFINITY,
                hi: f64::INFINITY,
            }),
            Err(e) => Err(e),
        }
    }

    /// Return ordered candidate intervals covering every zero in the closed
    /// nonnegative parameter range. Empty means a conservative miss.
    /// Only intervals whose field range excludes zero are pruned.
    ///
    /// The tolerance controls terminal subdivision width in parameter units,
    /// up to machine resolution. Adjacent candidates merge before testing
    /// endpoint signs to handle roots exactly on subdivision boundaries.
    /// The node budget permits at most three bounds calls per visited node.
    /// Exhaustion returns `Error::Limit` without partial results. Unsupported
    /// providers return `Error::Unsupported`. An unresolved front interval
    /// must never be skipped when deciding visibility or nearest contact.
    pub fn isolate(
        self,
        field: &dyn Field,
        range: Interval,
        tolerance: f64,
        max_nodes: usize,
    ) -> Result<Vec<Candidate>, Error> {
        self.search(range, tolerance, max_nodes, |b| field.bounds(b))
    }

    /// Charge one traversal unit per enclosure, including both endpoints
    /// of each candidate, plus the field's own charges. Any interruption
    /// discards all candidates.
    pub fn isolate_with_budget(
        self,
        field: &dyn Field,
        range: Interval,
        tolerance: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<Candidate>, Error> {
        self.search(range, tolerance, usize::MAX, |b| {
            scx_field::charge(budget, stop, 1)?;
            let result = field.bounds_with(b, budget, stop);
            if matches!(result, Ok(_) | Err(Error::Unknown)) {
                stop.check().map_err(|_| Error::Cancelled)?;
            }
            result
        })
    }

    fn search(
        self,
        range: Interval,
        tolerance: f64,
        mut max_nodes: usize,
        mut bounds: impl FnMut(Aabb) -> Result<Interval, Error>,
    ) -> Result<Vec<Candidate>, Error> {
        if !(self
            .origin
            .into_iter()
            .chain(self.direction)
            .all(f64::is_finite)
            && self.direction != [0.; 3]
            && range.lo >= 0.
            && range.lo <= range.hi
            && range.hi.is_finite()
            && tolerance > 0.
            && tolerance.is_finite())
        {
            return Err(Error::Invalid);
        }
        let mut stack = vec![range];
        let mut out: Vec<Candidate> = Vec::new();
        while let Some(t) = stack.pop() {
            max_nodes = max_nodes.checked_sub(1).ok_or(Error::Limit)?;
            let v = self.enclosure(&mut bounds, t)?;
            if v.lo > 0. || v.hi < 0. {
                continue;
            }
            let mid = t.lo.midpoint(t.hi);
            if t.hi - t.lo > tolerance && mid > t.lo && mid < t.hi {
                stack.push(Interval { lo: mid, hi: t.hi });
                stack.push(Interval { lo: t.lo, hi: mid });
            } else if let Some(prev) = out.last_mut()
                && prev.range.hi == t.lo
            {
                prev.range.hi = t.hi;
            } else {
                out.push(Candidate {
                    range: t,
                    evidence: Evidence::Unresolved,
                });
            }
        }
        let mut endpoint = |x| self.enclosure(&mut bounds, Interval { lo: x, hi: x });
        for c in &mut out {
            let a = endpoint(c.range.lo)?;
            let b = endpoint(c.range.hi)?;
            c.evidence = if a.lo > 0. && b.hi < 0. {
                Evidence::Entering
            } else if a.hi < 0. && b.lo > 0. {
                Evidence::Leaving
            } else {
                Evidence::Unresolved
            };
        }
        Ok(out)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_field::Sphere;

    const RAY: Ray = Ray {
        origin: [-2., 0., 0.],
        direction: [2., 0., 0.],
    };
    const DOMAIN: Interval = Interval { lo: 0., hi: 2. };
    const BALL: Sphere = Sphere {
        center: [0.; 3],
        radius: 1.,
    };

    #[test]
    fn dyadic_crossings_survive_splitting() -> Result<(), Error> {
        let hits = RAY.isolate(&BALL, DOMAIN, 1e-5, 200)?;
        let [a, b] = hits.as_slice() else {
            return Err(Error::Unknown);
        };
        for (c, t, e) in [(a, 0.5, Evidence::Entering), (b, 1.5, Evidence::Leaving)] {
            assert!(c.range.lo < t && t < c.range.hi);
            assert!(c.range.hi - c.range.lo <= 2e-5);
            assert_eq!(c.evidence, e);
        }
        Ok(())
    }

    #[test]
    fn tangent_miss_and_endpoint_are_distinct() -> Result<(), Error> {
        let shifted = |y| Ray {
            origin: [-2., y, 0.],
            ..RAY
        };
        assert!(shifted(1.01).isolate(&BALL, DOMAIN, 1e-5, 1)?.is_empty());
        let hits = shifted(1.).isolate(&BALL, DOMAIN, 1e-5, 200)?;
        let [c] = hits.as_slice() else {
            return Err(Error::Unknown);
        };
        assert!(c.range.lo <= 1. && c.range.hi >= 1.);
        assert_eq!(c.evidence, Evidence::Unresolved);
        let endpoint = RAY.isolate(&BALL, Interval { lo: 0., hi: 0.5 }, 1e-5, 100)?;
        assert!(matches!(
            endpoint.as_slice(),
            [Candidate {
                evidence: Evidence::Unresolved,
                ..
            }]
        ));
        Ok(())
    }

    #[test]
    fn no_false_misses_on_failure() -> Result<(), Error> {
        struct MissingBounds(Error);
        impl Field for MissingBounds {
            fn sample(&self, _: Vec3) -> Result<f64, Error> {
                Ok(1.)
            }
            fn bounds(&self, _: Aabb) -> Result<Interval, Error> {
                Err(self.0)
            }
        }
        let unknown = MissingBounds(Error::Unknown);
        assert_eq!(
            RAY.isolate(&unknown, DOMAIN, 0.5, 7)?,
            [Candidate {
                range: DOMAIN,
                evidence: Evidence::Unresolved
            }]
        );
        assert_eq!(RAY.isolate(&unknown, DOMAIN, 0.5, 6), Err(Error::Limit));
        assert_eq!(
            RAY.isolate(&MissingBounds(Error::Unsupported), DOMAIN, 0.5, 7),
            Err(Error::Unsupported)
        );
        assert_eq!(RAY.isolate(&BALL, DOMAIN, f64::NAN, 7), Err(Error::Invalid));
        Ok(())
    }

    #[test]
    fn oblique_ray_resolves_a_small_off_grid_sphere() -> Result<(), Error> {
        let ray = Ray {
            origin: [1., 2., 3.],
            direction: [-3., 4., 0.],
        };
        let sphere = Sphere {
            center: [0.1, 3.2, 3.],
            radius: 1e-6,
        };
        let hits = ray.isolate(&sphere, DOMAIN, 1e-9, 256)?;
        let [a, b] = hits.as_slice() else {
            return Err(Error::Unknown);
        };
        for (candidate, t) in [(a, 0.3 - 2e-7), (b, 0.3 + 2e-7)] {
            assert!(candidate.range.lo < t && t < candidate.range.hi);
        }
        Ok(())
    }
}
