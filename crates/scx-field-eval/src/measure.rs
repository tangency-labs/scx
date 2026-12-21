// Written for solidcorex.
//! Enclose the volume of negative material in a closed query box.
//! Subdivision planes have zero volume. Sum disjoint interiors with
//! outward rounding. Unclassified cells contribute [0, their full volume].
use super::{Aabb, Error, Field, Interval, Ivl};
use scx_num::{
    budget::{Budget, Stop},
    units::Length,
};
use std::collections::VecDeque;

/// A spatial search charges its traversal and the provider against one total.
/// The compatibility path still works with providers without metered queries.
pub(super) enum Traversal<'a> {
    Unmetered,
    Metered(&'a mut Budget, &'a Stop),
}

impl Traversal<'_> {
    pub(super) fn visit(&mut self) -> Result<(), Error> {
        if let Self::Metered(budget, stop) = self {
            scx_field::charge(budget, stop, 1)?;
        }
        Ok(())
    }

    pub(super) fn bounds(&mut self, field: &dyn Field, cell: Aabb) -> Result<Interval, Error> {
        let result = match self {
            Self::Unmetered => field.bounds(cell),
            Self::Metered(budget, stop) => {
                let r = field.bounds_with(cell, budget, stop);
                if matches!(r, Ok(_) | Err(Error::Unknown | Error::Unsupported)) {
                    stop.check().map_err(|_| Error::Cancelled)?;
                }
                r
            }
        }?;
        if result.lo <= result.hi && result.lo != f64::INFINITY && result.hi != f64::NEG_INFINITY {
            Ok(result)
        } else {
            Err(Error::Invalid)
        }
    }
}

/// Conditional on the provider enclosing the whole real field in each cell.
#[derive(Clone, Copy, Debug)]
pub struct VolumeReport {
    /// Lower and upper volume bounds within the supplied box, in cubic mm.
    pub volume: Interval,
    /// Number of provider enclosure queries.
    pub queries: usize,
    /// Remaining boxes including possible boundary, undefined and budget cases.
    pub unresolved: usize,
}

fn size(cell: Aabb) -> Result<Ivl, Error> {
    let mut volume = Ivl::from(1.);
    for (lo, hi) in cell.min.into_iter().zip(cell.max) {
        let width = Ivl::from(hi).sub_ulp(Ivl::from(lo));
        volume = volume.mul_ulp(width);
    }
    if !volume.is_finite() {
        return Err(Error::Unknown);
    }
    Ok(Ivl::new(volume.lo.max(0.), volume.hi))
}

/// Measure a stable field without a mesh. Never interpret a sampled sign as
/// coverage. The box need not contain the entire shape. Tolerance is the
/// requested maximum coordinate width for boundary cells in millimetres.
/// The hard query limit bounds memory and work. At exhaustion, count every
/// pending box against the upper bound. Unsupported or unknown ranges remain
/// unresolved. Other provider errors, including stale references, abort.
pub fn volume_enclosure(
    field: &dyn Field,
    domain: Aabb,
    tolerance: f64,
    budget: usize,
) -> Result<VolumeReport, Error> {
    enclose(field, domain, tolerance, budget, Traversal::Unmetered)
}

/// Version of [`volume_enclosure`] with shared execution limits. Reaching
/// `max_queries` leaves unqueried cells unresolved. Each cell, including one
/// counted only toward the upper bound, costs one unit plus any provider work.
/// Cancellation or exhaustion of the shared budget aborts the entire report.
pub fn volume_enclosure_with_budget(
    field: &dyn Field,
    domain: Aabb,
    tolerance: Length,
    max_queries: usize,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<VolumeReport, Error> {
    enclose(
        field,
        domain,
        tolerance.mm(),
        max_queries,
        Traversal::Metered(budget, stop),
    )
}

fn enclose(
    field: &dyn Field,
    domain: Aabb,
    tolerance: f64,
    budget: usize,
    mut traversal: Traversal<'_>,
) -> Result<VolumeReport, Error> {
    domain.validate()?;
    if !tolerance.is_finite() || tolerance <= 0. || budget == 0 {
        return Err(Error::Invalid);
    }
    let mut cells = VecDeque::from([domain]);
    let mut sum = Ivl::from(0.);
    let mut queries = 0;
    let mut unresolved = 0;
    while let Some(cell) = cells.pop_front() {
        traversal.visit()?;
        if queries < budget {
            queries += 1;
            match traversal.bounds(field, cell) {
                Ok(r) if r.lo >= 0. => continue,
                Ok(r) if r.hi < 0. => {
                    sum = sum.add_ulp(size(cell)?);
                    continue;
                }
                Err(Error::Unsupported) => (),
                Ok(_) | Err(Error::Unknown) => {
                    let mut longest = tolerance;
                    let mut split = None;
                    for (axis, (lo, hi)) in cell.min.into_iter().zip(cell.max).enumerate() {
                        let mid = lo.midpoint(hi);
                        if hi - lo > longest && lo < mid && mid < hi {
                            longest = hi - lo;
                            split = Some((axis, mid));
                        }
                    }
                    if let Some((axis, mid)) = split {
                        let mut left = cell;
                        let mut right = cell;
                        *left.max.get_mut(axis).ok_or(Error::Invalid)? = mid;
                        *right.min.get_mut(axis).ok_or(Error::Invalid)? = mid;
                        cells.push_back(left);
                        cells.push_back(right);
                        continue;
                    }
                }
                Err(e) => return Err(e),
            }
        }
        unresolved += 1;
        sum = sum.add_ulp(Ivl::new(0., size(cell)?.hi));
    }
    if !sum.is_finite() {
        return Err(Error::Unknown);
    }
    Ok(VolumeReport {
        volume: Interval {
            lo: sum.lo.max(0.),
            hi: sum.hi,
        },
        queries,
        unresolved,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_field::{BoxField, Sphere, Vec3};
    #[test]
    fn query_cap_retains_tail_but_shared_limit_aborts() -> Result<(), Error> {
        let cube = Aabb {
            min: [-2.; 3],
            max: [2.; 3],
        };
        let ball = Sphere {
            center: [0.; 3],
            radius: 1.,
        };
        let stop = Stop::new();
        let run = |work: &mut Budget| {
            volume_enclosure_with_budget(&ball, cube, Length::from_mm(0.1), 1, work, &stop)
        };
        // Root traversal, one sphere query and two children counted in full.
        let mut work = Budget::new(4);
        let report = run(&mut work)?;
        assert_eq!(work.used(), 4);
        assert_eq!(report.queries, 1);
        assert_eq!(report.unresolved, 2);
        assert_eq!(report.volume, volume_enclosure(&ball, cube, 0.1, 1)?.volume);
        let mut short = Budget::new(3);
        assert!(matches!(run(&mut short), Err(Error::Limit)));
        assert_eq!(short.used(), 4);
        stop.set();
        assert!(matches!(run(&mut work), Err(Error::Cancelled)));
        assert_eq!(work.used(), 4);
        Ok(())
    }

    #[test]
    fn enclose_and_refine() -> Result<(), Error> {
        let cube = Aabb {
            min: [-1.5; 3],
            max: [1.5; 3],
        };
        let ball = Sphere {
            center: [0.; 3],
            radius: 1.,
        };
        let exact = 4. * std::f64::consts::PI / 3.;
        let mut width = f64::INFINITY;
        for budget in [1, 1000, 100_000] {
            let report = volume_enclosure(&ball, cube, 0.05, budget)?;
            assert!(report.queries <= budget);
            let r = report.volume;
            assert!(r.lo <= exact && r.hi >= exact && r.hi - r.lo < width);
            width = r.hi - r.lo;
        }
        let block = BoxField {
            center: [0.; 3],
            half: [2.; 3],
        };
        let r = volume_enclosure(&block, cube, 0.1, 10)?;
        assert_eq!(r.unresolved, 0);
        assert!(r.volume.lo <= 27. && r.volume.hi >= 27. && r.volume.hi - r.volume.lo < 1e-12);
        Ok(())
    }
    #[test]
    fn unavailable_bounds_are_not_empty() -> Result<(), Error> {
        struct NoBounds;
        impl Field for NoBounds {
            fn sample(&self, _: Vec3) -> Result<f64, Error> {
                Ok(1.)
            }
        }
        let r = volume_enclosure(
            &NoBounds,
            Aabb {
                min: [0.; 3],
                max: [2.; 3],
            },
            0.1,
            10,
        )?;
        assert_eq!(r.unresolved, 1);
        assert!(r.volume.lo == 0. && r.volume.hi >= 8.);
        Ok(())
    }
}
