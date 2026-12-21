// Written for solidcorex.
//! Interference evidence for two closed negative-inside solids in a box.
use super::measure::Traversal;
use scx_field::{Aabb, Error, Field, Interval};
use scx_num::{
    budget::{Budget, Stop},
    units::Length,
};

/// Results assume stable geometry and conservative interval providers.
/// Saving evidence across edits requires tracking both input revisions.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Interference {
    /// Every cell is strictly outside at least one solid.
    Separated {
        /// Number of cells examined.
        cells: usize,
    },
    /// Both fields are strictly negative throughout the witness box.
    Overlap {
        /// Number of cells examined.
        cells: usize,
        /// Region contained in both interiors.
        witness: Aabb,
        /// Enclosures for the two sources in argument order.
        ranges: [Interval; 2],
    },
    /// The budget, provider or requested resolution left possible contact.
    Indeterminate {
        /// Number of cells examined.
        cells: usize,
        /// One unresolved box. Other boxes may also be unresolved.
        witness: Aabb,
    },
}

fn range(
    traversal: &mut Traversal<'_>,
    field: &dyn Field,
    b: Aabb,
) -> Result<Option<Interval>, Error> {
    match traversal.bounds(field, b) {
        Ok(r) => Ok(Some(r)),
        Err(Error::Unknown | Error::Unsupported) => Ok(None),
        Err(e) => Err(e),
    }
}

/// Test for common material in a finite domain. For a global conclusion
/// supply a box covering the entire possible overlap. To test clearance,
/// use an actual distance-based keep-out as one argument. A field level of
/// an arbitrary formula does not measure distance. Contact at exactly zero
/// is indeterminate. No point sampling or display triangulation is used.
pub fn interference(
    a: &dyn Field,
    b: &dyn Field,
    domain: Aabb,
    tolerance: f64,
    budget: usize,
) -> Result<Interference, Error> {
    search(a, b, domain, tolerance, budget, Traversal::Unmetered)
}

/// Version of [`interference`] with shared execution limits. A cell costs one
/// unit plus both providers' enclosure work in argument order. The geometric
/// cap `max_cells` can yield indeterminate evidence. Cancellation and shared
/// budget exhaustion abort the search.
pub fn interference_with_budget(
    a: &dyn Field,
    b: &dyn Field,
    domain: Aabb,
    tolerance: Length,
    max_cells: usize,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Interference, Error> {
    search(
        a,
        b,
        domain,
        tolerance.mm(),
        max_cells,
        Traversal::Metered(budget, stop),
    )
}

fn search(
    a: &dyn Field,
    b: &dyn Field,
    domain: Aabb,
    tolerance: f64,
    budget: usize,
    mut traversal: Traversal<'_>,
) -> Result<Interference, Error> {
    domain.validate()?;
    if !(tolerance > 0. && tolerance.is_finite()) || budget == 0 {
        return Err(Error::Invalid);
    }
    let mut stack = vec![domain];
    let mut uncertain = None;
    let mut cells = 0;
    while let Some(cell) = stack.pop() {
        if cells == budget {
            return Ok(Interference::Indeterminate {
                cells,
                witness: cell,
            });
        }
        traversal.visit()?;
        cells += 1;
        let first = range(&mut traversal, a, cell)?;
        let second = range(&mut traversal, b, cell)?;
        if [first, second].into_iter().flatten().any(|r| r.lo > 0.) {
            continue;
        }
        if let (Some(x), Some(y)) = (first, second)
            && x.hi < 0.
            && y.hi < 0.
        {
            return Ok(Interference::Overlap {
                cells,
                witness: cell,
                ranges: [x, y],
            });
        }
        let mut split = None;
        let mut longest = tolerance;
        for (i, (lo, hi)) in cell.min.into_iter().zip(cell.max).enumerate() {
            let mid = lo.midpoint(hi);
            if hi - lo > longest && lo < mid && mid < hi {
                longest = hi - lo;
                split = Some((i, mid));
            }
        }
        if let Some((axis, mid)) = split {
            let mut left = cell;
            let mut right = cell;
            *left.max.get_mut(axis).ok_or(Error::Invalid)? = mid;
            *right.min.get_mut(axis).ok_or(Error::Invalid)? = mid;
            stack.extend([right, left]);
        } else {
            uncertain.get_or_insert(cell);
        }
    }
    Ok(match uncertain {
        Some(witness) => Interference::Indeterminate { cells, witness },
        None => Interference::Separated { cells },
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_field::{Sphere, Vec3};
    #[test]
    fn both_providers_share_the_cell_budget() -> Result<(), Error> {
        struct Fault(Option<Error>);
        impl Field for Fault {
            fn sample(&self, _: Vec3) -> Result<f64, Error> {
                Err(Error::Unsupported)
            }
            fn bounds_with(&self, _: Aabb, _: &mut Budget, stop: &Stop) -> Result<Interval, Error> {
                if let Some(e) = self.0 {
                    return Err(e);
                }
                stop.set();
                Ok(Interval { lo: 2., hi: 3. })
            }
        }
        let domain = Aabb {
            min: [2.; 3],
            max: [3.; 3],
        };
        let ball = Sphere {
            center: [0.; 3],
            radius: 1.,
        };
        let stop = Stop::new();
        let run = |b: &dyn Field, work: &mut Budget| {
            interference_with_budget(&ball, b, domain, Length::from_mm(0.1), 1, work, &stop)
        };
        let mut work = Budget::new(3);
        assert_eq!(run(&ball, &mut work)?, Interference::Separated { cells: 1 });
        assert_eq!(work.used(), 3);
        let mut short = Budget::new(2);
        assert_eq!(run(&ball, &mut short), Err(Error::Limit));
        assert_eq!(short.used(), 3);

        // Even a positive first range cannot hide hard failures or a stop
        // observed when the second enclosure returns.
        for error in [Error::Defect, Error::Refused, Error::Missing] {
            assert_eq!(
                run(&Fault(Some(error)), &mut Budget::unlimited()),
                Err(error)
            );
        }
        assert_eq!(
            run(&Fault(None), &mut Budget::unlimited()),
            Err(Error::Cancelled)
        );
        Ok(())
    }

    #[test]
    fn gap_tangency_overlap_and_budget() -> Result<(), Error> {
        let domain = Aabb {
            min: [-2.; 3],
            max: [4.; 3],
        };
        let ball = |x| Sphere {
            center: [x, 0., 0.],
            radius: 1.,
        };
        let test = |x, budget| interference(&ball(0.), &ball(x), domain, 0.02, budget);
        assert!(matches!(
            test(2.1, 100_000)?,
            Interference::Separated { .. }
        ));
        assert!(matches!(test(2.1, 1)?, Interference::Indeterminate { .. }));
        assert!(matches!(
            test(2., 100_000)?,
            Interference::Indeterminate { .. }
        ));
        let Interference::Overlap {
            witness, ranges, ..
        } = test(1.8, 100_000)?
        else {
            return Err(Error::Invalid);
        };
        assert!(ranges.iter().all(|r| r.hi < 0.));
        for x in [0., 1.8] {
            assert!(ball(x).sample(witness.min)? < 0.);
        }
        Ok(())
    }
    #[test]
    fn absent_evidence_cannot_clear() -> Result<(), Error> {
        struct Missing(Error);
        impl Field for Missing {
            fn sample(&self, _: Vec3) -> Result<f64, Error> {
                Ok(1.)
            }
            fn bounds(&self, _: Aabb) -> Result<Interval, Error> {
                Err(self.0)
            }
        }
        let b = Aabb {
            min: [-1.; 3],
            max: [1.; 3],
        };
        let test = |err| interference(&Missing(Error::Unsupported), &Missing(err), b, 0.05, 16);
        assert_eq!(test(Error::Missing), Err(Error::Missing));
        assert!(matches!(
            test(Error::Unknown)?,
            Interference::Indeterminate { .. }
        ));
        Ok(())
    }
}
