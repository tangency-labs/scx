// Written for solidcorex. Apache-2.0.
//! Vertices merged on an operation's budget.

use scx_brep::{Absent, Draft, VertexId};
use scx_curve::CurveError;
use scx_num::budget::{Budget, Stop};

use crate::{LocalDefect, LocalError};

/// One unit, after a look at the stop.
pub(crate) fn look(budget: &mut Budget, stop: &Stop) -> Result<(), LocalError> {
    pay(budget, stop, 1)
}

/// `units` units, after a look at the stop.
pub(crate) fn pay(budget: &mut Budget, stop: &Stop, units: usize) -> Result<(), LocalError> {
    stop.check().map_err(|_| LocalError::Stopped)?;
    Ok(budget.charge(units as u64).map_err(CurveError::from)?)
}

/// Merges each pair's first vertex into its second ([`Draft::merge_vertex_pairs`]): a unit for each,
/// and for each run of a crossing read there.
///
/// # Errors
///
/// [`LocalError::Stopped`], the budget's exhaustion as the curves', and [`LocalDefect::Absent`]
/// for a pair that is not of two live vertices. Nothing is merged then.
pub(crate) fn pairs(
    draft: &mut Draft,
    pairs: &[(VertexId, VertexId)],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), LocalError> {
    let merged = draft.merge_vertex_pairs(pairs, &mut || look(budget, stop))?;
    if merged.is_none() {
        let named = || pairs.iter().map(|p| p.0);
        let lost = (named().find(|&v| draft.vertex(v).is_none())).or_else(|| named().next());
        if let Some(v) = lost {
            return Err(LocalDefect::Absent(Absent { entity: v.into() }).into());
        }
    }
    Ok(())
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;
    use scx_brep::{CrossingRun, VertexRecord};
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_surface::Cylinder;

    fn run(at: Point3, i: u32) -> CrossingRun {
        let wall = |x: f64, r: f64| {
            let f = Frame::new(Point3::new(x, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
            Cylinder::new(f, Length::from_mm(r), Sense::Forward).unwrap()
        };
        let walls = [wall(0.0, 5.0), wall(f64::from(i), 4.0)];
        CrossingRun::new(at, walls, Length::from_mm(1e-4)).unwrap()
    }

    /// #652: a hundred vertices, a run each, merged into one of a thousand runs, and one of a
    /// thousand runs of another place. A unit less ends it, and so does a stop set within either
    /// list: nothing is merged then, and nothing paid past the stop.
    #[test]
    fn merges_on_a_budget_end_a_unit_short_and_at_a_stop() {
        let (at, aside) = (Point3::new(1.0, 2.0, 3.0), Point3::new(1.0, 2.0, 4.0));
        let hits: Vec<_> = (0..100).map(|i| (at, 1000 + i..1001 + i)).collect();
        let long = vec![(aside, 1000..2000)];
        for (brought, units, left) in [(hits, 100 + 100 + 1000, 1100), (long, 1 + 1000, 1000)] {
            let mut draft = Draft::new();
            let mut vertex = |of: Point3, runs: core::ops::Range<u32>| {
                let mut rec = VertexRecord::new(at);
                rec.set_crossing_runs(runs.map(|i| run(of, i)).collect());
                draft.add_vertex(rec).unwrap()
            };
            let keep = vertex(at, 0..1000);
            let all: Vec<_> = (brought.into_iter())
                .map(|(of, runs)| (vertex(of, runs), keep))
                .collect();
            let count = |d: &Draft| {
                let kept = d.vertex(keep).unwrap().crossing_runs().len();
                (d.vertices().count(), kept)
            };
            let before = count(&draft);

            let mut budget = Budget::new(units - 1);
            let got = pairs(&mut draft, &all, &mut budget, &Stop::new());
            let short = CurveError::from(budget.charge(0).unwrap_err());
            assert_eq!((got, count(&draft)), (Err(short.into()), before));

            for end in [1, 700, units] {
                let (mut budget, stop, mut n) = (Budget::unlimited(), Stop::new(), 0);
                let got = draft.merge_vertex_pairs(&all, &mut || {
                    n += 1;
                    if n == end {
                        stop.set();
                    }
                    look(&mut budget, &stop)
                });
                assert_eq!((got, budget.used()), (Err(LocalError::Stopped), end - 1));
                assert_eq!(count(&draft), before);
            }

            let mut budget = Budget::new(units);
            pairs(&mut draft, &all, &mut budget, &Stop::new()).unwrap();
            assert_eq!((budget.used(), count(&draft)), (units, (1, left)));
        }
    }
}
