// Written for solidcorex. Apache-2.0.
//! Isolate zeros on an axis-aligned segment using conservative enclosures.
use super::{Aabb, Budget, Error, Field, Stop, Vec3};

/// No partial list is returned on an inconclusive segment.
#[derive(Debug, PartialEq)]
pub enum EdgeRoots {
    /// All zeros, one per bracket, sorted along the increasing coordinate.
    /// Interiors are disjoint. Shared endpoints are proved nonzero.
    Isolated(Vec<Aabb>),
    /// Bounds, monotonicity, splitting resolution or node count were insufficient.
    Unresolved,
}

fn sign(
    field: &dyn Field,
    b: Aabb,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<bool>, Error> {
    let r = match field.bounds_with(b, budget, stop) {
        Ok(r) => r,
        Err(Error::Unknown | Error::Unsupported) => return Ok(None),
        Err(e) => return Err(e),
    };
    if r.lo.is_nan()
        || r.hi.is_nan()
        || r.lo > r.hi
        || r.lo == f64::INFINITY
        || r.hi == f64::NEG_INFINITY
    {
        return Err(Error::Invalid);
    }
    Ok(if r.lo > 0. {
        Some(true)
    } else if r.hi < 0. {
        Some(false)
    } else {
        None
    })
}

/// Isolate all zeros on a closed, nondegenerate axis-aligned edge.
/// Assumes a fixed field with sound bounds and axis regularity evidence.
/// Each visited segment costs one unit in addition to the provider calls.
/// At most 4096 segments are visited. Tangencies and endpoint zeros may
/// remain unresolved. Bracket width alone is never an existence test.
pub fn isolate_axis_edge(
    field: &dyn Field,
    edge: Aabb,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<EdgeRoots, Error> {
    super::completed(isolate(field, edge, budget, stop), stop)
}

fn isolate(
    field: &dyn Field,
    edge: Aabb,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<EdgeRoots, Error> {
    edge.validate()?;
    let mut axes = edge
        .min
        .into_iter()
        .zip(edge.max)
        .enumerate()
        .filter_map(|(i, (a, b))| (a < b).then_some(i));
    let axis = axes.next().ok_or(Error::Invalid)?;
    if axes.next().is_some() {
        return Err(Error::Invalid);
    }
    let point = |p: Vec3| Aabb { min: p, max: p };
    let mut pending = vec![edge];
    let mut roots = Vec::new();
    for _ in 0..4096 {
        let Some(b) = pending.pop() else { break };
        scx_field::charge(budget, stop, 1)?;
        if sign(field, b, budget, stop)?.is_some() {
            continue;
        }
        let Some(left) = sign(field, point(b.min), budget, stop)? else {
            return Ok(EdgeRoots::Unresolved);
        };
        let Some(right) = sign(field, point(b.max), budget, stop)? else {
            return Ok(EdgeRoots::Unresolved);
        };
        match field.axis_regular_with(b, budget, stop) {
            Ok(true) => {
                if left != right {
                    roots.push(b);
                }
                continue;
            }
            Ok(false) | Err(Error::Unknown | Error::Unsupported) => (),
            Err(e) => return Err(e),
        }
        // A dyadic root may coincide with the midpoint. Split only at a
        // point with proved sign so a shared endpoint is never counted twice.
        let lo = *b.min.get(axis).ok_or(Error::Defect)?;
        let hi = *b.max.get(axis).ok_or(Error::Defect)?;
        let mid = lo.midpoint(hi);
        let mut split = None;
        for x in [
            mid,
            lo.midpoint(mid),
            hi.midpoint(mid),
            lo.midpoint(lo.midpoint(mid)),
        ] {
            if x <= lo || x >= hi {
                continue;
            }
            let mut p = b.min;
            *p.get_mut(axis).ok_or(Error::Defect)? = x;
            if sign(field, point(p), budget, stop)?.is_some() {
                split = Some(p);
                break;
            }
        }
        let Some(p) = split else {
            return Ok(EdgeRoots::Unresolved);
        };
        pending.push(Aabb { min: p, max: b.max });
        pending.push(Aabb { min: b.min, max: p });
    }
    Ok(if pending.is_empty() {
        EdgeRoots::Isolated(roots)
    } else {
        EdgeRoots::Unresolved
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Evaluator, Graph, Node::*};
    const EDGE: Aabb = Aabb {
        min: [-1., 0., 0.],
        max: [1., 0., 0.],
    };
    #[test]
    fn cancellation_wins_over_an_uncertain_endpoint_only() {
        struct Last(Error);
        impl Field for Last {
            fn sample(&self, _: Vec3) -> Result<f64, Error> {
                Err(Error::Unsupported)
            }
            fn bounds_with(
                &self,
                b: Aabb,
                _: &mut Budget,
                stop: &Stop,
            ) -> Result<scx_field::Interval, Error> {
                if b.min == b.max {
                    stop.set();
                    return Err(self.0);
                }
                Ok(scx_field::Interval { lo: -1., hi: 1. })
            }
        }
        for (error, expected) in [
            (Error::Unknown, Error::Cancelled),
            (Error::Defect, Error::Defect),
        ] {
            assert_eq!(
                isolate_axis_edge(&Last(error), EDGE, &mut Budget::unlimited(), &Stop::new()),
                Err(expected)
            );
        }
    }
    fn run(nodes: Vec<crate::Node>) -> Result<EdgeRoots, Error> {
        let root = nodes.len() as u32 - 1;
        let e = Evaluator::new(&Graph { nodes, root }, None)?;
        isolate_axis_edge(&e, EDGE, &mut Budget::unlimited(), &Stop::new())
    }
    #[test]
    fn equal_signs_can_hide_two_roots_and_opposite_signs_three() -> Result<(), Error> {
        for triple in [false, true] {
            let mut nodes = vec![X, Mul(0, 0), Constant(0.25), Sub(1, 2)];
            if triple {
                nodes.push(Mul(3, 0));
            }
            let EdgeRoots::Isolated(roots) = run(nodes)? else {
                return Err(Error::Unknown);
            };
            let expected = if triple {
                vec![-0.5, 0., 0.5]
            } else {
                vec![-0.5, 0.5]
            };
            assert_eq!(roots.len(), expected.len());
            for (r, x) in roots.iter().zip(expected) {
                assert!(r.min[0] < x && x < r.max[0]);
            }
        }
        Ok(())
    }
    #[test]
    fn uncertainty_is_not_an_empty_result_or_a_crossing() -> Result<(), Error> {
        assert_eq!(run(vec![X, Mul(0, 0)])?, EdgeRoots::Unresolved);
        assert_eq!(
            run(vec![X, Constant(1.), Div(1, 0)])?,
            EdgeRoots::Unresolved
        );
        assert_eq!(
            run(vec![X, Constant(1.), Sub(0, 1)])?,
            EdgeRoots::Unresolved
        );
        assert_eq!(
            run(vec![X, Constant(2.), Add(0, 1)])?,
            EdgeRoots::Isolated(vec![])
        );
        Ok(())
    }
    #[test]
    fn primitives_and_smooth_operations() -> Result<(), Error> {
        for nodes in [
            vec![Sphere {
                center: [0.; 3],
                radius: 0.25,
            }],
            vec![Box {
                center: [0.; 3],
                half: [0.25; 3],
            }],
            vec![X, Cos(0), Constant(0.8), Sub(1, 2)],
        ] {
            let EdgeRoots::Isolated(roots) = run(nodes)? else {
                return Err(Error::Unknown);
            };
            assert_eq!(roots.len(), 2);
        }
        for nodes in [
            vec![X, Sin(0)],
            vec![
                X,
                Constant(2.),
                Add(0, 1),
                Sqrt(2),
                Constant(1.5),
                Sub(3, 4),
            ],
            vec![X, Constant(2.), Add(0, 1), Div(0, 2)],
        ] {
            let EdgeRoots::Isolated(roots) = run(nodes)? else {
                return Err(Error::Unknown);
            };
            assert_eq!(roots.len(), 1);
        }
        Ok(())
    }
    #[test]
    fn stop_limits_and_non_edges() -> Result<(), Error> {
        let field = Evaluator::new(
            &Graph {
                nodes: vec![X],
                root: 0,
            },
            None,
        )?;
        let mut b = Budget::new(0);
        let stop = Stop::new();
        assert_eq!(
            isolate_axis_edge(
                &field,
                Aabb {
                    min: [0.; 3],
                    max: [1.; 3]
                },
                &mut b,
                &stop
            ),
            Err(Error::Invalid)
        );
        assert_eq!(
            isolate_axis_edge(&field, EDGE, &mut b, &stop),
            Err(Error::Limit)
        );
        stop.set();
        assert_eq!(
            isolate_axis_edge(&field, EDGE, &mut b, &stop),
            Err(Error::Cancelled)
        );
        Ok(())
    }
}
