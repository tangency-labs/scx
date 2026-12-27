// Written for solidcorex.
use super::*;
use scx_field::{Graph, Node, Provider};
use std::sync::atomic::{AtomicUsize, Ordering::Relaxed};

fn plan(nodes: Vec<Node>) -> Result<Evaluator<'static>, Error> {
    Evaluator::new(
        &Graph {
            root: nodes.len() as u32 - 1,
            nodes,
        },
        None,
    )
}

fn cube(r: f64) -> Aabb {
    Aabb {
        min: [-r; 3],
        max: [r; 3],
    }
}

fn cross() -> Result<Evaluator<'static>, Error> {
    plan(vec![
        Node::Box {
            center: [0.; 3],
            half: [1., 6., 6.],
        },
        Node::Box {
            center: [0.; 3],
            half: [6., 2., 6.],
        },
        Node::Union(0, 1),
    ])
}

fn search(
    eval: &Evaluator<'_>,
    point: Vec3,
    cell: Aabb,
    tol: f64,
    cap: usize,
) -> Result<ZeroDistance, Error> {
    eval.distance_to_zero(
        point.into(),
        cell,
        Length::from_mm(tol),
        cap,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
}

fn check(
    report: ZeroDistance,
    truth: f64,
    tol: f64,
) -> Result<(Interval, DistanceWitness, usize), Error> {
    let ZeroDistance::Within {
        distance: d,
        witness,
        cells,
    } = report
    else {
        return Err(Error::Defect);
    };
    assert!(d.lo <= truth && truth <= d.hi);
    assert!(d.hi - d.lo <= tol);
    Ok((d, witness, cells))
}

fn unresolved(report: ZeroDistance) -> Result<(Interval, Option<DistanceWitness>, usize), Error> {
    let ZeroDistance::Unresolved {
        distance,
        witness,
        cells,
    } = report
    else {
        return Err(Error::Defect);
    };
    assert_eq!(distance.hi.is_finite(), witness.is_some());
    Ok((distance, witness, cells))
}

#[test]
fn crossing_bars() -> Result<(), Error> {
    let e = cross()?;
    let p = [0.; 3];
    assert_eq!(e.sample(p)?, -2.);
    // The nearest way out of both bars moves at least 1 in X and 2
    // in Y. The alternative, a single move of 6, is longer.
    let truth = 5_f64.sqrt();
    let mut prior = Interval {
        lo: 0.,
        hi: f64::INFINITY,
    };
    for cap in [1, 64, 512, 4096] {
        let report = search(&e, p, cube(8.), 0.01, cap)?;
        let (d, _, cells) = unresolved(report)?;
        assert_eq!(cells, cap);
        assert!(prior.lo <= d.lo && d.lo <= truth && truth <= d.hi && d.hi <= prior.hi);
        prior = d;
    }
    let mut work = Budget::unlimited();
    let report = e.distance_to_zero(
        p.into(),
        cube(8.),
        Length::from_mm(0.01),
        10_000,
        &mut work,
        &Stop::new(),
    )?;
    let (distance, witness, cells) = check(report, truth, 0.01)?;
    assert_eq!((cells, work.used()), (5111, 20495));
    assert_eq!(report, search(&e, p, cube(8.), 0.01, 10_000)?);
    let DistanceWitness::Between(a, b) = witness else {
        return Err(Error::Defect);
    };
    assert_eq!(a, Point3::from(p));
    assert!(b.x.abs() > 1. && b.y.abs() > 2.);
    assert!(a.distance(b) <= distance.hi);
    Ok(())
}

#[test]
fn sphere_centre_keeps_bounds_at_the_cap() -> Result<(), Error> {
    // Every point on the surface is equally near.
    let e = plan(vec![Node::Sphere {
        center: [0.; 3],
        radius: 2.,
    }])?;
    let mut work = Budget::unlimited();
    let report = e.distance_to_zero(
        [0.; 3].into(),
        cube(8.),
        Length::from_mm(0.01),
        10_000,
        &mut work,
        &Stop::new(),
    )?;
    let (d, witness, cells) = unresolved(report)?;
    assert_eq!((cells, work.used()), (10_000, 20_020));
    assert!(1.856155 <= d.lo && d.lo <= 2. && 2. <= d.hi && d.hi <= 2.001416);
    assert!(d.hi - d.lo > 0.01);
    assert!(matches!(witness, Some(DistanceWitness::Between(..))));
    Ok(())
}

#[test]
fn closed_forms_inside_outside_on_surface_and_at_boolean_edges() -> Result<(), Error> {
    let sphere = Node::Sphere {
        center: [0.; 3],
        radius: 2.,
    };
    for (e, p, d) in [
        (
            plan(vec![Node::X, Node::Y, Node::Intersection(0, 1)])?,
            [3., 4., 0.],
            5.,
        ),
        (
            plan(vec![Node::X, Node::Y, Node::Difference(0, 1)])?,
            [3., -4., 0.],
            5.,
        ),
        (
            plan(vec![Node::X, Node::Constant(123.), Node::Mul(0, 1)])?,
            [1., 0., 0.],
            1.,
        ),
        (plan(vec![sphere])?, [3., 4., 0.], 3.),
        (plan(vec![sphere])?, [0.5, 0., 0.], 1.5),
        (plan(vec![sphere])?, [2., 0., 0.], 0.),
    ] {
        check(search(&e, p, cube(8.), 0.025, 100_000)?, d, 0.025)?;
    }
    Ok(())
}

fn line(lo: f64, hi: f64) -> Aabb {
    Aabb {
        min: [lo, 0., 0.],
        max: [hi, 0., 0.],
    }
}

#[test]
fn rescaling_a_thin_shell_preserves_both_crossings_and_the_clearance() -> Result<(), Error> {
    use crate::{EdgeRoots, isolate_axis_edge};
    use scx_field::{Field, Node::*};

    let edge = line(9.9, 10.1);
    let mid = [10., 0., 0.];
    let stop = Stop::new();
    for scale in [1., 2.] {
        let scaled = |mut nodes: Vec<Node>| {
            if scale == 2. {
                let i = nodes.len() as u32;
                nodes.extend([Constant(2.), Mul(i - 1, i)]);
            }
            plan(nodes)
        };
        let sphere = Sphere {
            center: [0.; 3],
            radius: 10.,
        };
        let shell = scaled(vec![sphere, Abs(0), Constant(0.05), Sub(1, 2)])?;
        // On this positive X edge the norm equals x. This restriction
        // supplies interval slopes even when the sphere supplies only signs.
        let axial = scaled(vec![
            X,
            Constant(10.),
            Sub(0, 1),
            Abs(2),
            Constant(0.05),
            Sub(3, 4),
        ])?;
        for p in [edge.min, mid, edge.max] {
            let v = shell.sample(p)?;
            assert_eq!(v, axial.sample(p)?);
            assert_eq!(v, scale * ((p[0] - 10.).abs() - 0.05));
        }
        // The complete graph may lack slope evidence. Neither query
        // may return an empty or partial list, even with equal end signs.
        for (field, required) in [(&shell, false), (&axial, true)] {
            let mut work = Budget::unlimited();
            let EdgeRoots::Isolated(roots) = isolate_axis_edge(field, edge, &mut work, &stop)?
            else {
                assert!(!required, "the restricted shell has enough evidence");
                continue;
            };
            let [inner, outer] = roots.as_slice() else {
                return Err(Error::Defect);
            };
            assert!(inner.max[0] <= outer.min[0]);
            for (b, offset, slope) in [(inner, -0.05, -scale), (outer, 0.05, scale)] {
                assert!(edge.min[0] <= b.min[0] && b.max[0] <= edge.max[0]);
                assert_eq!((b.min[1], b.min[2], b.max[1], b.max[2]), (0., 0., 0., 0.));
                // Subtraction is exact here. The rounded literals 9.95 or
                // 10.05 can themselves be endpoints with strict signs.
                assert!(b.min[0] - 10. < offset && offset < b.max[0] - 10.);
                assert!(shell.sample(b.min)? * slope < 0.);
                assert!(shell.sample(b.max)? * slope > 0.);
                assert_eq!(shell.gradient([10. + offset, 0., 0.])?, [slope, 0., 0.]);
            }
            // Exhaustion while finding the second root cannot publish the first.
            let mut short = Budget::new(work.used() - 1);
            assert_eq!(
                isolate_axis_edge(field, edge, &mut short, &stop),
                Err(Error::Limit)
            );
        }

        // The slope bound doubles with the sample. The physical step stays 0.05 mm.
        let step = shell.sample(mid)?.abs() / scale;
        assert_eq!(step, 0.05);
        let (d, _, _) = unresolved(search(&shell, mid, edge, 1e-6, 1)?)?;
        assert!(d.lo <= step && step <= d.hi);
        check(search(&shell, mid, edge, 1e-6, 256)?, step, 1e-6)?;
    }
    Ok(())
}

#[test]
fn clipped_empty_exact_and_extreme_distances() -> Result<(), Error> {
    let e = plan(vec![Node::X])?;
    let clear = search(&e, [0.; 3], line(1., 2.), 0.01, 1)?;
    assert_eq!(clear, ZeroDistance::Empty { cells: 1 });
    for s in [1e-250, 1., 1e250] {
        let d = search(&e, [3. * s, 4. * s, 0.], line(0., 0.), 1e-10 * s, 1)?;
        let (_, witness, _) = check(d, 5. * s, 1e-10 * s)?;
        assert_eq!(witness, DistanceWitness::At(Point3::new(0., 0., 0.)));
    }
    let zero = plan(vec![Node::Constant(0.)])?;
    let far = search(&zero, [f64::MAX, 0., 0.], line(-f64::MAX, -f64::MAX), 1., 1)?;
    let (d, witness, _) = unresolved(far)?;
    assert!(witness.is_none());
    assert!(d.lo.is_finite());
    Ok(())
}

#[test]
fn clipping_can_change_the_nearest_zero_and_replay_preserves_it() -> Result<(), Error> {
    // x * (x - 3) vanishes at 0 and 3. Clip away the nearer zero.
    let graph = Graph {
        nodes: vec![
            Node::X,
            Node::Constant(3.),
            Node::Sub(0, 1),
            Node::Mul(0, 2),
        ],
        root: 3,
    };
    let original = Evaluator::new(&graph, None)?;
    let replay = Evaluator::new(&Graph::from_bytes(&graph.to_bytes()?)?, None)?;
    let p = [0.25, 0., 0.];
    for (domain, truth) in [(line(-1., 5.), 0.25), (line(1., 5.), 2.75)] {
        let result = search(&original, p, domain, 1e-6, 256)?;
        let (_, witness, _) = check(result, truth, 1e-6)?;
        assert_eq!(result, search(&replay, p, domain, 1e-6, 256)?);
        let inside = |p: Point3| domain.min[0] <= p.x && p.x <= domain.max[0];
        match witness {
            DistanceWitness::At(p) => assert!(inside(p)),
            DistanceWitness::Between(a, b) => assert!(inside(a) && inside(b)),
        }
    }

    // Subtracting a half-space from itself leaves no negative region,
    // but the scalar |x| still has a zero at 0.
    let cancelled = plan(vec![Node::X, Node::Difference(0, 0)])?;
    check(search(&cancelled, p, line(-1., 1.), 1e-6, 256)?, 0.25, 1e-6)?;
    Ok(())
}

#[test]
fn poles_block_crossings_but_local_continuity_suffices() -> Result<(), Error> {
    let e = plan(vec![Node::Constant(1.), Node::X, Node::Div(0, 1)])?;
    let pole = search(&e, [0.; 3], line(-2., 2.), 0.01, 256)?;
    let (d, witness, _) = unresolved(pole)?;
    assert_eq!(witness, None);
    assert_eq!(
        d,
        Interval {
            lo: 0.,
            hi: f64::INFINITY
        }
    );

    // (x - 1.2) / x has the same pole and a nearer real zero.
    let e = plan(vec![
        Node::X,
        Node::Constant(1.2),
        Node::Sub(0, 1),
        Node::Div(2, 0),
    ])?;
    let local = search(&e, [1.75, 0., 0.], line(-2., 2.), 0.01, 256)?;
    let (_, witness, _) = check(local, 1.75 - 1.2, 0.01)?;
    let DistanceWitness::Between(a, b) = witness else {
        return Err(Error::Defect);
    };
    assert!(0. < a.x && a.x <= 1.2 && b.x >= 1.2);
    Ok(())
}

#[test]
fn rounded_zero_and_unproved_tangency_do_not_certify_existence() -> Result<(), Error> {
    let tiny = plan(vec![
        Node::Constant(1.),
        Node::Constant(f64::EPSILON / 4.),
        Node::Add(0, 1),
        Node::Sub(2, 0),
    ])?;
    assert_eq!(tiny.sample([0.; 3])?, 0.);
    let touch = plan(vec![
        Node::X,
        Node::Mul(0, 0),
        Node::Constant(2.),
        Node::Sub(1, 2),
        Node::Abs(3),
    ])?;
    for e in [tiny, touch] {
        let report = search(&e, [1., 0., 0.], line(1., 2.), 0.01, 256)?;
        let (d, witness, _) = unresolved(report)?;
        assert_eq!(witness, None);
        assert!(d.lo <= 2_f64.sqrt() - 1.);
    }
    Ok(())
}

struct Step(Option<Error>);
impl Provider for Step {
    fn resolve(&self, _: u64, _: u64) -> Result<&dyn Field, Error> {
        Ok(self)
    }
}

impl Field for Step {
    fn sample(&self, _: Vec3) -> Result<f64, Error> {
        Err(Error::Defect)
    }
    fn bounds_with(&self, b: Aabb, budget: &mut Budget, stop: &Stop) -> Result<Interval, Error> {
        scx_field::charge(budget, stop, 1)?;
        if let Some(e) = self.0 {
            if e == Error::Cancelled {
                stop.set();
                return Err(Error::Unknown);
            }
            return Err(e);
        }
        let sign = |[x, _, _]: Vec3| if x < 0. { -1. } else { 1. };
        Ok(Interval {
            lo: sign(b.min),
            hi: sign(b.max),
        })
    }
}

#[test]
fn provider_jumps_and_unknowns_cannot_invent_roots() -> Result<(), Error> {
    let graph = Graph {
        nodes: vec![Node::External { id: 1, revision: 3 }],
        root: 0,
    };
    let run = |step: &Step| {
        search(
            &Evaluator::new(&graph, Some(step))?,
            [0.; 3],
            line(-1., 1.),
            0.01,
            64,
        )
    };
    for failure in [None, Some(Error::Unknown), Some(Error::Unsupported)] {
        let report = run(&Step(failure))?;
        let (d, witness, _) = unresolved(report)?;
        assert_eq!(
            d,
            Interval {
                lo: 0.,
                hi: f64::INFINITY
            }
        );
        assert_eq!(witness, None);
    }
    for error in [Error::Missing, Error::Defect, Error::Cancelled] {
        assert_eq!(run(&Step(Some(error))), Err(error));
    }
    Ok(())
}

#[test]
fn packing_is_independent_of_continuity() -> Result<(), Error> {
    let graph = Graph {
        nodes: vec![Node::External { id: 1, revision: 3 }],
        root: 0,
    };
    // Even if packed evaluation gains support for external leaves, a jump
    // from -1 to +1 cannot supply a witness.
    let mut jump = Evaluator::new(&graph, Some(&Step(None)))?;
    jump.packed = true;
    let (_, witness, _) = unresolved(search(&jump, [0.; 3], line(-1., 1.), 0.01, 64)?)?;
    assert_eq!(witness, None);

    let mut bars = cross()?;
    bars.packed = false;
    let (_, witness, _) = unresolved(search(&bars, [0.; 3], cube(8.), 0.01, 1)?)?;
    assert!(matches!(witness, Some(DistanceWitness::Between(..))));
    Ok(())
}

#[test]
fn cell_cap_returns_bounds_shared_limit_and_stop_abort() -> Result<(), Error> {
    let e = cross()?;
    let stop = Stop::new();
    let run = |work: &mut Budget| {
        e.distance_to_zero(
            [0.; 3].into(),
            cube(8.),
            Length::from_mm(0.01),
            1,
            work,
            &stop,
        )
    };
    // One visit plus the three instructions for each of the domain,
    // center and corner enclosures.
    let mut exact = Budget::new(10);
    unresolved(run(&mut exact)?)?;
    assert_eq!(exact.used(), 10);
    let mut short = Budget::new(9);
    assert_eq!(run(&mut short), Err(Error::Limit));
    assert_eq!(short.used(), 10);
    stop.set();
    assert_eq!(run(&mut exact), Err(Error::Cancelled));
    assert_eq!(exact.used(), 10);
    Ok(())
}

#[test]
fn invalid_inputs() -> Result<(), Error> {
    let e = cross()?;
    for (p, cell, tol, cap) in [
        ([f64::NAN; 3], cube(1.), 1., 1),
        ([0.; 3], cube(-1.), 1., 1),
        ([0.; 3], cube(1.), 0., 1),
        ([0.; 3], cube(1.), f64::INFINITY, 1),
        ([0.; 3], cube(1.), 1., 0),
    ] {
        assert_eq!(search(&e, p, cell, tol, cap), Err(Error::Invalid));
    }
    Ok(())
}

#[test]
fn a_union_hides_neither_a_pole_nor_a_sheet_of_ties() -> Result<(), Error> {
    // Where y > 1/4 the union of 1/x and y - 1/4 is negative left of the pole and positive
    // right of it, with no zero between: the union's own value is finite right up to the pole.
    let e = plan(vec![
        Node::Constant(1.),
        Node::X,
        Node::Div(0, 1),
        Node::Y,
        Node::Constant(0.25),
        Node::Sub(3, 4),
        Node::Union(2, 5),
    ])?;
    let above = Aabb {
        min: [-1., 0.5, 0.],
        max: [1., 1., 0.],
    };
    let (d, witness, _) = unresolved(search(&e, [0., 0.75, 0.], above, 0.01, 512)?)?;
    assert_eq!((d.lo, d.hi, witness), (0., f64::INFINITY, None));

    // Two boxes sharing the face x = 0: both fields are zero there, a sheet of zeros with the
    // union negative on both sides of it.
    let half = [1.; 3];
    for s in [1e-6, 1., 1e6] {
        let block = |x: f64| Node::Box {
            center: [x * s, 0., 0.],
            half: half.map(|h| h * s),
        };
        let e = plan(vec![block(-1.), block(1.), Node::Union(0, 1)])?;
        let report = search(&e, [0.3 * s, 0., 0.], cube(3. * s), 0.05 * s, 20_000)?;
        let (ZeroDistance::Within { distance: d, .. }
        | ZeroDistance::Unresolved { distance: d, .. }) = report
        else {
            return Err(Error::Defect);
        };
        assert!(d.lo <= 0.3 * s && 0.3 * s <= d.hi, "{s}: {d:?}");
    }
    Ok(())
}

#[test]
fn every_smaller_budget_and_every_stop_ends_the_query() -> Result<(), Error> {
    /// The plane x = 0.3, setting the stop in one of its calls.
    struct Plane(AtomicUsize);
    impl Provider for Plane {
        fn resolve(&self, _: u64, _: u64) -> Result<&dyn Field, Error> {
            Ok(self)
        }
    }
    impl Field for Plane {
        fn sample(&self, _: Vec3) -> Result<f64, Error> {
            Err(Error::Unsupported)
        }
        fn bounds_with(&self, b: Aabb, work: &mut Budget, stop: &Stop) -> Result<Interval, Error> {
            scx_field::charge(work, stop, 1)?;
            if self.0.fetch_sub(1, Relaxed) == 0 {
                stop.set();
            }
            let x = Ivl::new(b.min[0], b.max[0]).sub_ulp(Ivl::from(0.3));
            Ok(Interval { lo: x.lo, hi: x.hi })
        }
    }
    let graph = Graph {
        nodes: vec![Node::External { id: 1, revision: 1 }],
        root: 0,
    };
    let run = |at: usize, work: &mut Budget| {
        let plane = Plane(AtomicUsize::new(at));
        let result = Evaluator::new(&graph, Some(&plane))?.distance_to_zero(
            [0.; 3].into(),
            line(-1., 1.),
            Length::from_mm(0.01),
            64,
            work,
            &Stop::new(),
        );
        Ok::<_, Error>((result, at.wrapping_sub(plane.0.load(Relaxed))))
    };
    let mut work = Budget::unlimited();
    let (whole, calls) = run(usize::MAX, &mut work)?;
    let (d, witness, _) = unresolved(whole?)?;
    // A plane read through a provider is never proved to be there.
    assert!(d.lo <= 0.3 && witness.is_none());
    for at in 0..calls {
        assert_eq!(run(at, &mut Budget::unlimited())?.0, Err(Error::Cancelled));
    }
    assert_eq!(run(usize::MAX, &mut Budget::new(work.used()))?.0, whole);
    for less in 0..work.used() {
        assert_eq!(
            run(usize::MAX, &mut Budget::new(less))?.0,
            Err(Error::Limit)
        );
    }
    Ok(())
}
