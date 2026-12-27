// Written for solidcorex. Apache-2.0.
//! Compare the standalone graph with the independent spline evaluator.
use scx_field::{Aabb, Error, Field, Graph, Metric, Node};
use scx_field_eval::Evaluator;
use scx_hybrid::quilt::graph_between_caps;
use scx_num::{
    budget::{Budget, Stop},
    vector3d::Axis,
};
use scx_nurbs::{Approach::Above, KnotVector};
use scx_nurbs_surface::{Net, NurbsSurface};

type Cap = NurbsSurface<3>;

fn surface(
    axis: Axis,
    xs: &[f64],
    ys: &[f64],
    bad_knot: bool,
    rational: bool,
) -> Result<Cap, Error> {
    let mut points = Vec::new();
    for (i, &x) in xs.iter().enumerate() {
        for (j, &y) in ys.iter().enumerate() {
            // Neither linear nor separable, with different behaviour on each span.
            let h = 1. + ((3 * i + i * j + 7 * j * j) % 11) as f64 / 16.;
            points.push(axis.cyclic_from_last([x, y, h]));
        }
    }
    let net = Net::new(xs.len(), ys.len(), points).map_err(|_| Error::Defect)?;
    let knots = |count: usize, start: f64, step: f64, bad: bool| {
        let spans = count - 2;
        let mut k = vec![start; 3];
        for i in 1..spans {
            let t = start + i as f64 * step;
            k.push(if i == 1 && bad { t.next_up() } else { t });
        }
        k.extend([start + spans as f64 * step; 3]);
        KnotVector::new(2, k).map_err(|_| Error::Defect)
    };
    let weights = rational.then(|| net.map(|p| p[2] + 2.));
    Cap::new(
        knots(xs.len(), 2., 0.5, bad_knot)?,
        knots(ys.len(), -2., 3., false)?,
        net,
        weights,
    )
    .map_err(|_| Error::Defect)
}

fn below(a: &Cap, axis: Axis) -> Result<Cap, Error> {
    let net = a.points().map(|&p| {
        let [x, y, z] = axis.cyclic_to_last(p);
        axis.cyclic_from_last([x, y, z - 0.75])
    });
    a.with_points(net).map_err(|_| Error::Defect)
}

const XS: [f64; 5] = [1., 1.5, 2.5, 3.5, 4.];
const YS: [f64; 4] = [-1., 0., 2., 3.];

#[test]
fn signed_region_survives_serialization_at_knots_and_in_spans() -> Result<(), Error> {
    let stop = Stop::new();
    let mut work = Budget::unlimited();
    for axis in Axis::ALL {
        let a = surface(axis, &XS, &YS, false, false)?;
        let b = below(&a, axis)?;
        let field = graph_between_caps([&b.swapped(), &a], axis, &mut work, &stop)?;
        assert_eq!(
            field,
            graph_between_caps([&a.swapped(), &b], axis, &mut work, &stop)?
        );
        assert_eq!(field.height_error, 0.);
        let graph = field.graph;
        assert!(
            !graph
                .nodes
                .iter()
                .any(|n| matches!(n, Node::External { .. }))
        );
        let restored = Graph::from_bytes(&graph.to_bytes()?)?;
        assert_eq!(restored, graph);
        let eval = Evaluator::new(&restored, None)?;
        assert_eq!(eval.metric(), Metric::General);
        for i in 0..=24 {
            for j in 0..=16 {
                let uv = [2. + f64::from(i) / 16., -2. + 3. * f64::from(j) / 8.];
                let p = a.point(uv, [Above; 2]).map_err(|_| Error::Defect)?;
                let [x, y, h] = axis.cyclic_to_last(p);
                for dz in [-1., -0.75, -0.4, -0.1, 0., 0.125] {
                    let q = axis.cyclic_from_last([x, y, h + dz]);
                    let expected = dz
                        .max(-0.75 - dz)
                        .max(1. - x)
                        .max(x - 4.)
                        .max(-1. - y)
                        .max(y - 3.);
                    let actual = eval.sample_with(q, &mut work, &stop)?;
                    assert!(
                        (actual - expected).abs() < 1e-12,
                        "{axis:?} {uv:?} {dz} {actual} {expected}"
                    );
                }
            }
        }
        for p in [
            [0.99, 1., 1.],
            [4.01, 1., 1.],
            [2., -1.01, 1.],
            [2., 3.01, 1.],
        ] {
            assert!(eval.sample_with(axis.cyclic_from_last(p), &mut work, &stop)? > 0.);
        }
    }
    Ok(())
}

#[test]
fn one_span_interior_bounds_and_caller_controls() -> Result<(), Error> {
    let axis = Axis::Z;
    let a = surface(axis, &[0., 1., 2.], &[-1., 0., 1.], false, false)?;
    let b = below(&a, axis)?;
    let stop = Stop::new();
    let run = |budget: &mut Budget| graph_between_caps([&a, &b], axis, budget, &stop);
    let mut work = Budget::unlimited();
    let graph = run(&mut work)?;
    let used = work.used();
    assert_eq!(run(&mut Budget::new(used))?, graph);
    assert_eq!(run(&mut Budget::new(used - 1)), Err(Error::Limit));
    let eval = Evaluator::new(&graph.graph, None)?;
    let [x, y, z] = a
        .point([2.25, -0.5], [Above; 2])
        .map_err(|_| Error::Defect)?;
    let p = [x, y, z - 0.375];
    let range = eval.bounds_with(
        Aabb {
            min: p.map(|x| x - 0.001),
            max: p.map(|x| x + 0.001),
        },
        &mut work,
        &stop,
    )?;
    assert!(range.lo <= -0.375 && range.hi >= -0.375 && range.hi < 0.);
    stop.set();
    assert_eq!(run(&mut work), Err(Error::Cancelled));
    Ok(())
}

#[test]
fn bound_a_single_step_of_drift_and_require_room_for_both_caps() -> Result<(), Error> {
    let axis = Axis::Z;
    let mut xs = XS;
    xs[1] = xs[1].next_up();
    let a = surface(axis, &xs, &YS, false, false)?;
    let regular = surface(axis, &XS, &YS, false, false)?;
    let check =
        |x: &Cap, y: &Cap| graph_between_caps([x, y], axis, &mut Budget::unlimited(), &Stop::new());
    let b = below(&regular, axis)?;
    let field = check(&a, &b)?;
    assert_eq!(field.graph, check(&regular, &b)?.graph);
    assert_eq!(field, check(&b.swapped(), &a.swapped())?);
    // Max adjacent height change in x is 1/2. The derivative bound is
    // 2 * 3 * (1/2) / 3 = 1, so the height allowance is one x step.
    let step = xs[1] - XS[1];
    assert!(step <= field.height_error && field.height_error < 1.01 * step);
    let close = a
        .with_points(a.points().map(|&[x, y, z]| [x, y, z - 2. * step]))
        .map_err(|_| Error::Defect)?;
    // The gap covers either error alone but not both together.
    assert!(check(&regular, &close).is_ok());
    assert_eq!(check(&a, &close), Err(Error::Unknown));
    Ok(())
}

/// Far from the origin one step of drift is large enough to see. Controls
/// on a plane, two of them moved by `e` along an axis, move the join between
/// them by `e` and leave its height. The affine plane is then higher there by
/// `e` times the slope. The end controls stand half as far apart as the
/// inner ones, so the derivative bound is twice the slope.
#[test]
fn the_bound_holds_the_true_error_of_each_direction() -> Result<(), Error> {
    const AT: f64 = 1_073_741_824.;
    let stop = Stop::new();
    let e = 2. * (AT.next_up() - AT);
    let offsets = [0., 0.5, 1.5, 2.5, 3.5, 4.];
    let plate = |axis: Axis, [dx, dy]: [f64; 2], lift: f64| {
        let at = |i: usize, d: f64| AT + offsets[i] + if i == 2 || i == 3 { d } else { 0. };
        let mut points = Vec::new();
        for i in 0..6 {
            for j in 0..6 {
                let h = offsets[i] + 0.5 * offsets[j] + lift;
                points.push(axis.cyclic_from_last([at(i, dx), at(j, dy), h]));
            }
        }
        let net = Net::new(6, 6, points).map_err(|_| Error::Defect)?;
        let knots = KnotVector::new(2, vec![0., 0., 0., 1., 2., 3., 4., 4., 4.])
            .map_err(|_| Error::Defect)?;
        Cap::new(knots.clone(), knots, net, None).map_err(|_| Error::Defect)
    };
    for axis in Axis::ALL {
        let base = plate(axis, [0., 0.], -0.75)?;
        for drift in [[e, 0.], [0., e], [e, e]] {
            let top = plate(axis, drift, 0.)?;
            let true_error = drift[0] + 0.5 * drift[1];
            let p = top.point([2., 2.], [Above; 2]).map_err(|_| Error::Defect)?;
            for pair in [[&top, &base], [&base.swapped(), &top.swapped()]] {
                let field = graph_between_caps(pair, axis, &mut Budget::unlimited(), &stop)?;
                let eval = Evaluator::new(&field.graph, None)?;
                let value = eval.sample_with(p, &mut Budget::unlimited(), &stop)?;
                assert!((value + true_error).abs() < 1e-12, "{drift:?} {value}");
                let ratio = field.height_error / (2. * true_error);
                assert!((1. ..1. + 1e-12).contains(&ratio), "{drift:?} {ratio}");
            }
        }
    }
    Ok(())
}

#[test]
fn a_half_inch_plate_from_repeated_bisection_has_a_bounded_height_error() -> Result<(), Error> {
    use Node::{Constant, Sub, X, Z};
    use scx_field_mesh::sheet::height_sheet_pair;
    use scx_hybrid::quilt::quilt;
    let upper = Evaluator::new(
        &Graph {
            nodes: vec![Z, X, Sub(0, 1)],
            root: 2,
        },
        None,
    )?;
    let lower = Evaluator::new(
        &Graph {
            nodes: vec![X, Constant(1.), Sub(0, 1), Z, Sub(2, 3)],
            root: 4,
        },
        None,
    )?;
    let domain = Aabb {
        min: [0., 0., -2.],
        max: [12.7, 1., 14.],
    };
    let stop = Stop::new();
    let mut work = Budget::unlimited();
    let [a, b] = height_sheet_pair(
        [&upper, &lower],
        domain,
        Axis::Z,
        0.5,
        4096,
        &mut work,
        &stop,
    )?;
    assert_eq!(a.shape(), [33, 33]);
    let a = quilt(&a, 2., &mut work, &stop)?;
    let b = quilt(&b, 2., &mut work, &stop)?;
    let field = graph_between_caps([a.surface(), b.surface()], Axis::Z, &mut work, &stop)?;
    assert!(field.height_error > 0. && field.height_error < 1e-13);
    let eval = Evaluator::new(&field.graph, None)?;
    let p = [6.35, 0.5, 5.85];
    let inside = eval.bounds_with(Aabb { min: p, max: p }, &mut work, &stop)?;
    assert!(inside.hi < -field.height_error);
    Ok(())
}

#[test]
fn reject_uneven_grids_weighting_contact_and_crossing() -> Result<(), Error> {
    let a = surface(Axis::Z, &XS, &YS, false, false)?;
    let b = below(&a, Axis::Z)?;
    let check = |x: &Cap, y: &Cap| {
        graph_between_caps([x, y], Axis::Z, &mut Budget::unlimited(), &Stop::new())
    };
    let mut drift = XS;
    drift[1] = 1.6;
    for bad in [
        surface(Axis::Z, &drift, &YS, false, false)?,
        surface(Axis::Z, &XS, &YS, true, false)?,
        surface(Axis::Z, &XS, &YS, false, true)?,
        surface(Axis::Z, &[1., 2.5, 4.], &YS, false, false)?,
    ] {
        assert_eq!(check(&bad, &b), Err(Error::Unsupported));
    }
    let skew = a
        .with_points(
            a.points()
                .map(|&[x, y, z]| [if x == 2.5 && y == 2. { x.next_up() } else { x }, y, z]),
        )
        .map_err(|_| Error::Defect)?;
    assert_eq!(check(&skew, &b), Err(Error::Unsupported));
    assert_eq!(check(&a, &a), Err(Error::Unknown));
    let crossing = b
        .with_points(
            b.points()
                .map(|&[x, y, z]| [x, y, if x == 4. && y == 3. { 3. } else { z }]),
        )
        .map_err(|_| Error::Defect)?;
    assert_eq!(check(&a, &crossing), Err(Error::Unknown));
    Ok(())
}

#[test]
fn valid_pair_can_exceed_the_graph_node_limit() -> Result<(), Error> {
    let mut grid = vec![0.];
    grid.extend((0..192).map(|i| f64::from(i) + 0.5));
    grid.push(192.);
    let a = surface(Axis::Z, &grid, &grid, false, false)?;
    let b = below(&a, Axis::Z)?;
    assert_eq!(
        graph_between_caps([&a, &b], Axis::Z, &mut Budget::unlimited(), &Stop::new()),
        Err(Error::Limit)
    );
    Ok(())
}

#[test]
fn reject_other_footprints_open_knots_and_an_overflowing_width() -> Result<(), Error> {
    let check = |x: &Cap, y: &Cap| {
        graph_between_caps([x, y], Axis::Z, &mut Budget::unlimited(), &Stop::new())
    };
    let a = surface(Axis::Z, &XS, &YS, false, false)?;
    let shifted = below(
        &surface(Axis::Z, &XS.map(|x| x + 1.), &YS, false, false)?,
        Axis::Z,
    )?;
    assert_eq!(check(&a, &shifted), Err(Error::Unsupported));
    let wide = surface(Axis::Z, &[-1.5e308, 0., 1.5e308], &YS, false, false)?;
    assert_eq!(
        check(&wide, &below(&wide, Axis::Z)?),
        Err(Error::Unsupported)
    );
    let one = surface(Axis::Z, &[0., 1., 2.], &[-1., 0., 1.], false, false)?;
    let open = || KnotVector::new(2, vec![0., 1., 2., 3., 4., 5.]).map_err(|_| Error::Defect);
    let open = Cap::new(open()?, open()?, one.points().clone(), None).map_err(|_| Error::Defect)?;
    assert_eq!(
        check(&open, &below(&open, Axis::Z)?),
        Err(Error::Unsupported)
    );
    Ok(())
}

#[test]
fn repeated_pairs_fit_the_preview_limit_without_losing_lower_detail() -> Result<(), Error> {
    let mut grid = vec![0.];
    grid.extend((0..16).map(|i| f64::from(i) + 0.5));
    grid.push(16.);
    let axis = Axis::Z;
    let a = surface(axis, &grid, &grid, false, false)?;
    let a = a
        .with_points(a.points().map(|&[x, y, _]| [x, y, 1. + x * y / 1024.]))
        .map_err(|_| Error::Defect)?;
    let b = below(&a, axis)?;
    // Break a symmetry in only one net. Using top alone as the key
    // would incorrectly assign one bottom corner to the other.
    let b = b
        .with_points(
            b.points()
                .map(|&[x, y, h]| [x, y, if x == 0. && y == 16. { h + 0.125 } else { h }]),
        )
        .map_err(|_| Error::Defect)?;
    let stop = Stop::new();
    let mut work = Budget::unlimited();
    let g = graph_between_caps([&a, &b], axis, &mut work, &stop)?;
    assert!(g.graph.nodes.len() <= 2048, "{} nodes", g.graph.nodes.len());
    let used = work.used();
    assert_eq!(
        graph_between_caps([&b, &a], axis, &mut Budget::new(used), &stop)?,
        g
    );
    assert_eq!(
        graph_between_caps([&a, &b], axis, &mut Budget::new(used - 1), &stop),
        Err(Error::Limit)
    );
    let eval = Evaluator::new(&g.graph, None)?;
    for (p, expected) in [
        ([0., 16., 0.], 0.375),
        ([16., 0., 0.], 0.25),
        ([8., 8., 1.5], 0.4375),
    ] {
        let actual = eval.sample_with(p, &mut work, &stop)?;
        assert!((actual - expected).abs() < 1e-12);
    }
    Ok(())
}

#[test]
fn unique_pairs_keep_the_smaller_row_graph() -> Result<(), Error> {
    let mut grid = vec![0.];
    grid.extend((0..16).map(|i| f64::from(i) + 0.5));
    grid.push(16.);
    let axis = Axis::Z;
    let a = surface(axis, &grid, &grid, false, false)?;
    let a = a
        .with_points(
            a.points()
                .map(|&[x, y, _]| [x, y, 1. + (x + 64. * y) / 1024.]),
        )
        .map_err(|_| Error::Defect)?;
    let b = below(&a, axis)?;
    let stop = Stop::new();
    let mut work = Budget::unlimited();
    let g = graph_between_caps([&a, &b], axis, &mut work, &stop)?;
    assert_eq!(g.graph.nodes.len(), 2420);
    let eval = Evaluator::new(&g.graph, None)?;
    let sample = eval.sample_with([4., 8., 2.], &mut work, &stop)?;
    assert!((sample - (1. - 516. / 1024.)).abs() < 1e-12);
    Ok(())
}
