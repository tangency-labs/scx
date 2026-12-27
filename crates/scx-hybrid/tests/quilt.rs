// Written for solidcorex. Apache-2.0.
//! Graph topology, distance bounds and seam regression tests.
use scx_field::{
    Aabb, Error, Graph,
    Node::{self, *},
};
use scx_field_eval::Evaluator;
use scx_field_mesh::sheet::height_sheet;
use scx_hybrid::quilt::quilt;
use scx_num::budget::{Budget, Stop};
use scx_nurbs::Approach::{Above, Below};
use std::collections::BTreeMap;

fn graph(nodes: Vec<Node>) -> Result<Evaluator<'static>, Error> {
    Evaluator::new(
        &Graph {
            root: nodes.len() as u32 - 1,
            nodes,
        },
        None,
    )
}
const DOMAIN: Aabb = Aabb {
    min: [1., 1., 0.],
    max: [2., 2., 5.],
};

#[test]
fn saddle_is_one_disc_and_one_continuous_quilt() -> Result<(), Error> {
    let field = graph(vec![X, Y, Z, Mul(0, 1), Sub(2, 3)])?;
    let stop = Stop::new();
    let mut budget = Budget::new(20_000_000);
    let sheet = height_sheet(&field, DOMAIN, 0.16, 16_384, &mut budget, &stop)?;
    let [nx, ny] = sheet.shape();
    let mesh = sheet.mesh();
    assert!(nx > 3 && ny > 3 && sheet.upward() && sheet.bound() <= 0.16);
    let mut edges = BTreeMap::new();
    for &[a, b, c] in &mesh.triangles {
        for (p, q) in [(a, b), (b, c), (c, a)] {
            let count = edges.entry((p.min(q), p.max(q))).or_insert((0, 0));
            count.0 += 1;
            count.1 += if p < q { 1 } else { -1 };
        }
    }
    assert_eq!(mesh.vertices.len() + mesh.triangles.len(), edges.len() + 1);
    assert_eq!(
        edges.values().filter(|e| e.0 == 1).count(),
        2 * (nx + ny - 2)
    );
    assert!(edges.values().all(|e| e.0 == 1 || *e == (2, 0)));
    for (p, b) in mesh.vertices.iter().zip(sheet.brackets()) {
        let true_z = p[0] * p[1];
        assert!(b.lo <= true_z && true_z <= b.hi);
    }
    let result = quilt(&sheet, 0.8, &mut budget, &stop)?;
    let nu = (nx - 1) / 2;
    let nv = (ny - 1) / 2;
    let mut worst = 0_f64;
    for i in 0..=nu * 4 {
        for j in 0..=nv * 4 {
            let uv = [i as f64 / 4., j as f64 / 4.];
            let s = result.surface();
            let [x, y, z] = s.point(uv, [Above; 2]).map_err(|_| Error::Unknown)?;
            let other = s.point(uv, [Below; 2]).map_err(|_| Error::Unknown)?;
            for (a, b) in [x, y, z].into_iter().zip(other) {
                assert!((a - b).abs() < 1e-12);
            }
            assert!((1.0..=2.0).contains(&x) && (1.0..=2.0).contains(&y));
            worst = worst.max((x * y - z).abs());
        }
    }
    assert!(worst <= result.bound() && result.bound() <= 0.8 && result.upward());
    eprintln!(
        "saddle {nx}x{ny}, {} triangles, {nu}x{nv} spans, mesh {}, spline {}, max probe {worst}, work {}",
        mesh.triangles.len(),
        sheet.bound(),
        result.bound(),
        budget.used()
    );
    let saddle = [0., 0., 0., 1.];
    let bound = result.bilinear_error(saddle, &mut budget, &stop)?;
    eprintln!("bilinear bound {bound}");
    assert!(worst <= bound && bound < 0.001);
    assert!(result.bilinear_error([0., 0., 0., 0.], &mut budget, &stop)? > 3.99);
    assert_eq!(
        result.bilinear_error(saddle, &mut Budget::new(323), &stop),
        Err(Error::Limit)
    );
    assert!(matches!(
        quilt(&sheet, 1e-6, &mut budget, &stop),
        Err(Error::Unknown)
    ));
    Ok(())
}

#[test]
fn opposite_orientation_and_caller_limits() -> Result<(), Error> {
    let field = graph(vec![Constant(2.5), Z, Sub(0, 1)])?;
    let stop = Stop::new();
    let run = |limit| height_sheet(&field, DOMAIN, 0.05, 4, &mut Budget::new(limit), &stop);
    let mut budget = Budget::unlimited();
    let sheet = height_sheet(&field, DOMAIN, 0.05, 4, &mut budget, &stop)?;
    assert!(!sheet.upward());
    assert_eq!(sheet.mesh().triangles[0], [0, 4, 3]);
    assert!(run(budget.used()).is_ok());
    assert!(matches!(run(budget.used() - 1), Err(Error::Limit)));
    assert!(matches!(
        quilt(&sheet, 0.1, &mut Budget::new(0), &stop),
        Err(Error::Limit)
    ));
    stop.set();
    assert!(matches!(run(u64::MAX), Err(Error::Cancelled)));
    assert!(matches!(
        quilt(&sheet, 0.1, &mut budget, &stop),
        Err(Error::Cancelled)
    ));
    Ok(())
}

#[test]
fn reject_three_layers_despite_opposite_endpoint_signs() -> Result<(), Error> {
    let f = graph(vec![
        Z,
        Constant(1.),
        Sub(0, 1),
        Constant(2.),
        Sub(0, 3),
        Constant(3.),
        Sub(0, 5),
        Mul(2, 4),
        Mul(7, 6),
    ])?;
    let result = height_sheet(&f, DOMAIN, 0.3, 80, &mut Budget::unlimited(), &Stop::new());
    assert!(matches!(result, Err(Error::Unknown | Error::Limit)));
    Ok(())
}

#[test]
fn unequal_spacing_on_a_cubic_graph() -> Result<(), Error> {
    let f = graph(vec![X, Z, Mul(0, 0), Mul(0, 2), Sub(1, 3)])?;
    let domain = Aabb {
        max: [2., 2., 9.],
        ..DOMAIN
    };
    let mut budget = Budget::unlimited();
    let stop = Stop::new();
    let sheet = height_sheet(&f, domain, 0.4, 16384, &mut budget, &stop)?;
    let [nx, ny] = sheet.shape();
    let xs = sheet
        .mesh()
        .vertices
        .iter()
        .step_by(ny)
        .map(|p| p[0])
        .collect::<Vec<_>>();
    assert!(xs.windows(3).any(|p| p[1] - p[0] != p[2] - p[1]));
    let fit = quilt(&sheet, 2., &mut budget, &stop)?;
    check_seams(&fit.panels_to(0., &mut budget, &stop)?);
    for i in 0..=8 * (nx - 1) {
        let uv = [i as f64 / 16., (ny - 1) as f64 / 4.];
        let [x, _, z] = fit
            .surface()
            .point(uv, [Above; 2])
            .map_err(|_| Error::Unknown)?;
        assert!((z - x * x * x).abs() <= fit.bound());
    }
    Ok(())
}

fn check_seams(panels: &[scx_nurbs_surface::NurbsSurface<3>; 6]) {
    use scx_nurbs_surface::ParamAxis::{U, V};
    let mut borders = Vec::new();
    for panel in panels {
        let net = panel.points();
        let (nu, nv) = (net.nrows(), net.ncols());
        let u = |v| (0..nu).filter_map(|i| net.get(i, v)).collect::<Vec<_>>();
        let v = |u| (0..nv).filter_map(|j| net.get(u, j)).collect::<Vec<_>>();
        // Keep each curve in increasing parameter order, record traversal separately.
        borders.extend([
            (panel.knots(U), u(0), true),
            (panel.knots(V), v(nu - 1), true),
            (panel.knots(U), u(nv - 1), false),
            (panel.knots(V), v(0), false),
        ]);
    }
    for (knots, row, forward) in &borders {
        let mates = borders
            .iter()
            .filter(|(k, r, f)| k == knots && r == row && f != forward);
        assert_eq!(mates.count(), 1);
    }
}

#[test]
fn close_both_material_directions_only_with_separation() -> Result<(), Error> {
    for (op, floor, wrong) in [(Sub(2, 3), 0., 5.), (Sub(3, 2), 5., 0.)] {
        let f = graph(vec![X, Y, Z, Mul(0, 1), op])?;
        let mut budget = Budget::unlimited();
        let stop = Stop::new();
        let sheet = height_sheet(&f, DOMAIN, 0.16, 16384, &mut budget, &stop)?;
        let fit = quilt(&sheet, 0.8, &mut budget, &stop)?;
        let mut spent = Budget::unlimited();
        let panels = fit.panels_to(floor, &mut spent, &stop)?;
        check_seams(&panels);
        assert_eq!(
            panels[0].points().get(0, 1).map(|p| p[0] == 1.),
            Some(fit.upward())
        );
        assert!(panels[1].points().points().iter().all(|p| p[2] == floor));
        for rejected in [wrong, 2.5, if fit.upward() { 1. } else { 4. }] {
            assert!(matches!(
                fit.panels_to(rejected, &mut budget, &stop),
                Err(Error::Unknown)
            ));
        }
        assert!(matches!(
            fit.panels_to(f64::NAN, &mut budget, &stop),
            Err(Error::Invalid)
        ));
        let run = |limit| fit.panels_to(floor, &mut Budget::new(limit), &stop);
        assert!(run(spent.used()).is_ok());
        assert!(matches!(run(spent.used() - 1), Err(Error::Limit)));
        stop.set();
        assert!(matches!(run(u64::MAX), Err(Error::Cancelled)));
    }
    Ok(())
}

#[test]
fn principal_graphs_keep_model_coordinates_winding_and_work() -> Result<(), Error> {
    use scx_field_mesh::sheet::height_sheet_along;
    use scx_num::vector3d::{Axis, Vec3};
    // h = u + v/2, u in [1,2], v in [4,6]. Specify all coordinates
    // independently of the permutation routines used by the implementation.
    let mut previous = None;
    for (axis, [u, v, h], min, max, [i, j, k]) in [
        (Axis::X, [Y, Z, X], [0., 1., 4.], [8., 2., 6.], [1, 2, 0]),
        (Axis::Y, [Z, X, Y], [4., 0., 1.], [6., 8., 2.], [2, 0, 1]),
        (Axis::Z, [X, Y, Z], [1., 4., 0.], [2., 6., 8.], [0, 1, 2]),
    ] {
        for up in [false, true] {
            let field = graph(vec![
                u,
                v,
                h,
                Constant(0.5),
                Mul(1, 3),
                Add(0, 4),
                if up { Sub(2, 5) } else { Sub(5, 2) },
            ])?;
            let domain = Aabb { min, max };
            let stop = Stop::new();
            let sample = |along, budget: &mut Budget| {
                height_sheet_along(&field, domain, along, 0.3, 256, budget, &stop)
            };
            let mut budget = Budget::unlimited();
            let sheet = sample(axis, &mut budget)?;
            assert_eq!(sheet.height_axis(), axis);
            assert_eq!(sheet.upward(), up);
            let spent = budget.used();
            assert!(sample(axis, &mut Budget::new(spent)).is_ok());
            assert!(matches!(
                sample(axis, &mut Budget::new(spent - 1)),
                Err(Error::Limit)
            ));
            assert!(matches!(
                sample(Axis::ALL[i], &mut Budget::unlimited()),
                Err(Error::Unknown)
            ));
            let mesh = sheet.mesh();
            for (p, b) in mesh.vertices.iter().zip(sheet.brackets()) {
                let exact = p[i] + 0.5 * p[j];
                assert!(b.lo <= exact && exact <= b.hi);
                assert_eq!(p[k], b.lo.midpoint(b.hi));
            }
            let mut g = [0.; 3];
            g[i] = -1.;
            g[j] = -0.5;
            g[k] = 1.;
            let gradient = Vec3::from(g);
            for tri in &mesh.triangles {
                let [a, b, c] = tri.map(|n| Vec3::from(mesh.vertices[n as usize]));
                let dot = (b - a).cross(c - a).dot(gradient);
                assert!(if up { dot > 0. } else { dot < 0. });
            }
            let q = quilt(&sheet, 1.5, &mut budget, &stop)?;
            assert_eq!(q.height_axis(), axis);
            let error = q.bilinear_error([0., 1., 0.5, 0.], &mut budget, &stop)?;
            assert!(error < 0.001);
            assert!(q.bilinear_error([0., 0.5, 1., 0.], &mut budget, &stop)? > 1.);
            let p = q
                .surface()
                .point([0., 0.], [Above; 2])
                .map_err(|_| Error::Unknown)?;
            assert_eq!([p[i], p[j]], [1., 4.]);
            assert!((p[k] - 3.).abs() <= error);
            let plane = if up { 0. } else { 8. };
            let panels = q.panels_to(plane, &mut budget, &stop)?;
            check_seams(&panels);
            for (face, dimension, value) in [
                (1, k, plane),
                (2, i, 1.),
                (3, i, 2.),
                (4, j, 4.),
                (5, j, 6.),
            ] {
                assert!(
                    panels[face]
                        .points()
                        .points()
                        .iter()
                        .all(|p| p[dimension] == value)
                );
            }
            let results = (
                spent,
                budget.used(),
                sheet.shape(),
                sheet.bound(),
                q.bound(),
                error,
            );
            if let Some(prior) = previous.replace(results) {
                assert_eq!(prior, results);
            }
            stop.set();
            assert!(matches!(sample(axis, &mut budget), Err(Error::Cancelled)));
        }
    }
    Ok(())
}

#[test]
fn curved_caps_overlap_in_global_height_but_separate_locally() -> Result<(), Error> {
    use scx_field_mesh::sheet::height_sheet_along;
    use scx_num::vector3d::Axis;
    for axis in Axis::ALL {
        let [x, y, z] = axis.cyclic_to_last([X, Y, Z]);
        let high = graph(vec![x, y, z, Mul(0, 1), Sub(2, 3)])?;
        let low = graph(vec![
            x,
            y,
            z,
            Mul(0, 1),
            Constant(0.75),
            Sub(3, 4),
            Sub(5, 2),
        ])?;
        let domain = Aabb {
            min: axis.cyclic_from_last(DOMAIN.min),
            max: axis.cyclic_from_last(DOMAIN.max),
        };
        let stop = Stop::new();
        let mut budget = Budget::unlimited();
        let mut make = |f: &Evaluator<'_>| {
            let s = height_sheet_along(f, domain, axis, 0.16, 16384, &mut budget, &stop)?;
            quilt(&s, 0.8, &mut budget, &stop)
        };
        let top = make(&high)?;
        let base = make(&low)?;
        let gap = top.height_gap(&base, &mut budget, &stop)?;
        assert!(gap.lo > 0.27 && gap.lo <= 0.75 && gap.hi >= 0.75 && gap.hi < 1.23);
        assert_eq!(base.height_gap(&top, &mut budget, &stop)?, gap);
        for (a, b) in [(&top, &base), (&base, &top)] {
            let panels = a.panels_between(b, &mut budget, &stop)?;
            check_seams(&panels);
            for (panel, q) in panels.iter().take(2).zip([a, b]) {
                let expected = if q.upward() {
                    q.surface().clone()
                } else {
                    q.surface().swapped()
                };
                assert_eq!(panel.points().points(), expected.points().points());
            }
        }
        let mut used = Budget::unlimited();
        top.panels_between(&base, &mut used, &stop)?;
        let run = |limit| top.panels_between(&base, &mut Budget::new(limit), &stop);
        assert!(run(used.used()).is_ok());
        assert!(matches!(run(used.used() - 1), Err(Error::Limit)));
        stop.set();
        assert!(matches!(run(u64::MAX), Err(Error::Cancelled)));
    }
    Ok(())
}

#[test]
fn reject_contact_crossing_ambiguous_or_incompatible_quilts() -> Result<(), Error> {
    use scx_field_mesh::sheet::height_sheet_along;
    use scx_num::vector3d::Axis;
    let stop = Stop::new();
    let make = |nodes, domain, axis, tol| {
        let f = graph(nodes)?;
        let mut work = Budget::unlimited();
        let s = height_sheet_along(&f, domain, axis, tol, 16384, &mut work, &stop)?;
        quilt(&s, 5., &mut work, &stop)
    };
    let mut work = Budget::unlimited();
    let top = make(vec![Z, X, Sub(0, 1)], DOMAIN, Axis::Z, 0.3)?;
    assert_eq!(top.height_gap(&top, &mut work, &stop), Err(Error::Invalid));
    let y = make(vec![Constant(1.5), Y, Sub(0, 1)], DOMAIN, Axis::Y, 0.3)?;
    assert_eq!(top.height_gap(&y, &mut work, &stop), Err(Error::Invalid));
    // Same resolution, but one edge has moved by a single floating-point step.
    let shifted = Aabb {
        min: [1_f64.next_up(), 1., 0.],
        ..DOMAIN
    };
    for (domain, tol) in [(shifted, 0.3), (DOMAIN, 0.14)] {
        let other = make(vec![X, Z, Sub(0, 1)], domain, Axis::Z, tol)?;
        assert_eq!(
            top.height_gap(&other, &mut work, &stop),
            Err(Error::Unsupported)
        );
    }
    for nodes in [
        vec![X, Z, Sub(0, 1)],
        vec![X, Z, Constant(0.01), Sub(0, 2), Sub(3, 1)],
        vec![X, Z, Constant(0.5), Add(0, 2), Sub(3, 1)],
        vec![X, Z, Constant(3.), Sub(2, 0), Sub(3, 1)],
    ] {
        let b = make(nodes, DOMAIN, Axis::Z, 0.3)?;
        assert!(top.height_gap(&b, &mut work, &stop)?.lo <= 0.);
        assert!(matches!(
            top.panels_between(&b, &mut work, &stop),
            Err(Error::Unknown)
        ));
    }
    Ok(())
}

#[test]
fn different_refinement_requests_share_one_transverse_grid() -> Result<(), Error> {
    use scx_field_mesh::sheet::height_sheet_pair;
    use scx_num::vector3d::Axis;
    // The upper graph x^3 requests fine rows on the right, the lower
    // graph y^3 - 10 requests fine columns at the far edge.
    let high = graph(vec![X, Z, Mul(0, 0), Mul(0, 2), Sub(1, 3)])?;
    let low = graph(vec![
        Y,
        Z,
        Mul(0, 0),
        Mul(0, 2),
        Constant(10.),
        Sub(3, 4),
        Sub(5, 1),
    ])?;
    let domain = Aabb {
        min: [1., 1., -10.],
        max: [2., 2., 10.],
    };
    let stop = Stop::new();
    let mut work = Budget::unlimited();
    let mut single = |f: &Evaluator<'_>| height_sheet(f, domain, 0.4, 16384, &mut work, &stop);
    let a = single(&high)?;
    let b = single(&low)?;
    eprintln!(
        "separate work {} visits {}",
        work.used(),
        a.mesh().visited_cells + b.mesh().visited_cells
    );
    assert_ne!(a.shape(), b.shape());
    let qa = quilt(&a, 2., &mut work, &stop)?;
    let qb = quilt(&b, 2., &mut work, &stop)?;
    assert_eq!(
        qa.height_gap(&qb, &mut work, &stop),
        Err(Error::Unsupported)
    );
    let pair = |fields, cap, work: &mut Budget| {
        height_sheet_pair(fields, domain, Axis::Z, 0.4, cap, work, &stop)
    };
    let mut spent = Budget::unlimited();
    let [top, base] = pair([&high, &low], 32768, &mut spent)?;
    let visits = top.mesh().visited_cells + base.mesh().visited_cells;
    eprintln!(
        "independent {:?} {:?}, paired {:?}, visited {visits}, work {}",
        a.shape(),
        b.shape(),
        top.shape(),
        spent.used()
    );
    assert_eq!(top.shape(), base.shape());
    assert_eq!(top.mesh().visited_cells, base.mesh().visited_cells);
    assert!(top.upward() && !base.upward());
    assert!(top.bound() <= 0.4 && base.bound() <= 0.4);
    for (i, (p, q)) in top
        .mesh()
        .vertices
        .iter()
        .zip(&base.mesh().vertices)
        .enumerate()
    {
        assert_eq!(p[..2], q[..2]);
        let [x, y, _] = *p;
        for (sheet, z) in [(&top, x * x * x), (&base, y * y * y - 10.)] {
            let r = sheet.brackets()[i];
            assert!(r.lo <= z && z <= r.hi);
        }
    }
    let upper = quilt(&top, 2., &mut work, &stop)?;
    let lower = quilt(&base, 2., &mut work, &stop)?;
    let gap = upper.height_gap(&lower, &mut work, &stop)?;
    assert!(gap.lo > 0. && gap.lo <= 3. && gap.hi >= 17.);
    check_seams(&upper.panels_between(&lower, &mut work, &stop)?);
    let [rev_b, rev_a] = pair([&low, &high], visits, &mut Budget::new(spent.used()))?;
    for (f, r) in [(&top, &rev_a), (&base, &rev_b)] {
        assert_eq!(f.brackets(), r.brackets());
        assert_eq!(f.mesh().vertices, r.mesh().vertices);
        assert_eq!(f.mesh().triangles, r.mesh().triangles);
    }
    assert!(matches!(
        pair([&high, &low], visits - 1, &mut work),
        Err(Error::Limit)
    ));
    assert!(matches!(
        pair([&high, &low], visits, &mut Budget::new(spent.used() - 1)),
        Err(Error::Limit)
    ));
    Ok(())
}

#[test]
fn shared_sampling_never_implies_separation() -> Result<(), Error> {
    use scx_field_mesh::sheet::height_sheet_pair;
    use scx_num::vector3d::Axis;
    let stop = Stop::new();
    let first = graph(vec![Z, X, Sub(0, 1)])?;
    let second = graph(vec![Constant(1.5), Z, Sub(0, 1)])?;
    let no_zero = graph(vec![Constant(-1.)])?;
    let mut budget = Budget::unlimited();
    let mut sample = |other: &dyn scx_field::Field, cap| {
        height_sheet_pair(
            [&first, other],
            DOMAIN,
            Axis::Z,
            1.,
            cap,
            &mut budget,
            &stop,
        )
    };
    assert!(matches!(sample(&second, 7), Err(Error::Limit)));
    assert!(matches!(sample(&no_zero, 8), Err(Error::Unknown)));
    let [a, b] = sample(&second, 8)?;
    assert_eq!(a.mesh().visited_cells, 4);
    assert_eq!(b.mesh().visited_cells, 4);
    let mut work = Budget::unlimited();
    let upper = quilt(&a, 2., &mut work, &stop)?;
    let lower = quilt(&b, 2., &mut work, &stop)?;
    assert!(matches!(
        upper.panels_between(&lower, &mut work, &stop),
        Err(Error::Unknown)
    ));
    stop.set();
    assert!(matches!(sample(&second, 8), Err(Error::Cancelled)));
    Ok(())
}

#[test]
fn cancellation_in_second_regularity_query_wins_over_uncertainty() -> Result<(), Error> {
    use scx_field::{Field, Interval};
    use scx_field_mesh::sheet::height_sheet_pair;
    use scx_num::vector3d::Axis;
    struct Cancel(Evaluator<'static>);
    impl Field for Cancel {
        fn sample(&self, p: [f64; 3]) -> Result<f64, Error> {
            self.0.sample(p)
        }
        fn bounds_with(&self, b: Aabb, work: &mut Budget, stop: &Stop) -> Result<Interval, Error> {
            self.0.bounds_with(b, work, stop)
        }
        fn axis_regular_with(
            &self,
            _b: Aabb,
            _work: &mut Budget,
            stop: &Stop,
        ) -> Result<bool, Error> {
            stop.set();
            Err(Error::Unknown)
        }
    }
    let a = graph(vec![Z, Constant(2.), Sub(0, 1)])?;
    let b = Cancel(graph(vec![Constant(1.), Z, Sub(0, 1)])?);
    let mut work = Budget::unlimited();
    let result = height_sheet_pair([&a, &b], DOMAIN, Axis::Z, 0.1, 8, &mut work, &Stop::new());
    assert!(matches!(result, Err(Error::Cancelled)));
    assert!(work.used() > 0);
    Ok(())
}

#[test]
fn separation_can_be_smaller_than_a_span_height_range() -> Result<(), Error> {
    use scx_field_mesh::sheet::height_sheet_pair;
    use scx_num::vector3d::Axis;
    let stop = Stop::new();
    let high = graph(vec![X, Y, Z, Mul(0, 1), Sub(2, 3)])?;
    let pair = |delta, work: &mut Budget| {
        let low = graph(vec![
            X,
            Y,
            Z,
            Mul(0, 1),
            Constant(delta),
            Sub(3, 4),
            Sub(5, 2),
        ])?;
        let [a, b] = height_sheet_pair([&high, &low], DOMAIN, Axis::Z, 0.16, 32768, work, &stop)?;
        Ok::<_, Error>((quilt(&a, 0.8, work, &stop)?, quilt(&b, 0.8, work, &stop)?))
    };
    let mut work = Budget::unlimited();
    let (upper, lower) = pair(0.25, &mut work)?;
    let mut meter = Budget::unlimited();
    let gap = upper.height_gap(&lower, &mut meter, &stop)?;
    eprintln!(
        "thin layer {gap:?}, pair+fit {}, gap work {}",
        work.used(),
        meter.used()
    );
    assert!(upper.bound() > 0.45 && lower.bound() > 0.45);
    assert!(gap.lo > 0. && gap.lo <= 0.25 && gap.hi >= 0.25 && gap.hi < 0.5);
    assert_eq!(
        lower.height_gap(&upper, &mut Budget::new(meter.used()), &stop)?,
        gap
    );
    assert_eq!(
        upper.height_gap(&lower, &mut Budget::new(meter.used() - 1), &stop),
        Err(Error::Limit)
    );
    check_seams(&upper.panels_between(&lower, &mut work, &stop)?);
    // Positive control differences alone cannot certify the source graphs.
    let (a, b) = pair(0.1, &mut work)?;
    for (p, q) in a
        .surface()
        .points()
        .points()
        .iter()
        .zip(b.surface().points().points())
    {
        assert!(p[2] - q[2] > 0.09);
    }
    assert!(matches!(
        a.panels_between(&b, &mut work, &stop),
        Err(Error::Unknown)
    ));
    Ok(())
}

#[test]
fn separated_sources_can_produce_crossing_quilts() -> Result<(), Error> {
    use scx_field_mesh::sheet::height_sheet_pair;
    use scx_num::vector3d::Axis;
    // The lower source 0.99 - 0.4(2.1 - x)^4 is everywhere below 1.
    // Its coarse quadratic interpolant overshoots the plane near x=1.8.
    let high = graph(vec![Z, Constant(1.), Sub(0, 1)])?;
    let low = graph(vec![
        X,
        Z,
        Constant(2.1),
        Sub(2, 0),
        Mul(3, 3),
        Mul(4, 4),
        Constant(0.4),
        Mul(6, 5),
        Constant(0.99),
        Sub(8, 7),
        Sub(9, 1),
    ])?;
    let stop = Stop::new();
    let mut work = Budget::unlimited();
    let [a, b] = height_sheet_pair([&high, &low], DOMAIN, Axis::Z, 0.65, 8, &mut work, &stop)?;
    assert!(a.brackets().iter().all(|r| r.lo > 0.999));
    assert!(b.brackets().iter().all(|r| r.hi < 0.991));
    let top = quilt(&a, 1., &mut work, &stop)?;
    let floor = quilt(&b, 1., &mut work, &stop)?;
    let height = |q: &scx_hybrid::quilt::Quilt| {
        q.surface()
            .point([0.8, 0.5], [Above; 2])
            .map(|p| p[2])
            .map_err(|_| Error::Unknown)
    };
    assert!(height(&floor)? > height(&top)?);
    assert!(top.height_gap(&floor, &mut work, &stop)?.lo < 0.);
    assert!(matches!(
        top.panels_between(&floor, &mut work, &stop),
        Err(Error::Unknown)
    ));
    Ok(())
}
