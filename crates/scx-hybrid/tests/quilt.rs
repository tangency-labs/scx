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
