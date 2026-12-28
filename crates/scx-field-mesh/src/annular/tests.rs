// Written for solidcorex. Apache-2.0.
use super::*;
use crate::embedding::Contact;
use scx_field::GraphBuilder;
use scx_num::fmath::hypot;

fn bore(inner: f64, half: f64, clip: f64) -> Result<Graph, Error> {
    let mut g = GraphBuilder::new();
    let [x, y, z] = g.coordinates()?;
    let rho = g.radial(x, y)?;
    let mut disk = |r, h| {
        let radius = g.constant(r)?;
        let radial = g.sub(rho, radius)?;
        let solid = g.extrude(radial, z, h)?;
        let trim = g.push(Node::Box {
            center: [0., 0., 5.],
            half: [clip, 6., 5.],
        })?;
        g.intersection(solid, trim)
    };
    let outer = disk(5., 11.)?;
    let hole = disk(inner, half)?;
    let root = g.difference(outer, hole)?;
    g.finish(root)
}

fn taper(outer_apex: f64, inner_apex: f64) -> Result<Graph, Error> {
    let mut g = GraphBuilder::new();
    let [x, y, z] = g.coordinates()?;
    let rho = g.radial(x, y)?;
    let one = g.constant(1.)?;
    let mut radius = |r, h, swap| {
        let base = g.constant(r)?;
        let apex = g.constant(h)?;
        let zeta = g.div(z, apex)?;
        let t = g.sub(one, zeta)?;
        if swap { g.mul(t, base) } else { g.mul(base, t) }
    };
    let outer = radius(5., outer_apex, true)?;
    let inner = radius(4., inner_apex, false)?;
    let a = g.sub(rho, outer)?;
    let b = g.sub(inner, rho)?;
    let walls = g.intersection(a, b)?;
    let h = g.constant(10.)?;
    let lo = g.neg(z)?;
    let hi = g.sub(z, h)?;
    let caps = g.intersection(lo, hi)?;
    let root = g.intersection(walls, caps)?;
    g.finish(root)
}

fn volume(m: &Mesh) -> Result<f64, MeshError> {
    let mut total = 0.;
    for tri in &m.triangles {
        let [[x, y, z], [a, b, c], [p, q, r]] = m.triangle(*tri)?;
        total += x * (b * r - c * q) + y * (c * p - a * r) + z * (a * q - b * p);
    }
    Ok(total / 6.)
}

#[test]
fn thin_bore_keeps_both_walls_at_shared_stations() -> Result<(), MeshError> {
    let inner = 4.99997;
    let graph = bore(inner, 11., 6.).map_err(MeshError::Field)?;
    let mut budget = Budget::unlimited();
    let p = preview(&graph, 0.01, 4096, &mut budget, &Stop::new())?;
    assert_eq!(p.stations, 3652);
    assert!(!p.pinched);
    let n = p.stations as usize;
    let m = &p.mesh;
    assert_eq!((m.vertices.len(), m.triangles.len()), (4 * n, 8 * n));
    for i in 0..n {
        let [x, y, z] = m.vertices[4 * i + 1];
        let [u, v, w] = m.vertices[4 * ((i + 1) % n) + 1];
        assert_eq!((z, w), (0., 0.));
        let r = hypot(x.midpoint(u), y.midpoint(v));
        assert!(r >= 5. - (5. - inner) / 16.);
        let [a, b, _] = m.vertices[4 * i];
        assert!((x * b - y * a).abs() < 1e-13);
        assert!((hypot(a, b) - inner).abs() < 1e-13);
    }
    let exact = std::f64::consts::PI * (5. - inner) * (5. + inner) * 10.;
    assert!((volume(m)? / exact - 1.).abs() < 1e-6);
    assert_eq!(
        budget.used(),
        graph.nodes.len() as u64 + 41 * u64::from(p.stations)
    );
    Ok(())
}

#[test]
fn tightest_rim_and_requested_sag_both_limit_spacing() -> Result<(), MeshError> {
    // Top radii 2 and 2.5. The upper wall is half the lower wall.
    let g = taper(20., 20.).map_err(MeshError::Field)?;
    let run = |s| preview(&g, s, 1000, &mut Budget::unlimited(), &Stop::new());
    let p = run(1.)?;
    assert!(!p.pinched);
    assert_eq!(p.stations, 20);
    let shells = p.mesh.shell_orientations(100_000)?;
    assert_eq!(shells.len(), 1);
    assert!(shells[0].outward);
    assert!(run(0.001)?.stations > p.stations);
    let g = taper(20., 25.).map_err(MeshError::Field)?;
    let q = preview(&g, 1., 1000, &mut Budget::unlimited(), &Stop::new())?;
    assert!(q.stations > p.stations);
    Ok(())
}

#[test]
fn common_apex_reports_contact_and_skips_the_zero_area_cap() -> Result<(), MeshError> {
    let g = taper(10., 10.).map_err(MeshError::Field)?;
    let p = preview(&g, 1., 1000, &mut Budget::unlimited(), &Stop::new())?;
    assert!(p.pinched);
    assert_eq!(p.mesh.triangles.len(), 4 * p.stations as usize);
    assert!(matches!(p.mesh.self_contact(100_000)?, Contact::Found(..)));
    let exact = std::f64::consts::PI * (25. - 16.) * 10. / 3.;
    assert!((volume(&p.mesh)? / exact - 1.).abs() < 0.02);
    Ok(())
}

#[test]
fn refuses_partial_bores_clipped_sides_and_crossing_profiles() -> Result<(), Error> {
    let mut not_round = bore(4., 11., 6.)?;
    // This agrees along the entire X axis, but its level sets are strips.
    for node in &mut not_round.nodes {
        if *node == Node::Y {
            *node = Node::Constant(0.);
        }
    }
    for graph in [
        not_round,
        bore(4., 8., 6.)?,
        bore(4., 11., 4.99)?,
        bore(5., 11., 6.)?,
        taper(10., 20.)?,
        taper(9., 9.)?,
    ] {
        assert!(matches!(
            preview(&graph, 1., 4096, &mut Budget::unlimited(), &Stop::new()),
            Err(MeshError::Field(Error::Unsupported))
        ));
    }
    Ok(())
}

#[test]
fn invalid_or_interrupted_calls_publish_nothing() -> Result<(), MeshError> {
    let mut graph = bore(4., 11., 6.).map_err(MeshError::Field)?;
    let stop = Stop::new();
    let mut b = Budget::unlimited();
    assert!(matches!(
        preview(&graph, f64::NAN, 100, &mut b, &stop),
        Err(MeshError::InvalidInput)
    ));
    assert!(matches!(
        preview(&graph, 1., 19, &mut b, &stop),
        Err(MeshError::Budget)
    ));
    assert!(matches!(
        preview(&graph, 1e-12, u32::MAX, &mut b, &stop),
        Err(MeshError::Budget)
    ));
    let mut budget = Budget::unlimited();
    let first = preview(&graph, 1., 100, &mut budget, &stop)?;
    let mut exact = Budget::new(budget.used());
    let second = preview(&graph, 1., 100, &mut exact, &stop)?;
    assert_eq!(first.mesh.vertices, second.mesh.vertices);
    assert_eq!(first.mesh.triangles, second.mesh.triangles);
    let mut short = Budget::new(budget.used() - 1);
    assert!(matches!(
        preview(&graph, 1., 100, &mut short, &stop),
        Err(MeshError::Field(Error::Limit))
    ));
    graph.root = Id::MAX;
    assert!(matches!(
        preview(&graph, 1., 100, &mut b, &stop),
        Err(MeshError::Field(Error::Invalid))
    ));
    stop.set();
    assert!(matches!(
        preview(&graph, 1., 100, &mut b, &stop),
        Err(MeshError::Field(Error::Cancelled))
    ));
    Ok(())
}
