// Written for solidcorex. Apache-2.0.
//! Analytic controls for a revisioned, metered triangle field.
use scx_brep::Document;
use scx_field::{Aabb, Error, Field, Vec3};
use scx_hybrid::{NativeSolid, Registry, Solid, triangle::TriangleSolid};
use scx_mesh::{TriMesh, Weld, stl::Facets, weld};
use scx_num::{
    budget::{Budget, Stop},
    units::{Length, Resolution},
    vector3d::Point3,
};

fn soup(x: f64) -> Vec<[Point3; 3]> {
    // Unit cube. The +X side has a shared vertex at its centre.
    // Set x < 1 for a concave dimple, x < 0 for a crossing.
    let [a, b, c, d, e, f, g, h] = [
        [0., 0., 0.],
        [1., 0., 0.],
        [1., 1., 0.],
        [0., 1., 0.],
        [0., 0., 1.],
        [1., 0., 1.],
        [1., 1., 1.],
        [0., 1., 1.],
    ]
    .map(Point3::from_array);
    let i = Point3::new(x, 0.5, 0.5);
    vec![
        [a, c, b],
        [a, d, c],
        [e, f, g],
        [e, g, h],
        [a, b, f],
        [a, f, e],
        [d, g, c],
        [d, h, g],
        [a, e, h],
        [a, h, d],
        [b, c, i],
        [c, g, i],
        [g, f, i],
        [f, b, i],
    ]
}

fn doc() -> Document {
    Document::with_resolution(Resolution::DEFAULT)
}

fn mesh(tris: &[[Point3; 3]]) -> Result<TriMesh, Error> {
    weld(tris, Weld::Exact, &doc()).map_err(|_| Error::Invalid)
}

fn shape(x: f64) -> Result<TriangleSolid, Error> {
    TriangleSolid::metered_only(&mesh(&soup(x))?, 1000, 1e-10)
}

fn check(s: &TriangleSolid, p: Vec3, expected: f64) -> Result<(), Error> {
    let mut budget = Budget::new(28);
    let stop = Stop::new();
    let got = s.signed_distance_with(p, &mut budget, &stop)?;
    assert!(
        (got - expected).abs() < 1e-12,
        "{p:?} got {got}, expected {expected}"
    );
    let range = s.distance_range_with(Aabb { min: p, max: p }, &mut budget, &stop)?;
    assert!(
        range.lo <= expected && expected <= range.hi,
        "{range:?} at {p:?}"
    );
    Ok(())
}

#[test]
fn exact_shell_and_symbolic_ray_ties() -> Result<(), Error> {
    let cube = shape(1.)?;
    for (p, expected) in [
        ([0.5, 0.5, 0.5], -0.5),     // Ray hits a shared vertex.
        ([0.25, 0.25, 0.25], -0.25), // Ray hits a shared edge.
        ([-1., 0.5, 0.5], 1.),
        ([2., 1., 1.], 1.),
        ([2., 2., 0.5], 2_f64.sqrt()),
        ([2., 2., 2.], 3_f64.sqrt()),
        ([1., 0.25, 0.5], 0.),
        ([0., 0., 0.], 0.),
        ([0.5, 0., 1.], 0.),
        ([0.25, 0., 0.25], 0.),
        ([-0.5, 0., 0.25], 0.5),
        ([-0.5, 1., 1.], 0.5),
    ] {
        check(&cube, p, expected)?;
    }
    let dent = shape(0.5)?;
    check(&dent, [0.75, 0.5, 0.5], 0.25 / 2_f64.sqrt())?;
    check(&dent, [0.25, 0.5, 0.5], -0.25)?;
    check(&dent, [0.5, 0.5, 0.5], 0.)?;
    Ok(())
}

#[test]
fn oblique_plane_at_large_translation() -> Result<(), Error> {
    for origin in [0., scx_num::fmath::powi(2., 40)] {
        let shift = |p: Vec3| p.map(|v| v + origin);
        let [a, b, c, d] = [[0.; 3], [3., 0., 0.], [0., 3., 0.], [0., 0., 3.]]
            .map(|p| Point3::from_array(shift(p)));
        let tetra = mesh(&[[a, c, b], [a, b, d], [a, d, c], [b, c, d]])?;
        let s = TriangleSolid::metered_only(&tetra, 100, 1e-10)?;
        check(&s, shift([1.; 3]), 0.)?;
        check(&s, shift([1.5; 3]), 3_f64.sqrt() / 2.)?;
        check(&s, shift([0.75; 3]), -3_f64.sqrt() / 4.)?;
        let n = s.normal_with(shift([1.5; 3]), &mut Budget::new(4), &Stop::new())?;
        assert!(n.iter().all(|v| (v - 1. / 3_f64.sqrt()).abs() < 1e-12));
    }
    Ok(())
}

#[test]
fn through_hole_counts_all_crossings() -> Result<(), Error> {
    // Square annulus extruded from z=0 to 2. A ray from the hole crosses
    // two faces, and a ray from the opposite wall crosses three.
    let mut tris = Vec::new();
    let mut quad = |a, b, c, d| tris.extend([[a, b, c], [a, c, d]]);
    let ring = |x, y| {
        [
            Point3::new(2. * x, 2. * y, 0.),
            Point3::new(2. * x, 2. * y, 2.),
            Point3::new(x, y, 0.),
            Point3::new(x, y, 2.),
        ]
    };
    let mut start = ring(-1., -1.);
    for (x, y) in [(1., -1.), (1., 1.), (-1., 1.), (-1., -1.)] {
        let end = ring(x, y);
        let [a, b, c, d] = start;
        let [e, f, g, h] = end;
        quad(a, e, f, b);
        quad(c, d, h, g);
        quad(b, f, h, d);
        quad(a, c, g, e);
        start = end;
    }
    let annulus = TriangleSolid::metered_only(&mesh(&tris)?, 1000, 1e-10)?;
    let mut budget = Budget::new(128);
    for (x, y, expected) in [
        (0., 0., 1.),
        (-1.5, 0., -0.5),
        (-1.5, 1., -0.5),
        (0., 1., 0.),
    ] {
        let d = annulus.signed_distance_with([x, y, 1.], &mut budget, &Stop::new())?;
        assert!((d - expected).abs() < 1e-12);
    }
    Ok(())
}

#[test]
fn distances_and_enclosures_match_analytic_box() -> Result<(), Error> {
    let cube = shape(1.)?;
    let mut budget = Budget::new(100_000);
    let stop = Stop::new();
    let cell = Aabb {
        min: [-0.25, -0.25, -0.25],
        max: [1.25, 1.25, 1.25],
    };
    let bounds = cube.distance_range_with(cell, &mut budget, &stop)?;
    for x in -1..=5 {
        for y in -1..=5 {
            for z in -1..=5 {
                let p = [x, y, z].map(|i| f64::from(i) / 4.);
                let q = p.map(|v| (v - 0.5).abs() - 0.5);
                let outside = q.map(|v| v.max(0.) * v.max(0.)).iter().sum::<f64>().sqrt();
                let expected = outside + q.into_iter().fold(f64::NEG_INFINITY, f64::max).min(0.);
                check(&cube, p, expected)?;
                assert!(bounds.lo <= expected && expected <= bounds.hi);
            }
        }
    }
    let n = cube.normal_with([1.5, 0.5, 0.125], &mut budget, &stop)?;
    assert!((n[0] - 1.).abs() < 1e-12);
    assert_eq!(
        cube.normal_with([0.5; 3], &mut budget, &stop),
        Err(Error::Unknown)
    );
    Ok(())
}

#[test]
fn no_distance_from_bad_or_unresolved_input() -> Result<(), Error> {
    let mut tris = soup(1.);
    let rounded = Facets {
        facets: tris.clone(),
        accuracy: Length::from_mm(1e-6),
    }
    .weld(Weld::Exact, &doc())
    .map_err(|_| Error::Invalid)?;
    assert!(matches!(
        TriangleSolid::metered_only(&rounded, 1000, 1e-8),
        Err(Error::Unsupported)
    ));
    assert!(matches!(
        TriangleSolid::metered_only(&mesh(&tris)?, 0, 1e-8),
        Err(Error::Unknown)
    ));
    assert!(matches!(
        TriangleSolid::metered_only(&mesh(&tris)?, 1000, f64::NAN),
        Err(Error::Invalid)
    ));
    assert!(matches!(shape(-0.5), Err(Error::Unknown)));
    for t in &mut tris {
        t.swap(0, 1);
    }
    assert!(matches!(
        TriangleSolid::metered_only(&mesh(&tris)?, 1000, 1e-8),
        Err(Error::Unsupported)
    ));
    tris.pop();
    assert!(matches!(
        TriangleSolid::metered_only(&mesh(&tris)?, 1000, 1e-8),
        Err(Error::Unsupported)
    ));
    Ok(())
}

#[test]
fn binding_clearance_and_revisions() -> Result<(), Error> {
    let mut registry = Registry::new();
    let stock = registry.insert_triangles(17, 4, shape(1.)?)?;
    let saved = Solid::reopen(&stock.graph().to_bytes()?)?;
    let p = [0.75, 0.5, 0.5];
    let mut budget = Budget::new(500);
    let stop = Stop::new();
    let plan = saved.bind(&registry)?;
    assert_eq!(plan.sample(p), Err(Error::Refused));
    assert!(plan.sample_with(p, &mut budget, &stop)? < 0.);
    assert_eq!(
        registry.inside_keepout_with(17, 4, [1., 0.5, 0.5], &mut budget, &stop),
        Err(Error::Unknown)
    );
    registry.insert_triangles(17, 5, shape(0.5)?)?;
    assert!(matches!(saved.bind(&registry), Err(Error::Missing)));
    let updated = saved.rebind(&registry, 17, 4, 5)?;
    assert!(
        updated
            .bind(&registry)?
            .sample_with(p, &mut budget, &stop)?
            > 0.
    );
    assert!(matches!(
        registry.insert_triangles(17, 5, shape(1.)?),
        Err(Error::Invalid)
    ));
    registry.insert(19, 1, shape(1.)?, 0.125)?;
    assert_eq!(
        registry.inside_keepout_with(19, 1, [1.125, 0.5, 0.5], &mut budget, &stop),
        Err(Error::Unknown)
    );
    assert!(registry.inside_keepout_with(19, 1, [1.1, 0.5, 0.5], &mut budget, &stop)?);
    assert!(!registry.inside_keepout_with(19, 1, [1.2, 0.5, 0.5], &mut budget, &stop)?);
    Ok(())
}

#[test]
fn queries_share_one_budget_and_refuse_ambiguous_answers() -> Result<(), Error> {
    let p = [2., 0.5, 0.5];
    let cell = Aabb { min: p, max: p };
    let s = shape(1.)?;
    let mut budget = Budget::new(13);
    let stop = Stop::new();
    assert_eq!(s.signed_distance(p), Err(Error::Refused));
    assert_eq!(s.distance_range(cell), Err(Error::Refused));
    assert_eq!(s.normal(p), Err(Error::Refused));
    assert_eq!(
        s.signed_distance_with(p, &mut budget, &stop),
        Err(Error::Limit)
    );
    assert_eq!(budget.used(), 14);
    let mut budget = Budget::new(100);
    let strict = TriangleSolid::metered_only(&mesh(&soup(1.))?, 1000, 1e-30)?;
    assert_eq!(
        strict.signed_distance_with(p, &mut budget, &stop),
        Err(Error::Unknown)
    );
    let d = strict.distance_range_with(cell, &mut budget, &stop)?;
    assert!(d.lo <= 1. && d.hi >= 1.);
    assert_eq!(
        s.signed_distance_with([f64::NAN; 3], &mut budget, &stop),
        Err(Error::Invalid)
    );
    stop.set();
    let start = budget.used();
    assert_eq!(
        s.signed_distance_with(p, &mut budget, &stop),
        Err(Error::Cancelled)
    );
    assert_eq!(s.normal_with(p, &mut budget, &stop), Err(Error::Cancelled));
    assert_eq!(
        s.distance_range_with(cell, &mut budget, &stop),
        Err(Error::Cancelled)
    );
    assert_eq!(budget.used(), start);
    Ok(())
}
