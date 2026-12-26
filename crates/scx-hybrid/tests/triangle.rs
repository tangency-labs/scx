// Written for solidcorex. Apache-2.0.
//! Analytic controls for a revisioned, metered triangle field.
use scx_brep::Document;
use scx_field::{Aabb, Error, Field, Vec3};
use scx_hybrid::{NativeSolid, Registry, Solid, triangle::TriangleSolid};
use scx_mesh::{TriMesh, Weld, stl::Facets, weld};
use scx_num::{
    budget::{Budget, Stop},
    interval::Ivl,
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

fn subdivided(mut tris: Vec<[Point3; 3]>, levels: usize) -> Result<TriMesh, Error> {
    for _ in 0..levels {
        tris = tris
            .into_iter()
            .flat_map(|[a, b, c]| {
                let (u, v, w) = (a.midpoint(b), b.midpoint(c), c.midpoint(a));
                [[a, u, w], [u, b, v], [w, v, c], [u, v, w]]
            })
            .collect();
    }
    mesh(&tris)
}

#[test]
fn indexed_field_keeps_distant_crossings_and_charges_the_walk() -> Result<(), Error> {
    let cube = subdivided(soup(1.), 3)?;
    let solid = TriangleSolid::metered_only(&cube, 1_000_000, 1e-10)?;
    let stop = Stop::new();
    let mut work = Budget::unlimited();
    // The parity hit at x = 1 is well beyond the nearest face at x = 0.
    let p = [0.03125, 0.5, 0.5];
    let inside = solid.signed_distance_with(p, &mut work, &stop)?;
    assert!((inside + p[0]).abs() < 1e-12);
    let used = work.used();
    assert!(used < cube.triangles().len() as u64 / 2);
    let mut short = Budget::new(used - 1);
    assert_eq!(
        solid.signed_distance_with(p, &mut short, &stop),
        Err(Error::Limit)
    );
    assert_eq!(short.used(), used);
    let mut exact = Budget::new(used);
    assert_eq!(solid.signed_distance_with(p, &mut exact, &stop), Ok(inside));
    assert_eq!(exact.used(), used);
    assert_eq!(
        solid.normal_with([0.5; 3], &mut work, &stop),
        Err(Error::Unknown)
    );
    let normal = solid.normal_with([0.01, 0.4, 0.61], &mut work, &stop)?;
    assert!((normal[0] + 1.).abs() < 1e-12);
    let h = 1. / 64.;
    let cell = |r| Aabb {
        min: [h, 0.5 - r, 0.5 - r],
        max: [2. * h, 0.5 + r, 0.5 + r],
    };
    // The enclosing ball touches x = 0 even though the box is inside.
    let wide = solid.distance_range_with(cell(h), &mut work, &stop)?;
    assert!(wide.lo <= -2. * h && wide.hi >= 0.);
    let narrow = solid.distance_range_with(cell(h / 2.), &mut work, &stop)?;
    assert!(narrow.lo <= -2. * h && narrow.hi >= -h && narrow.hi < 0.);
    let before = work.used();
    stop.set();
    assert_eq!(
        solid.signed_distance_with(p, &mut work, &stop),
        Err(Error::Cancelled)
    );
    assert_eq!(work.used(), before);
    Ok(())
}

#[test]
fn indexed_samples_agree_with_scan_and_analytic_cube() -> Result<(), Error> {
    let cube = subdivided(soup(1.), 3)?;
    let index = scx_mesh::ShellIndex::new(cube.clone()).map_err(|_| Error::Invalid)?;
    let stop = Stop::new();
    let mut direct = Budget::unlimited();
    let mut fast = Budget::unlimited();
    let axis = [-0.25, 0., 0.03125, 0.5, 0.9375, 1., 1.25];
    for x in axis {
        for y in axis {
            for z in axis {
                let p = Point3::new(x, y, z);
                let scan = cube
                    .sample_shell(p, &mut direct, &stop)
                    .map_err(|_| Error::Defect)?
                    .ok_or(Error::Unknown)?;
                let hit = index
                    .sample_shell(p, &mut fast, &stop)
                    .map_err(|_| Error::Defect)?
                    .ok_or(Error::Unknown)?;
                let q = [x, y, z].map(|v| (v - 0.5).abs() - 0.5);
                let outside = q.map(|v| v.max(0.) * v.max(0.)).iter().sum::<f64>().sqrt();
                let d = outside + q.into_iter().fold(f64::NEG_INFINITY, f64::max).min(0.);
                assert!(hit.signed.lo <= d && d <= hit.signed.hi, "{p:?}: {hit:?}");
                assert_eq!(hit, scan, "{p:?}");
            }
        }
    }
    eprintln!(
        "{} faces, 343 samples, scan {} units, index {} units",
        cube.triangles().len(),
        direct.used(),
        fast.used()
    );
    assert!(fast.used() < direct.used() / 2);
    Ok(())
}

#[test]
fn a_translated_concavity_preserves_crossings_and_ties() -> Result<(), Error> {
    let offset = scx_num::fmath::powi(2., 40);
    let shift = |p: Point3| Point3::from_array(p.to_array().map(|x| x + offset));
    let tris = soup(0.5).into_iter().map(|t| t.map(shift)).collect();
    let mesh = subdivided(tris, 2)?;
    let index = scx_mesh::ShellIndex::new(mesh.clone()).map_err(|_| Error::Invalid)?;
    let stop = Stop::new();
    let mut work = Budget::unlimited();
    for x in [-0.125, 0.25, 0.5, 0.75, 1., 1.25] {
        for y in [0., 0.125, 0.5, 0.875, 1.] {
            for z in [0., 0.375, 0.5, 0.625, 1.] {
                let p = shift(Point3::new(x, y, z));
                let expected = mesh
                    .sample_shell(p, &mut work, &stop)
                    .map_err(|_| Error::Defect)?;
                let got = index
                    .sample_shell(p, &mut work, &stop)
                    .map_err(|_| Error::Defect)?;
                assert!(got.is_some());
                assert_eq!(expected, got, "{p:?}");
            }
        }
    }
    Ok(())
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

/// The index against the scan at grid points, whose rays run through corners and edges and
/// which are equally near to several faces, close to the origin and far from it.
#[test]
fn the_index_answers_as_the_scan_far_out_and_at_ties() -> Result<(), Error> {
    let stop = Stop::new();
    let mut work = Budget::unlimited();
    let (mut inside, mut on, mut normals) = (0, 0, 0);
    for at in [0., 1e5, 1_099_511_627_776.] {
        let moved: Vec<_> = soup(0.5)
            .into_iter()
            .map(|t| t.map(|p| Point3::new(p.x + at, p.y - at, p.z + at)))
            .collect();
        let cube = subdivided(moved, 2)?;
        let index = scx_mesh::ShellIndex::new(cube.clone()).map_err(|_| Error::Defect)?;
        for code in 0..11 * 11 * 11 {
            let [x, y, z] =
                [code % 11, code / 11 % 11, code / 121].map(|k| f64::from(k) / 8. - 0.125);
            let p = Point3::new(x + at, y - at, z + at);
            let mut ask = |indexed: bool| {
                if indexed {
                    index.sample_shell(p, &mut work, &stop)
                } else {
                    cube.sample_shell(p, &mut work, &stop)
                }
                .map_err(|_| Error::Defect)?
                .ok_or(Error::Unknown)
            };
            let (fast, all) = (ask(true)?, ask(false)?);
            let ends = |s: Ivl| (s.mig(), s.mag());
            let ((lo, hi), (all_lo, all_hi)) = (ends(fast.signed), ends(all.signed));
            assert_eq!(hi, all_hi, "{p:?}");
            assert!(all_lo <= lo, "{p:?}");
            assert_eq!(fast.signed.lo < 0., all.signed.lo < 0., "{p:?}");
            assert_eq!(fast.signed.hi > 0., all.signed.hi > 0., "{p:?}");
            if all.normal.is_some() {
                assert_eq!(fast.normal, all.normal, "{p:?}");
                normals += 1;
            }
            inside += i32::from(all.signed.hi < 0.);
            on += i32::from(hi == 0.);
        }
    }
    assert!(inside > 0 && on > 0 && normals > 0);
    Ok(())
}

/// Where a face's distance overflows the scan refuses, and so must the index.
#[test]
fn the_index_refuses_an_overflow_as_the_scan_does() -> Result<(), Error> {
    let big: Vec<_> = soup(1.)
        .into_iter()
        .map(|t| t.map(|p| Point3::new(p.x * 1e160, p.y * 1e160, p.z * 1e160)))
        .collect();
    let huge = subdivided(big, 2)?;
    let small = subdivided(soup(1.), 2)?;
    let stop = Stop::new();
    let mut work = Budget::unlimited();
    for (mesh, p) in [
        (&huge, Point3::new(-1., 0.3e160, 0.3e160)),
        (&small, Point3::new(-1e160, 0.3, 0.3)),
    ] {
        let index = scx_mesh::ShellIndex::new(mesh.clone()).map_err(|_| Error::Defect)?;
        let all = mesh.sample_shell(p, &mut work, &stop);
        assert!(matches!(all, Ok(None)), "{p:?}");
        let fast = index.sample_shell(p, &mut work, &stop);
        assert!(matches!(fast, Ok(None)), "{p:?}");
    }
    Ok(())
}
