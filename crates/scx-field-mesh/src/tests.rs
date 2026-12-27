// Written for solidcorex.
use super::*;
use scx_field::{BoxField, Interval, Sphere};

const SPACE: Aabb = Aabb {
    min: [-1.5; 3],
    max: [1.5; 3],
};
const DEFAULT: Settings = Settings {
    tolerance: 0.36,
    max_cells: 100_000,
};

fn closed(m: &Mesh) {
    let mut edges = BTreeMap::new();
    assert!(!m.triangles.is_empty());
    for &[a, b, c] in &m.triangles {
        for (s, t) in [(a, b), (b, c), (c, a)] {
            let e = edges.entry((s.min(t), s.max(t))).or_insert((0, 0));
            e.0 += 1;
            e.1 += if s < t { 1 } else { -1 };
        }
    }
    assert!(edges.values().all(|&e| e == (2, 0)));
}

#[test]
fn sphere_refines_and_faces_outward() -> Result<(), MeshError> {
    let f = Sphere {
        center: [0.; 3],
        radius: 1.,
    };
    let mut prev = f64::INFINITY;
    for tolerance in [0.36, 0.18] {
        let m = mesh(
            &f,
            SPACE,
            Settings {
                tolerance,
                ..DEFAULT
            },
        )?;
        assert!(m.is_closed_preview());
        let bound = m.surface_distance_bound(&f)?;
        closed(&m);
        assert!(m.unresolved.is_empty());
        let max = m
            .vertices
            .iter()
            .map(|p| (norm(*p) - 1.).abs())
            .fold(0., f64::max);
        eprintln!(
            "sphere bound={bound} tol={tolerance} triangles={} cells={} observed_max_vertex_error={max}",
            m.triangles.len(),
            m.visited_cells
        );
        assert!(bound >= max && bound < tolerance);
        assert!(max < prev && max < tolerance);
        prev = max;
        for t in &m.triangles {
            let [Some(p), Some(q), Some(r)] = t.map(|i| m.vertices.get(i as usize).copied()) else {
                return Err(MeshError::InvalidInput);
            };
            let [x, y, z] = sub(q, p);
            let [u, v, w] = sub(r, p);
            assert!(p[0] * (y * w - z * v) + p[1] * (z * u - x * w) + p[2] * (x * v - y * u) > 0.);
        }
    }
    Ok(())
}

#[test]
fn box_closes_with_sparse_octree() -> Result<(), MeshError> {
    let f = BoxField {
        center: [0.; 3],
        half: [0.8, 0.6, 0.4],
    };
    let m = mesh(&f, SPACE, DEFAULT)?;
    closed(&m);
    assert!(m.visited_cells < 4096);
    assert!(m.unresolved.is_empty());
    assert!(m.is_closed_preview());
    for i in 0..8 {
        let target = corner(
            i,
            Aabb {
                min: f.half.map(|x| -x),
                max: f.half,
            },
        );
        assert!(m.vertices.iter().any(|p| norm(sub(*p, target)) < 0.0001));
    }
    Ok(())
}

#[test]
fn a_leaf_with_two_shell_crossings_on_one_edge_stays_unresolved() -> Result<(), MeshError> {
    use scx_num::interval::Ivl;
    const BALL: Sphere = Sphere {
        center: [0.; 3],
        radius: 10.,
    };
    struct Shell(f64);
    impl Field for Shell {
        fn sample(&self, p: Vec3) -> Result<f64, Error> {
            Ok(self.0 * (BALL.sample(p)?.abs() - 0.05))
        }
        fn bounds(&self, b: Aabb) -> Result<Interval, Error> {
            let r = BALL.bounds(b)?;
            let v = Ivl::new(r.lo, r.hi);
            let range = Ivl::new(v.mig(), v.mag())
                .sub_ulp(Ivl::from(0.05))
                .mul_ulp(Ivl::from(self.0));
            Ok(Interval {
                lo: range.lo,
                hi: range.hi,
            })
        }
    }
    let cell = Aabb {
        min: [9.9, 0., 0.],
        max: [10.1, 0.2, 0.2],
    };
    let one_leaf = Settings {
        tolerance: 0.4,
        max_cells: 1,
    };
    for field in [Shell(1.), Shell(2.)] {
        // All eight corners are outside, but the positive X edge crosses
        // both sheets. Refining bounds alone cannot clear this leaf.
        for i in 0..8 {
            assert!(field.sample(corner(i, cell)).map_err(MeshError::Field)? > 0.);
        }
        assert!(field.sample([10., 0., 0.]).map_err(MeshError::Field)? < 0.);
        for extra in [0, 256] {
            let m = mesh_refined(&field, cell, one_leaf, extra)?;
            assert_eq!(m.unresolved, [cell]);
            assert!(!m.is_closed_preview());
        }
    }
    Ok(())
}

#[test]
fn thin_shell_and_budget() -> Result<(), MeshError> {
    struct Shell;
    impl Field for Shell {
        fn sample(&self, p: Vec3) -> Result<f64, Error> {
            Ok((norm(p) - 0.43).abs() - 0.004)
        }
        fn bounds(&self, _: Aabb) -> Result<Interval, Error> {
            Err(Error::Unknown)
        }
    }
    let m = mesh(
        &Shell,
        SPACE,
        Settings {
            tolerance: 3.,
            ..DEFAULT
        },
    )?;
    assert_eq!(m.unresolved.len(), 8);
    assert!(m.triangles.is_empty());
    assert!(matches!(
        mesh(
            &Shell,
            SPACE,
            Settings {
                max_cells: 10,
                ..DEFAULT
            }
        ),
        Err(MeshError::Budget)
    ));
    Ok(())
}

#[test]
fn bow_tie_and_damaged_previews_are_rejected() {
    let mut m = Mesh {
        vertices: vec![[0.; 3], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.]],
        triangles: vec![[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]],
        ..Mesh::default()
    };
    assert!(m.is_closed_preview());
    m.vertices
        .extend([[-1., 0., 0.], [0., -1., 0.], [0., 0., -1.]]);
    m.triangles
        .extend([[0, 4, 5], [0, 6, 4], [0, 5, 6], [4, 6, 5]]);
    closed(&m);
    assert!(!m.is_closed_preview());
    m.triangles.push([0, 1, u32::MAX]);
    assert!(!m.is_closed_preview());
}

#[test]
fn exactly_collinear_faces_with_nonzero_rounded_normals_are_rejected() {
    // All four points lie exactly on y = 3x. Rounding the edge differences
    // and products gives a nonzero cross product on every face.
    let e = f64::EPSILON;
    let m = Mesh {
        vertices: [-1. - 6. * e, -1. + 6. * e, 1. - 8. * e, 1. - 4. * e]
            .map(|x| [x, 3. * x, 0.])
            .to_vec(),
        triangles: vec![[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]],
        ..Mesh::default()
    };
    closed(&m);
    assert!(!m.is_closed_preview());
}

#[test]
fn distance_bound_includes_triangle_interior() -> Result<(), MeshError> {
    let m = Mesh {
        vertices: vec![[1., 0., 0.], [-1., 0., 0.], [0., 1., 0.]],
        triangles: vec![[0, 1, 2]],
        ..Mesh::default()
    };
    let f = Sphere {
        center: [0.; 3],
        radius: 1.,
    };
    assert!(m.surface_distance_bound(&f)? >= 1.);
    assert!(!m.is_closed_preview());
    Ok(())
}

#[test]
fn clipped_and_invalid_providers_fail_closed() {
    struct Broken;
    impl Field for Broken {
        fn sample(&self, _: Vec3) -> Result<f64, Error> {
            Err(Error::Unknown)
        }
        fn bounds(&self, _: Aabb) -> Result<Interval, Error> {
            Ok(Interval {
                lo: f64::INFINITY,
                hi: f64::INFINITY,
            })
        }
    }
    assert!(matches!(
        mesh(&Broken, SPACE, DEFAULT),
        Err(MeshError::InvalidInput)
    ));
    let clipped = Sphere {
        center: [1., 0., 0.],
        radius: 1.,
    };
    assert!(matches!(
        mesh(&clipped, SPACE, DEFAULT),
        Err(MeshError::IncompleteEdge)
    ));
}

#[test]
fn off_center_sphere_refinement_is_deterministic() -> Result<(), MeshError> {
    let f = Sphere {
        center: [0.11, -0.23, 0.34],
        radius: 0.73,
    };
    let a = mesh(&f, SPACE, DEFAULT)?;
    let b = mesh(&f, SPACE, DEFAULT)?;
    assert_eq!(a.vertices, b.vertices);
    assert_eq!(a.triangles, b.triangles);
    closed(&a);
    Ok(())
}

#[test]
fn refining_a_shell_recovers_both_sheets() -> Result<(), MeshError> {
    struct Hollow {
        outer: Sphere,
        inner: Sphere,
    }
    impl Field for Hollow {
        fn sample(&self, p: Vec3) -> Result<f64, Error> {
            Ok(self.outer.sample(p)?.max(-self.inner.sample(p)?))
        }
        fn bounds(&self, b: Aabb) -> Result<Interval, Error> {
            let a = self.outer.bounds(b)?;
            let i = self.inner.bounds(b)?;
            Ok(Interval {
                lo: a.lo.max(-i.hi),
                hi: a.hi.max(-i.lo),
            })
        }
    }
    let f = Hollow {
        outer: Sphere {
            center: [0.; 3],
            radius: 0.81,
        },
        inner: Sphere {
            center: [0.; 3],
            radius: 0.61,
        },
    };
    let coarse = mesh(
        &f,
        SPACE,
        Settings {
            tolerance: 3.,
            ..DEFAULT
        },
    )?;
    assert!(!coarse.unresolved.is_empty());
    assert!(!coarse.is_closed_preview());
    let fine = mesh(
        &f,
        SPACE,
        Settings {
            tolerance: 0.18,
            ..DEFAULT
        },
    )?;
    assert!(fine.is_closed_preview());
    let mut sheets = [0usize; 2];
    for &t in &fine.triangles {
        let [Some(p), Some(q), Some(r)] = t.map(|i| fine.vertices.get(i as usize).copied()) else {
            return Err(MeshError::InvalidInput);
        };
        let outer = norm(p) > 0.71;
        assert_eq!(norm(q) > 0.71, outer);
        assert_eq!(norm(r) > 0.71, outer);
        let [x, y, z] = sub(q, p);
        let [u, v, w] = sub(r, p);
        let orientation = p[0] * (y * w - z * v) + p[1] * (z * u - x * w) + p[2] * (x * v - y * u);
        if outer {
            assert!(orientation > 0.);
            sheets[0] += 1;
        } else {
            assert!(orientation < 0.);
            sheets[1] += 1;
        }
    }
    assert!(sheets.into_iter().all(|count| count > 0));
    assert!(matches!(
        fine.surface_distance_bound(&f),
        Err(MeshError::Field(Error::Unsupported))
    ));
    Ok(())
}

#[test]
fn two_way_sphere_coverage() -> Result<(), MeshError> {
    let f = Sphere {
        center: [0.; 3],
        radius: 1.,
    };
    let m = mesh_with_bounds(&f, SPACE, DEFAULT)?;
    assert_eq!(m.domain(), SPACE);
    assert!(m.mesh().is_closed_preview());
    assert!(m.mesh_to_surface_bound() < DEFAULT.tolerance);
    let diagonal = 3.0_f64.sqrt() * 3. / 16.;
    assert!(m.surface_to_mesh_bound() >= diagonal);
    assert!(m.surface_to_mesh_bound() < DEFAULT.tolerance);
    let mut edited = m.into_mesh();
    edited.vertices.push([0.; 3]);
    assert!(!edited.is_closed_preview());
    Ok(())
}

#[test]
fn hidden_surface_has_no_coverage_evidence() {
    let f = Sphere {
        center: [0.; 3],
        radius: 1.,
    };
    assert!(matches!(
        mesh_with_bounds(
            &f,
            SPACE,
            Settings {
                tolerance: 6.,
                ..DEFAULT
            }
        ),
        Err(MeshError::Field(Error::Unknown))
    ));
}

#[test]
fn diagonal_avoids_squared_overflow_and_underflow() -> Result<(), MeshError> {
    for s in [1e-240, 1e240] {
        let d = bounded::diagonal(Aabb {
            min: [0.; 3],
            max: [3. * s, 4. * s, 0.],
        })?;
        assert!(d >= 5. * s && d < 5.001 * s);
    }
    Ok(())
}

#[test]
fn interval_refinement_only_discards_proven_empty_leaves() -> Result<(), MeshError> {
    struct Loose(Sphere);
    impl Field for Loose {
        fn sample(&self, p: Vec3) -> Result<f64, Error> {
            self.0.sample(p)
        }
        fn bounds(&self, b: Aabb) -> Result<Interval, Error> {
            if b.max[0] - b.min[0] > 2. {
                Ok(Interval { lo: -5., hi: 5. })
            } else {
                self.0.bounds(b)
            }
        }
    }
    let settings = Settings {
        tolerance: 6.,
        max_cells: 1,
    };
    let outside = Loose(Sphere {
        center: [3.; 3],
        radius: 0.1,
    });
    let hidden = Loose(Sphere {
        center: [0.; 3],
        radius: 0.1,
    });
    assert_eq!(
        mesh_refined(&outside, SPACE, settings, 1)?.unresolved.len(),
        1
    );
    assert!(
        mesh_refined(&outside, SPACE, settings, 2)?
            .unresolved
            .is_empty()
    );
    assert_eq!(
        mesh_refined(&hidden, SPACE, settings, 500)?
            .unresolved
            .len(),
        1
    );
    Ok(())
}
