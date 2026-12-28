// Written for solidcorex.
use super::*;
use scx_num::budget::{Budget, Stop};

const DOMAIN: Aabb = Aabb {
    min: [-1.; 3],
    max: [3.; 3],
};
const UNIT: Aabb = Aabb {
    min: [0.; 3],
    max: [1.; 3],
};
const SETTINGS: Settings = Settings {
    tolerance: 1.75,
    max_cells: 73,
};

// One ball about each selected corner. At unit spacing the two radii
// below have identical vertex signs, but opposite signs at saddle centers.
struct Balls {
    mask: u8,
    radius: f64,
}

impl Field for Balls {
    fn sample(&self, p: Vec3) -> Result<f64, Error> {
        Ok((0..8)
            .filter(|i| self.mask & (1 << i) != 0)
            .map(|i| norm(sub(p, corner(i, UNIT))) - self.radius)
            .fold(f64::INFINITY, f64::min))
    }
    fn sample_with(&self, p: Vec3, budget: &mut Budget, stop: &Stop) -> Result<f64, Error> {
        stop.check().map_err(|_| Error::Cancelled)?;
        budget.charge(1).map_err(|_| Error::Limit)?;
        self.sample(p)
    }
}

// Audit the triangle complex in isolation. A correct link is necessary,
// but says nothing about unresolved features of the original field.
fn check_links(mesh: Mesh) {
    let complex = Mesh {
        vertices: mesh.vertices,
        triangles: mesh.triangles,
        ..Mesh::default()
    };
    assert!(complex.is_closed_preview());
}

#[test]
fn separate_cycles_and_two_arcs_on_the_same_face() -> Result<(), MeshError> {
    for (radius, triangles) in [(0.375, 24), (0.8, 28)] {
        let balls = Balls {
            mask: 0b1001,
            radius,
        };
        let m = mesh(&balls, DOMAIN, SETTINGS)?;
        assert_eq!(m.vertices.len(), 16);
        assert_eq!(m.triangles.len(), triangles);
        assert!(
            m.unresolved
                .iter()
                .any(|b| b.min == UNIT.min && b.max == UNIT.max)
        );
        assert!(!m.is_closed_preview());
        if radius < 0.5 {
            // The two disjoint fans must not share a vertex or bridge the gap.
            for &tri in &m.triangles {
                let [a, b, c] = m.triangle(tri)?;
                let first = |p: Vec3| p[0] + p[1] < 1.;
                assert!(first(a) == first(b) && first(a) == first(c));
            }
        } else {
            let arc_points: Vec<_> = m.vertices.iter().filter(|p| p[2] == 0.).collect();
            assert_eq!(arc_points.len(), 2);
            for &p in arc_points {
                assert!(balls.sample(p).map_err(MeshError::Field)?.abs() < 1.0e-6);
            }
        }
        check_links(m);
    }
    Ok(())
}

#[test]
fn corner_masks_have_cyclic_links() -> Result<(), MeshError> {
    for mask in 1..=u8::MAX {
        for radius in [0.375, 0.8] {
            let m = mesh(&Balls { mask, radius }, DOMAIN, SETTINGS)?;
            check_links(m);
        }
    }
    Ok(())
}

#[test]
fn shared_arc_limit_and_determinism() -> Result<(), MeshError> {
    let balls = Balls {
        mask: 9,
        radius: 0.8,
    };
    let stop = Stop::new();
    let mut budget = Budget::unlimited();
    let m = mesh_with_budget(&balls, DOMAIN, SETTINGS, &mut budget, &stop)?;
    let reference = mesh(&balls, DOMAIN, SETTINGS)?;
    assert_eq!(m.vertices, reference.vertices);
    assert_eq!(m.triangles, reference.triangles);
    // 12 rings assemble after the last arc. Exhaust the budget while
    // bisecting its crossing, not on a lattice edge.
    let mut short = Budget::new(budget.used() - 13);
    assert!(matches!(
        mesh_with_budget(&balls, DOMAIN, SETTINGS, &mut short, &stop),
        Err(MeshError::Field(Error::Limit))
    ));
    Ok(())
}

#[test]
fn disjoint_sphere_fans_stay_apart_with_gradients() -> Result<(), MeshError> {
    use crate::embedding::Contact;
    use scx_field::Sphere;

    struct Pair(Sphere, Sphere);
    impl Field for Pair {
        fn sample(&self, p: Vec3) -> Result<f64, Error> {
            Ok(self.0.sample(p)?.min(self.1.sample(p)?))
        }

        fn gradient(&self, p: Vec3) -> Result<Vec3, Error> {
            let a = self.0.sample(p)?;
            let b = self.1.sample(p)?;
            if a == b {
                return Err(Error::Unknown);
            }
            if a < b {
                self.0.gradient(p)
            } else {
                self.1.gradient(p)
            }
        }
    }

    // The nearest tangent planes can meet beyond the saddle even
    // though the two spheres are separated by more than 0.2 mm.
    for radius in [0.57, 0.6] {
        for center in [[1., 1., 0.], [0., 1., 1.], [1., 0., 1.]] {
            let pair = Pair(
                Sphere {
                    center: [0.; 3],
                    radius: 0.6,
                },
                Sphere { center, radius },
            );
            let m = mesh(&pair, DOMAIN, SETTINGS)?;
            assert_eq!((m.vertices.len(), m.triangles.len()), (16, 24));
            assert!(!m.unresolved.is_empty());
            assert!(!m.is_closed_preview());
            assert_eq!(m.self_contact(1000)?, Contact::Unresolved);
            let complex = Mesh {
                vertices: m.vertices,
                triangles: m.triangles,
                ..Mesh::default()
            };
            assert!(complex.is_closed_preview());
            assert_eq!(complex.self_contact(1000)?, Contact::Clear);
        }
    }
    Ok(())
}

// Both sheets of a wall 0.1 thick run to a crease side by side. The first
// fit is nearer to the second centroid, but nothing is crossed.
#[test]
fn fits_in_order_are_not_reversed_by_a_closer_centroid() {
    let centers = [[0.; 3], [0.1, 0., 0.]];
    let fits = [[0.06, 0.5, 0.], [0.16, 0.5, 0.]];
    assert_ne!(separate_fit(fits[0], centers[0], &centers, 0), fits[0]);
    assert!(!reversed(&fits, &centers, 0) && !reversed(&fits, &centers, 1));
    let crossed = [[0.16, 0.5, 0.], [0.06, 0.5, 0.]];
    assert!(reversed(&crossed, &centers, 0) && reversed(&crossed, &centers, 1));
    // One cycle has nothing to be crossed with.
    assert!(!reversed(&fits[..1], &centers[..1], 0));
}

#[test]
fn a_tie_in_projection_counts_as_reversed() {
    let centers = [[0.; 3], [1., 0., 0.]];
    let fits = [[0.5, 0.5, 0.], [0.5, 0.25, 0.]];
    assert!(reversed(&fits, &centers, 0) && reversed(&fits, &centers, 1));
}

// The first fit is reversed against the second cycle only, and closer to
// the centroid of the third only. It moves halfway.
#[test]
fn the_two_tests_can_be_met_by_different_neighbours() {
    let centers = [[0.; 3], [1., 0., 0.], [0., 1., 0.]];
    let fits = [[0.25, 0.75, 0.], [0.2, 0., 0.], [0., 0.9, 0.]];
    assert!(reversed(&fits[..2], &centers[..2], 0));
    assert!(!reversed(&[fits[0], fits[2]], &[centers[0], centers[2]], 0));
    let own = norm(sub(fits[0], centers[0]));
    assert!(own < norm(sub(fits[0], centers[1])));
    assert!(own > norm(sub(fits[0], centers[2])));
    assert!(reversed(&fits, &centers, 0));
    assert_eq!(
        separate_fit(fits[0], centers[0], &centers, 0),
        [0.125, 0.375, 0.]
    );
}

#[test]
fn crossed_fit_retreats_only_as_far_as_needed_on_the_dyadic_grid() {
    let centers = [[0.; 3], [1., 0., 0.], [0., 1., 0.]];
    let place = |p| separate_fit(p, centers[0], &centers, 0);
    assert_eq!(place([0.49, 0.49, 0.]), [0.49, 0.49, 0.]);
    assert_eq!(place([0.5, 0., 0.]), [0.4375, 0., 0.]);
    assert_eq!(place([0., 0.625, 0.]), [0., 0.46875, 0.]);
    assert_eq!(place([0.5, 0.75, 0.]), [0.25, 0.375, 0.]);
    assert_eq!(place([1., 1., 0.]), [0.; 3]);
}
