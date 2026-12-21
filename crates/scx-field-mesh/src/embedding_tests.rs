// Written for solidcorex.
use super::*;
use crate::{Aabb, Error, Settings, mesh};
use scx_field::{Field, Interval, Sphere};

fn pair(points: [Vec3; 3]) -> Mesh {
    let mut vertices = vec![[0., 0., 0.], [2., 0., 0.], [0., 2., 0.]];
    vertices.extend(points);
    Mesh {
        vertices,
        triangles: vec![[0, 1, 2], [3, 4, 5]],
        ..Mesh::default()
    }
}

#[test]
fn exact_contact_distinguishes_tiny_gaps() -> Result<(), MeshError> {
    for points in [
        [[0.25, 0.25, -1.], [0.25, 0.25, 1.], [0.5, 0.25, 1.]],
        [[0., 0., 0.], [-1., 0., 0.], [-1., -1., 0.]],
        [[0., 0., 0.], [0., 0., 1.], [1., 0., 1.]],
        [[0.1, 0.1, 0.], [0.2, 0.1, 0.], [0.1, 0.2, 0.]],
        [[1., -1., 0.], [1., 2., 0.], [3., 2., 0.]],
        [[0.5, 0., 0.], [1.5, 0., 0.], [1., -1., 0.]],
    ] {
        let m = pair(points);
        assert!(matches!(m.self_contact(1)?, Contact::Found(..)));
        assert_eq!(m.self_contact(0)?, Contact::Unresolved);
    }
    let tiny = f64::from_bits(1);
    let m = pair([[0., 0., tiny], [2., 0., tiny], [0., 2., tiny]]);
    assert_eq!(m.self_contact(1)?, Contact::Clear);
    Ok(())
}

#[test]
fn shared_indices_do_not_exempt_overlapping_faces() -> Result<(), MeshError> {
    let mut m = pair([[1., 1., 0.], [1., -1., 0.], [1., 0., 1.]]);
    m.triangles = vec![[0, 1, 2], [1, 0, 4]];
    assert_eq!(m.self_contact(1)?, Contact::Clear);
    for t in [[0, 1, 3], [2, 1, 0], [0, 3, 5]] {
        m.triangles = vec![[0, 1, 2], t];
        assert!(matches!(m.self_contact(1)?, Contact::Found(..)));
    }
    Ok(())
}

fn tetrahedra(offset: f64) -> Mesh {
    let mut m = Mesh::default();
    for (id, x) in [(0, 0.), (4, offset)] {
        m.vertices
            .extend([[x, 0., 0.], [x + 1., 0., 0.], [x, 1., 0.], [x, 0., 1.]]);
        for t in [[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]] {
            m.triangles.push(t.map(|v| v + id));
        }
    }
    m
}

#[test]
fn shell_winding_and_contact_are_independent() -> Result<(), MeshError> {
    let mut m = tetrahedra(2.);
    for t in m.triangles.iter_mut().skip(4) {
        t.swap(0, 1);
    }
    assert_eq!(
        m.shell_orientations(100)?,
        [
            Shell {
                first: 0,
                outward: true
            },
            Shell {
                first: 4,
                outward: false
            }
        ]
    );
    assert!(m.shell_orientations(0).is_err());
    for offset in [0.5, 1.] {
        let touched = tetrahedra(offset);
        assert!(touched.is_closed_preview());
        assert!(matches!(touched.self_contact(100)?, Contact::Found(..)));
        assert!(touched.shell_orientations(100).is_err());
    }
    Ok(())
}

#[test]
fn tiny_enclosed_cavity_remains_unresolved() -> Result<(), MeshError> {
    struct Hollow(Sphere, Sphere);
    impl Field for Hollow {
        fn sample(&self, p: Vec3) -> Result<f64, Error> {
            Ok(self.0.sample(p)?.max(-self.1.sample(p)?))
        }
        fn bounds(&self, b: Aabb) -> Result<Interval, Error> {
            let a = self.0.bounds(b)?;
            let c = self.1.bounds(b)?;
            Ok(Interval {
                lo: a.lo.max(-c.hi),
                hi: a.hi.max(-c.lo),
            })
        }
    }
    let f = Hollow(
        Sphere {
            center: [0.; 3],
            radius: 1.,
        },
        Sphere {
            center: [0.1; 3],
            radius: 0.001,
        },
    );
    let m = mesh(
        &f,
        Aabb {
            min: [-1.5; 3],
            max: [1.5; 3],
        },
        Settings {
            tolerance: 0.36,
            max_cells: 10000,
        },
    )?;
    assert!(!m.unresolved.is_empty());
    assert_eq!(m.self_contact(1_000_000)?, Contact::Unresolved);
    Ok(())
}

#[test]
fn two_crossings_of_one_grid_edge_are_not_a_miss() -> Result<(), MeshError> {
    // With one subdivision the central x edge [0,1] contains both roots.
    // Its endpoints have identical signs. Refinement separates the roots.
    let f = Sphere {
        center: [0.5, 0., 0.],
        radius: 0.18,
    };
    let domain = Aabb {
        min: [-1.; 3],
        max: [1.; 3],
    };
    let run = |tolerance| {
        mesh(
            &f,
            domain,
            Settings {
                tolerance,
                max_cells: 10_000,
            },
        )
    };
    let coarse = run(2.)?;
    assert!(!coarse.unresolved.is_empty());
    assert_eq!(coarse.self_contact(100)?, Contact::Unresolved);
    let fine = run(0.145)?;
    assert_eq!(
        fine.shell_orientations(100_000)?,
        [Shell {
            first: 0,
            outward: true
        }]
    );
    Ok(())
}
