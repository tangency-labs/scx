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

fn nested_cubes(bases: [u32; 3], middle_outward: bool) -> Mesh {
    let mut m = Mesh::default();
    for r in [3., 2., 1.] {
        for z in [-r, r] {
            m.vertices
                .extend([[-r, -r, z], [r, -r, z], [r, r, z], [-r, r, z]]);
        }
    }
    // Interleave the shells so no component occupies a contiguous range.
    for [a, b, c, d] in [
        [0, 3, 2, 1],
        [4, 5, 6, 7],
        [0, 1, 5, 4],
        [1, 2, 6, 5],
        [2, 3, 7, 6],
        [3, 0, 4, 7],
    ] {
        for t in [[a, b, c], [a, c, d]] {
            for base in bases {
                let mut ids = t.map(|v| base + v);
                if base == 8 && !middle_outward {
                    ids.swap(1, 2);
                }
                m.triangles.push(ids);
            }
        }
    }
    m
}

#[test]
fn nested_cube_winding_changes_signed_volume_without_contact() -> Result<(), MeshError> {
    use scx_num::expansion::Expansion;
    const PAIRS: usize = 36 * 35 / 2;
    // Containment is given for these cubes. The 6 mm cube minus the 4 mm
    // cavity and the 2 mm core are two separate material regions. The
    // audit reports each shell's own winding without inferring this intent.
    for bases in [
        [0, 8, 16],
        [0, 16, 8],
        [8, 0, 16],
        [8, 16, 0],
        [16, 0, 8],
        [16, 8, 0],
    ] {
        for (middle_outward, volume) in [(false, 160.), (true, 288.)] {
            let m = nested_cubes(bases, middle_outward);
            assert_eq!(m.self_contact(0)?, Contact::Unresolved);
            assert!(m.is_closed_preview());
            assert_eq!(m.self_contact(PAIRS)?, Contact::Clear);
            let shells = m.shell_orientations(PAIRS)?;
            assert_eq!(shells.len(), 3);
            for (first, (base, shell)) in bases.into_iter().zip(shells).enumerate() {
                assert_eq!(
                    shell,
                    Shell {
                        first,
                        outward: base != 8 || middle_outward
                    }
                );
            }
            let mut six_volume = Expansion::default();
            for &ids in &m.triangles {
                six_volume = six_volume.add(&determinant(m.triangle(ids)?));
            }
            assert_eq!(six_volume.sub(&Expansion::of(6. * volume)).sign(), 0);
        }
        // The small cube's right face now coincides with the cavity at x = 2.
        let mut m = nested_cubes(bases, false);
        for p in m.vertices.iter_mut().skip(16) {
            p[0] += 1.;
        }
        assert!(m.is_closed_preview());
        assert!(matches!(m.self_contact(PAIRS)?, Contact::Found(..)));
        assert!(matches!(
            m.shell_orientations(PAIRS),
            Err(MeshError::Field(Error::Unknown))
        ));
    }
    Ok(())
}

struct Hollow<T>(T, Sphere);
impl<T: Field> Field for Hollow<T> {
    fn sample(&self, p: Vec3) -> Result<f64, Error> {
        Ok(self.0.sample(p)?.max(-self.1.sample(p)?))
    }
    fn gradient(&self, p: Vec3) -> Result<Vec3, Error> {
        let a = self.0.sample(p)?;
        let b = -self.1.sample(p)?;
        if a > b {
            self.0.gradient(p)
        } else if b > a {
            Ok(self.1.gradient(p)?.map(|x| -x))
        } else {
            Err(Error::Unknown)
        }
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

#[test]
fn concave_ring_does_not_fold_into_a_neighbor() -> Result<(), MeshError> {
    // The original split had closed vertex links but cut through another
    // triangle. Check the supplied triangles independently of field accuracy.
    let f = Hollow(
        scx_field::BoxField {
            center: [0.; 3],
            half: [0.4, 0.4, 0.3],
        },
        Sphere {
            center: [0.5, -0.4, -0.6],
            radius: 0.8,
        },
    );
    let m = mesh(
        &f,
        Aabb {
            min: [-1.; 3],
            max: [1.; 3],
        },
        Settings {
            tolerance: 2.,
            max_cells: 9,
        },
    )?;
    assert!(m.is_closed_preview());
    assert_eq!(m.self_contact(100)?, Contact::Clear);
    assert_eq!(
        m.shell_orientations(100)?,
        [Shell {
            first: 0,
            outward: true
        }]
    );
    Ok(())
}

#[test]
fn tiny_enclosed_cavity_remains_unresolved() -> Result<(), MeshError> {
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
