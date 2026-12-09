// Written for solidcorex. Apache-2.0.
//! The cage's refinement and limit stencils (PF2556) against closed forms: a regular grid's
//! limit is the uniform bicubic B-spline, sharp creases keep straight edges straight, a
//! control's limit point and normal read the same at any level, and refined controls close
//! on their limit points about four times per level.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_forms_model::cage::{Primitive, build};
use scx_forms_model::{Cage, CageError, Corner, Crease, LimitRule, PERMANENT, Symmetry};
use scx_num::vector3d::{Axis, Point3, Vec3};

fn primitive(kind: Primitive, segments: [usize; 3], radii: [f64; 2]) -> Cage {
    Cage::from(build(kind, [2.0, 2.0, 2.0], segments, radii, &[]).unwrap())
}

/// A wavy plane grid: `n x n` quads over `[-1, 1]^2`, heights `height(x, y)`.
fn grid(n: usize, height: impl Fn(f64, f64) -> f64) -> Cage {
    let mut cage = primitive(Primitive::Plane, [n, n, 1], [0.0; 2]);
    for p in &mut cage.points {
        p.z = height(p.x, p.y);
    }
    cage
}

fn close(a: Vec3, b: Vec3, tol: f64) -> bool {
    (a - b).length() <= tol
}

/// Every control's limit position and normal, read from the cage and from its refinements:
/// the stencils are left eigenvectors of the step, so they agree to rounding.
fn assert_level_invariant(cage: &Cage, levels: u32) {
    let base = cage.limit().unwrap_or_else(|e| panic!("{e:?} {cage:?}"));
    for level in 1..=levels {
        let fine = cage.refine_levels(level).unwrap().limit().unwrap();
        for (i, (a, b)) in base.iter().zip(&fine).enumerate() {
            assert_eq!(a.rule, b.rule, "control {i}, level {level}");
            assert!(
                a.position.distance(b.position) < 1e-12,
                "control {i}, level {level}: {:?} vs {:?}",
                a.position,
                b.position
            );
            let (na, nb) = (a.normal.unwrap(), b.normal.unwrap());
            assert!(
                close(na, nb, 1e-11),
                "control {i}, level {level}: {na:?} vs {nb:?}"
            );
        }
    }
}

#[test]
fn regular_grid_limit_is_the_bicubic_b_spline() {
    // z = x^2 on a grid of step h = 0.5: the uniform cubic B-spline through the controls has
    // at a knot z = x^2 + h^2 / 3, slope 2x, and keeps x and y (it reproduces linear data).
    let cage = grid(4, |x, _| x * x);
    let h: f64 = 0.5;
    let limit = cage.limit().unwrap();
    let mut interior = 0;
    for (p, l) in cage.points.iter().zip(&limit) {
        if p.x.abs() < 0.9 && p.y.abs() < 0.9 {
            interior += 1;
            assert_eq!(l.rule, LimitRule::Smooth);
            let expected = Point3::new(p.x, p.y, p.x * p.x + h * h / 3.0);
            assert!(l.position.distance(expected) < 1e-15);
            let normal =
                scx_forms_model::segment_direction(Vec3::new(-2.0 * p.x, 0.0, 1.0)).unwrap();
            assert!(close(l.normal.unwrap(), normal, 1e-15), "{:?}", l.normal);
        }
    }
    assert_eq!(interior, 9);
}

#[test]
fn boundary_controls_follow_the_boundary_b_spline() {
    // Along a boundary row the limit is the cubic B-spline of the row: (a + 4p + b) / 6, and
    // a flat grid's normal is the face normal everywhere, boundary and corners included.
    let cage = grid(4, |_, _| 0.0);
    let limit = cage.limit().unwrap();
    let up = limit[cage.points.len() / 2].normal.unwrap();
    assert!(close(up, Vec3::Z, 0.0) || close(up, -Vec3::Z, 0.0));
    for (p, l) in cage.points.iter().zip(&limit) {
        // A grid corner (one face, two boundary edges) takes the crease rule too, so it
        // rounds inward to (4p + a + b) / 6; every other knot of linear data is its control.
        let corner = p.x.abs() > 0.9 && p.y.abs() > 0.9;
        let expected = if corner {
            Point3::new(p.x * 11.0 / 12.0, p.y * 11.0 / 12.0, 0.0)
        } else {
            *p
        };
        assert!(
            l.position.distance(expected) < 1e-15,
            "{p:?} {:?}",
            l.position
        );
        assert!(close(l.normal.unwrap(), up, 1e-15), "{p:?} {:?}", l.normal);
    }
    let wavy = grid(4, |x, _| x * x);
    let limit = wavy.limit().unwrap();
    for (p, l) in wavy.points.iter().zip(&limit) {
        if (p.y.abs() - 1.0).abs() < 1e-12 && p.x.abs() < 0.9 {
            assert_eq!(l.rule, LimitRule::Crease);
            assert!((l.position.z - (p.x * p.x + 0.25 / 3.0)).abs() < 1e-15);
        }
    }
}

#[test]
fn limit_points_and_normals_read_the_same_at_every_level() {
    // Valence 3 (cube corners), 4, 5+ (sphere poles), open boundaries with one, two and
    // three faces, and permanent creases.
    let mut cube = primitive(Primitive::Box, [2, 2, 2], [0.0; 2]);
    for p in &mut cube.points {
        p.x *= 1.0 + 0.3 * p.y;
    }
    assert_level_invariant(&cube, 2);
    assert_level_invariant(&primitive(Primitive::Sphere, [1, 1, 1], [0.0; 2]), 2);
    // Valence 8 at the poles.
    assert_level_invariant(&primitive(Primitive::Sphere, [2, 1, 1], [0.0; 2]), 2);
    assert_level_invariant(&grid(3, |x, y| x * y + 0.2 * x * x * x), 2);
    let mut creased = cube.clone();
    creased.creases = (0..4)
        .map(|i| creased.faces[0][i])
        .zip((0..4).map(|i| creased.faces[0][(i + 1) % 4]))
        .map(|(a, b)| Crease {
            edge: [a, b],
            sharpness: PERMANENT,
        })
        .collect();
    assert_level_invariant(&creased, 2);
    assert_level_invariant(&l_shape(), 2);
}

/// Three quads of a 2 x 2 grid: the inner corner is a boundary control with three faces.
fn l_shape() -> Cage {
    let mut points = Vec::new();
    for j in 0..3 {
        for i in 0..3 {
            let (x, y) = (f64::from(i), f64::from(j));
            points.push(Point3::new(
                x,
                y,
                0.1 * x * x - 0.2 * x * y + 0.05 * y * y * y,
            ));
        }
    }
    points.pop(); // (2, 2) is on no face
    let at = |i: usize, j: usize| j * 3 + i;
    let faces = vec![
        vec![at(0, 0), at(1, 0), at(1, 1), at(0, 1)],
        vec![at(1, 0), at(2, 0), at(2, 1), at(1, 1)],
        vec![at(0, 1), at(1, 1), at(1, 2), at(0, 2)],
    ];
    Cage::new(points, faces)
}

#[test]
fn refined_controls_close_on_the_limit_four_times_per_level() {
    // A torus cage is regular everywhere: the error of control i after L steps falls by the
    // step's third eigenvalue, 1/4, per level.
    let mut torus = primitive(Primitive::Torus, [2, 2, 1], [3.0, 1.0]);
    for p in &mut torus.points {
        p.z *= 1.0 + 0.2 * p.x;
    }
    let limit = torus.limit().unwrap();
    let mut errors = Vec::new();
    let mut cage = torus.clone();
    for _ in 0..4 {
        cage = cage.refine().unwrap();
        let worst = limit
            .iter()
            .zip(&cage.points)
            .map(|(l, p)| l.position.distance(*p))
            .fold(0.0, f64::max);
        errors.push(worst);
    }
    for pair in errors.windows(2) {
        let ratio = pair[0] / pair[1];
        assert!((3.9..=4.1).contains(&ratio), "{errors:?}");
    }
}

#[test]
fn sharp_creases_keep_a_cube_a_cube() {
    // Every edge permanent: each corner has three sharp edges (corner rule, the control
    // itself) and each crease is the B-spline of a straight row, so every refined point stays
    // on the cube's surface.
    let mut cube = primitive(Primitive::Box, [1, 1, 1], [0.0; 2]);
    let inc: std::collections::BTreeSet<[usize; 2]> = cube
        .faces
        .iter()
        .flat_map(|f| (0..4).map(move |i| [f[i].min(f[(i + 1) % 4]), f[i].max(f[(i + 1) % 4])]))
        .collect();
    cube.creases = inc
        .into_iter()
        .map(|edge| Crease {
            edge,
            sharpness: PERMANENT,
        })
        .collect();
    for (p, l) in cube.points.iter().zip(cube.limit().unwrap()) {
        assert_eq!(l.rule, LimitRule::Corner);
        assert_eq!(l.position, *p);
    }
    let fine = cube.refine_levels(3).unwrap();
    assert_eq!(fine.creases.len(), 12 * 8);
    for p in &fine.points {
        let m = p.x.abs().max(p.y.abs()).max(p.z.abs());
        assert!((m - 1.0).abs() < 1e-15, "{p:?}");
    }
}

#[test]
fn semi_sharp_creases_decay_and_sit_between_smooth_and_sharp() {
    let cube = primitive(Primitive::Box, [1, 1, 1], [0.0; 2]);
    let top: Vec<_> = (0..4)
        .map(|i| [cube.faces[0][i], cube.faces[0][(i + 1) % 4]])
        .collect();
    let with = |sharpness: f64| {
        let mut c = cube.clone();
        c.creases = top.iter().map(|&edge| Crease { edge, sharpness }).collect();
        c
    };
    let semi = with(1.5);
    assert_eq!(semi.levels_to_stencils().unwrap(), 2);
    let once = semi.refine().unwrap();
    assert_eq!(once.creases.len(), 8);
    assert!(once.creases.iter().all(|c| c.sharpness == 0.5));
    assert!(once.refine().unwrap().creases.is_empty());
    let v = cube.faces[0][0];
    let z = |c: &Cage| c.limit().unwrap()[v].position.z;
    let (smooth, half, sharp) = (z(&cube), z(&semi), z(&with(PERMANENT)));
    assert!(smooth < half && half < sharp, "{smooth} {half} {sharp}");
    // A semi-sharp corner decays the same way.
    let mut corner = cube.clone();
    corner.corners = vec![Corner {
        vertex: v,
        sharpness: 2.0,
    }];
    assert_eq!(corner.levels_to_stencils().unwrap(), 2);
    assert_eq!(corner.refine().unwrap().corners[0].sharpness, 1.0);
}

#[test]
fn refinement_carries_pins_seams_and_symmetry() {
    let mut cage = primitive(Primitive::Box, [1, 1, 1], [0.0; 2]);
    let f = cage.faces[0].clone();
    cage.pins = vec![f[0], f[2]];
    cage.seams = vec![[f[0], f[1]], [f[1], f[2]]];
    cage.symmetry = Some(Symmetry::Plane { normal: Axis::X });
    let fine = cage.refine_levels(2).unwrap();
    assert_eq!(fine.pins, cage.pins);
    assert_eq!(fine.seams.len(), 8);
    assert_eq!(fine.symmetry, cage.symmetry);
    // The step commutes with the mirror: every refined point and limit point has its image.
    let has_image = |points: &[Point3]| {
        points.iter().all(|&p| {
            let image = Symmetry::Plane { normal: Axis::X }.images(p)[0];
            points.iter().any(|q| q.distance(image) < 1e-14)
        })
    };
    assert!(has_image(&fine.points));
    let limit: Vec<_> = fine.limit().unwrap().iter().map(|l| l.position).collect();
    assert!(has_image(&limit));
}

#[test]
fn symmetry_images_turn_and_mirror() {
    let p = Point3::new(1.0, 2.0, 3.0);
    assert_eq!(
        Symmetry::Plane { normal: Axis::Y }.images(p),
        vec![Point3::new(1.0, -2.0, 3.0)]
    );
    let turns = Symmetry::Axis {
        axis: Axis::Z,
        count: 4,
    }
    .images(p);
    assert_eq!(turns.len(), 3);
    assert!(turns[0].distance(Point3::new(-2.0, 1.0, 3.0)) < 1e-15);
    assert!(turns[1].distance(Point3::new(-1.0, -2.0, 3.0)) < 1e-15);
}

#[test]
fn closed_cage_normals_face_out() {
    for cage in [
        primitive(Primitive::Box, [1, 1, 1], [0.0; 2]),
        primitive(Primitive::Sphere, [1, 1, 1], [0.0; 2]),
        primitive(Primitive::Quadball, [2, 2, 2], [0.0; 2]),
    ] {
        for l in cage.limit().unwrap() {
            assert!(l.normal.unwrap().dot(l.position.to_vec()) > 0.0);
        }
    }
}

#[test]
fn malformed_cages_refuse() {
    let cube = primitive(Primitive::Box, [1, 1, 1], [0.0; 2]);
    let invalid = |c: &Cage| matches!(c.refine(), Err(CageError::Invalid { .. }));
    let mut c = cube.clone();
    c.creases = vec![Crease {
        edge: [cube.faces[0][0], cube.faces[0][2]],
        sharpness: 1.0,
    }];
    assert!(invalid(&c), "a diagonal is no edge");
    let mut c = cube.clone();
    c.creases = vec![Crease {
        edge: [cube.faces[0][0], cube.faces[0][1]],
        sharpness: 11.0,
    }];
    assert!(invalid(&c));
    assert!(c.limit().is_err());
    let mut c = cube.clone();
    c.faces.push(cube.faces[0].clone());
    assert!(invalid(&c), "a third face on an edge");
    let mut c = cube.clone();
    c.pins = vec![cube.points.len()];
    assert!(invalid(&c));
    let mut c = cube.clone();
    c.seams = vec![[0, 0]];
    assert!(invalid(&c));
    let mut c = cube;
    c.faces[0].reverse();
    assert!(invalid(&c), "inconsistent winding");
}

#[test]
fn non_quad_cages_refine_once_before_their_stencils() {
    // A square pyramid's apex has four triangles: the limit reads the once-refined cage, and
    // the apex keeps its index there.
    let points = vec![
        Point3::new(-1.0, -1.0, 0.0),
        Point3::new(1.0, -1.0, 0.0),
        Point3::new(1.0, 1.0, 0.0),
        Point3::new(-1.0, 1.0, 0.0),
        Point3::new(0.0, 0.0, 1.5),
    ];
    let faces = vec![
        vec![3, 2, 1, 0],
        vec![0, 1, 4],
        vec![1, 2, 4],
        vec![2, 3, 4],
        vec![3, 0, 4],
    ];
    let cage = Cage::new(points, faces);
    assert_eq!(cage.levels_to_stencils().unwrap(), 1);
    let limit = cage.limit().unwrap();
    assert_eq!(limit.len(), 5);
    let apex = limit[4];
    assert!(
        close(apex.normal.unwrap(), Vec3::Z, 1e-14),
        "{:?}",
        apex.normal
    );
    assert!(apex.position.z > 0.0 && apex.position.z < 1.5);
    let once = cage.refine().unwrap();
    assert!(once.is_quad());
    assert!(once.limit().unwrap()[4].position.distance(apex.position) < 1e-15);
}
