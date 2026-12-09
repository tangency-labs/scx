// Written for solidcorex. Apache-2.0. Tests ported from solidcore at 08ddd4cd09,
// `solidcore-tess` `simplify/tests.rs` (`a_sphere_comes_down_to_each_target_within_its_error`,
// `a_flat_sheet_keeps_its_outline`, `hostile_meshes_never_panic`,
// `indexed_facets_weld_in_corner_order`), with the level's error a certified bound; at
// ba1011fe0d (#27399), `a_fan_of_gently_turning_triangles_has_one_normal_at_its_centre`,
// `a_small_triangle_with_an_area_is_kept_when_smoothed`, `a_crease_stays_sharp_when_smoothed`
// and `a_flat_top_with_rounding_noise_is_lit_exactly_along_its_axis`.
//! Display levels (row PT42a): a sphere comes down to each target, closed, with its volume
//! and shape within the certified deviation each level states, which never falls as levels
//! coarsen; a flat sheet keeps its outline at no deviation; a level not a fifth smaller
//! ends the list; indexed facets weld in facet order; bad input is a typed refusal. A level
//! lit for display (row PF2188) shares one normal per smoothing fan and keeps its creases.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_brep::Document;
use scx_mesh::{
    LitMesh, MeshError, MeshRefusal, Report, TriMesh, Weld, levels, levels_from_indexed_facets,
    weld,
};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{cos, powi, sin};
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};

const fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3 { x, y, z }
}

fn doc() -> Document {
    Document::with_resolution(Resolution::DEFAULT)
}

fn mesh(soup: &[[Point3; 3]]) -> TriMesh {
    weld(soup, Weld::Exact, &doc()).unwrap()
}

fn within() -> Report {
    Report::Deviation {
        within: Length::from_mm(0.01),
    }
}

/// A sphere of radius `r`: `n` by `2n` quads, the poles exact and the seam welded.
fn sphere(r: f64, n: u32) -> Vec<[Point3; 3]> {
    let at = |i: u32, j: u32| {
        let (t, f) = (
            std::f64::consts::PI * f64::from(i) / f64::from(n),
            std::f64::consts::TAU * f64::from(j) / f64::from(2 * n),
        );
        let (st, ct, sf, cf) = (sin(t), cos(t), sin(f), cos(f));
        let (st, sf, cf) = (
            if i == 0 || i == n { 0.0 } else { st },
            if j == 2 * n { 0.0 } else { sf },
            if j == 2 * n { 1.0 } else { cf },
        );
        p(r * st * cf, r * st * sf, r * ct)
    };
    let mut soup = Vec::new();
    for i in 0..n {
        for j in 0..2 * n {
            let (a, b, c, d) = (at(i, j), at(i + 1, j), at(i + 1, j + 1), at(i, j + 1));
            if i > 0 {
                soup.push([a, c, d]);
            }
            if i + 1 < n {
                soup.push([a, b, c]);
            }
        }
    }
    soup
}

fn volume(m: &TriMesh) -> f64 {
    m.triangles()
        .iter()
        .map(|t| {
            let [a, b, c] = t.map(|v| m.positions()[v.index()]);
            let (a, b, c) = (a.to_vec(), b.to_vec(), c.to_vec());
            a.dot(b.cross(c)) / 6.0
        })
        .sum()
}

fn run(m: &TriMesh, targets: &[usize]) -> Vec<scx_mesh::Level> {
    levels(m, targets, within(), &mut Budget::unlimited(), &Stop::new()).unwrap()
}

#[test]
fn a_sphere_comes_down_to_each_target_within_its_certified_deviation() {
    let m = mesh(&sphere(50.0, 24));
    let full = m.triangles().len();
    let targets = [full / 4, full / 16];
    let made = run(&m, &targets);
    assert_eq!(made.len(), 2);
    let exact = 4.0 / 3.0 * std::f64::consts::PI * powi(50.0_f64, 3);
    let mut last = 0.0;
    for (l, target) in made.iter().zip(targets) {
        assert!(l.mesh.triangles().len() >= target);
        assert!(l.mesh.triangles().len() * 5 <= full * 4);
        l.mesh.check_closed().unwrap();
        let dev = l.deviation.expect("proven").mm();
        assert!(dev >= last, "the deviation grows: {dev} after {last}");
        last = dev;
        // Every kept position is an input's, so it lies on the sphere; the faces bow in
        // from it by the deviation at most.
        for q in l.mesh.positions() {
            assert!((q.to_vec().length() - 50.0).abs() < 1e-9);
        }
        assert!(dev < 25.0, "deviation {dev}");
        // A shell inside the sphere holding the whole input within `dev` of it.
        assert!((volume(&l.mesh) - exact).abs() < exact * 0.12);
    }
    // The same mesh gives the same levels.
    assert_eq!(run(&m, &targets), made);
}

#[test]
fn a_flat_sheet_keeps_its_outline_at_no_deviation() {
    let n = 12u32;
    let at = |i: u32, j: u32| p(f64::from(i), f64::from(j) * 0.5, 0.0);
    let mut soup = Vec::new();
    for i in 0..n {
        for j in 0..n {
            soup.push([at(i, j), at(i + 1, j), at(i + 1, j + 1)]);
            soup.push([at(i, j), at(i + 1, j + 1), at(i, j + 1)]);
        }
    }
    let m = mesh(&soup);
    let made = run(&m, &[m.triangles().len() / 8]);
    let l = made.first().unwrap();
    assert!(l.mesh.triangles().len() * 5 <= m.triangles().len() * 4);
    assert!(l.deviation.unwrap().mm() < 1e-6);
    let area: f64 = l
        .mesh
        .triangles()
        .iter()
        .map(|t| {
            let [a, b, c] = t.map(|v| l.mesh.positions()[v.index()]);
            (b - a).cross(c - a).z / 2.0
        })
        .sum();
    assert!(
        (area - 72.0).abs() < 1e-9,
        "the sheet is still whole: {area}"
    );
}

#[test]
fn a_level_not_a_fifth_smaller_ends_the_list_and_a_target_not_below_is_skipped() {
    let m = mesh(&sphere(50.0, 12));
    let full = m.triangles().len();
    // Not below the mesh: skipped. 90% of it: not a fifth smaller, so the list ends there
    // even though the next target would be.
    assert!(run(&m, &[full, full + 5]).is_empty());
    assert!(run(&m, &[full * 9 / 10, full / 4]).is_empty());
    let made = run(&m, &[full, full / 2]);
    assert_eq!(made.len(), 1);
}

#[test]
fn bad_input_is_a_typed_refusal() {
    let m = mesh(&sphere(5.0, 8));
    let go = |w: f64| {
        levels(
            &m,
            &[10],
            Report::Deviation {
                within: Length::from_mm(w),
            },
            &mut Budget::unlimited(),
            &Stop::new(),
        )
    };
    for w in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        assert_eq!(
            go(w),
            Err(MeshError::Refused(MeshRefusal::PrecisionNotPositive))
        );
    }
    let stop = Stop::new();
    stop.set();
    assert_eq!(
        levels(&m, &[10], within(), &mut Budget::unlimited(), &stop),
        Err(MeshError::Stopped)
    );
    let r = levels(&m, &[10], within(), &mut Budget::new(3), &Stop::new());
    assert!(matches!(r, Err(MeshError::Exhausted(_))), "{r:?}");
    // No targets: no levels.
    assert!(run(&m, &[]).is_empty());

    let pos = [p(0.0, 0.0, 0.0), p(1.0, 0.0, 0.0), p(0.0, 1.0, 0.0)];
    let facets = |pos: &[Point3], tris: &[[u32; 3]]| {
        levels_from_indexed_facets(
            pos,
            tris,
            &[1],
            within(),
            &doc(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
    };
    assert!(matches!(
        facets(&pos, &[[0, 1, 99]]),
        Err(MeshError::Refused(MeshRefusal::IndexOutOfRange { .. }))
    ));
    assert!(matches!(
        facets(&pos, &[[0, 1, u32::MAX]]),
        Err(MeshError::Refused(MeshRefusal::IndexOutOfRange { .. }))
    ));
    assert!(matches!(
        facets(&[p(f64::NAN, 0.0, 0.0), pos[1], pos[2]], &[[0, 1, 2]]),
        Err(MeshError::Refused(MeshRefusal::NotFinite { .. }))
    ));
    assert!(matches!(
        facets(&pos, &[[0, 0, 1]]),
        Err(MeshError::Refused(MeshRefusal::Collapsed { .. }))
    ));
    assert!(matches!(
        facets(&pos, &[]),
        Err(MeshError::Refused(MeshRefusal::Empty))
    ));
}

#[test]
fn indexed_facets_weld_in_corner_order() {
    // Positions stored in a different order from their first use, and a negative zero.
    let q = [
        p(-10.0, 0.0, 0.0), // unused
        p(1.0, 0.0, 0.0),
        p(0.0, 0.0, 0.0),
        p(1.0, 1.0, 0.0),
        p(-0.0, 0.0, 0.0),
        p(0.0, 1.0, 0.0),
    ];
    let tris = [[4, 1, 5], [1, 3, 5]];
    let indexed = levels_from_indexed_facets(
        &q,
        &tris,
        &[1],
        within(),
        &doc(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    // The expanded facets, welded, are the same mesh and give the same levels.
    let soup: Vec<[Point3; 3]> = tris.iter().map(|t| t.map(|i| q[i as usize])).collect();
    let reference = run(&mesh(&soup), &[1]);
    assert_eq!(indexed, reference);
    // Vertices are numbered by first corner in the facet stream: the zero first.
    assert!(
        indexed.is_empty() || indexed[0].mesh.positions()[0].x.to_bits() == (-0.0_f64).to_bits()
    );
}

#[test]
fn report_nothing_gives_the_same_meshes_without_deviations() {
    let m = mesh(&sphere(50.0, 12));
    let t = [m.triangles().len() / 4];
    let with = run(&m, &t);
    let without = levels(
        &m,
        &t,
        Report::Nothing,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert_eq!(with.len(), 1);
    assert_eq!(without.len(), 1);
    assert_eq!(with[0].mesh, without[0].mesh);
    assert!(with[0].deviation.is_some());
    assert_eq!(without[0].deviation, None);
}

/// `mesh` as a level, for [`scx_mesh::Level::smoothed`].
fn as_level(mesh: TriMesh) -> scx_mesh::Level {
    scx_mesh::Level {
        mesh,
        deviation: None,
    }
}

/// The normal of the corner of triangle `t` of `lit` that stands at `at`.
fn normal_at(lit: &LitMesh, t: usize, at: Point3) -> Vec3 {
    let tri = lit.triangles[t];
    let k = tri
        .iter()
        .position(|&i| lit.positions[i as usize] == at)
        .expect("the triangle has a corner there");
    lit.normals[tri[k] as usize]
}

/// Pin `a_fan_of_gently_turning_triangles_has_one_normal_at_its_centre`: triangles that fan
/// around one vertex and turn from their neighbour by 20°, but by 60° from the farthest, are
/// one smoothing fan: every corner at the vertex has the same normal, and along a shared edge
/// both triangles agree at both ends.
#[test]
fn a_fan_of_gently_turning_triangles_has_one_normal_at_its_centre() {
    let o = p(0.0, 0.0, 0.0);
    let rim: Vec<Point3> = (0..5)
        .map(|k| {
            let a = f64::from(k * 20).to_radians();
            p(1.0, cos(a), sin(a))
        })
        .collect();
    let soup: Vec<[Point3; 3]> = (0..4).map(|k| [o, rim[k], rim[k + 1]]).collect();
    let lit = as_level(mesh(&soup)).smoothed();
    assert_eq!(lit.triangles.len(), 4);
    assert_eq!(lit.positions.len(), 12);
    let first = normal_at(&lit, 0, o);
    assert!((first.length() - 1.0).abs() < 1e-15, "{first:?}");
    for t in 1..4 {
        let n = normal_at(&lit, t, o);
        assert!(
            n.dot(first) > 1.0 - 1e-12,
            "triangle {t}: {n:?} vs {first:?}"
        );
    }
    for (t, shared) in [(0, rim[1]), (1, rim[2]), (2, rim[3])] {
        let (a, b) = (normal_at(&lit, t, shared), normal_at(&lit, t + 1, shared));
        assert!(a.dot(b) > 1.0 - 1e-12, "triangle {t}: {a:?} vs {b:?}");
    }
    // The fan's normal is the sum of its four congruent facets' normals, which telescopes:
    // (4 sin 20°, sin 0° - sin 80°, cos 80° - cos 0°), made unit.
    let (s20, s80, c80) = (
        sin(20_f64.to_radians()),
        sin(80_f64.to_radians()),
        cos(80_f64.to_radians()),
    );
    let sum = Vec3::new(4.0 * s20, -s80, c80 - 1.0);
    let want = sum / sum.length();
    assert!(first.dot(want) > 1.0 - 1e-12, "{first:?} vs {want:?}");
}

/// Pin `a_small_triangle_with_an_area_is_kept_when_smoothed`: a triangle with legs of 10 µm
/// (twice its area is 1e-10) is kept, lit straight up.
#[test]
fn a_small_triangle_with_an_area_is_kept_when_smoothed() {
    let lit = as_level(mesh(&[[
        p(0.0, 0.0, 0.0),
        p(1e-5, 0.0, 0.0),
        p(0.0, 1e-5, 0.0),
    ]]))
    .smoothed();
    assert_eq!(lit.triangles.len(), 1);
    assert!(lit.normals.iter().all(|n| *n == Vec3::new(0.0, 0.0, 1.0)));
}

/// Pin `a_crease_stays_sharp_when_smoothed`: two triangles that meet at a right angle keep a
/// normal of their own each along the shared edge. A triangle with no area is left out (the
/// pin's has one point three times; a [`TriMesh`] refuses that, so here three points on a line).
#[test]
fn a_crease_stays_sharp_when_smoothed() {
    let (a, b) = (p(0.0, 0.0, 0.0), p(1.0, 0.0, 0.0));
    let soup = [
        [a, b, p(0.0, 1.0, 0.0)],
        [b, a, p(0.0, 0.0, 1.0)],
        [p(2.0, 2.0, 2.0), p(3.0, 3.0, 3.0), p(4.0, 4.0, 4.0)],
    ];
    let lit = as_level(mesh(&soup)).smoothed();
    assert_eq!(
        lit.triangles.len(),
        2,
        "the triangle with no area is left out"
    );
    let (n0, n1) = (normal_at(&lit, 0, a), normal_at(&lit, 1, a));
    assert_eq!(n0, Vec3::new(0.0, 0.0, 1.0));
    assert_eq!(n1, Vec3::new(0.0, 1.0, 0.0));
}

/// Pin `a_flat_top_with_rounding_noise_is_lit_exactly_along_its_axis`: a flat top whose
/// corners are a rounding error off its plane is lit straight up exactly, so every triangle of
/// it shades alike.
#[test]
fn a_flat_top_with_rounding_noise_is_lit_exactly_along_its_axis() {
    let q = [
        p(0.0, 0.0, 10.0),
        p(8.0, 0.0, 10.0 + 2e-15),
        p(8.0, 3.0, 10.0),
        p(0.0, 5.0, 10.0 - 2e-15),
    ];
    let lit = as_level(mesh(&[[q[0], q[1], q[2]], [q[0], q[2], q[3]]])).smoothed();
    assert_eq!(lit.normals.len(), 6);
    for n in &lit.normals {
        assert_eq!((n.x, n.y, n.z), (0.0, 0.0, 1.0));
    }
}

/// A closed form: a cube's faces meet at right angles, so every corner keeps its own face's
/// outward axis normal exactly, while the two triangles of one face share theirs.
#[test]
fn a_cubes_corners_keep_their_faces_axis_normals() {
    let c = |i: usize| p((i & 1) as f64, ((i >> 1) & 1) as f64, ((i >> 2) & 1) as f64);
    // Each face's corners counterclockwise from outside, and its outward normal.
    let faces: [([usize; 4], Vec3); 6] = [
        ([0, 2, 3, 1], Vec3::new(0.0, 0.0, -1.0)),
        ([4, 5, 7, 6], Vec3::new(0.0, 0.0, 1.0)),
        ([0, 1, 5, 4], Vec3::new(0.0, -1.0, 0.0)),
        ([2, 6, 7, 3], Vec3::new(0.0, 1.0, 0.0)),
        ([0, 4, 6, 2], Vec3::new(-1.0, 0.0, 0.0)),
        ([1, 3, 7, 5], Vec3::new(1.0, 0.0, 0.0)),
    ];
    let mut soup = Vec::new();
    let mut want = Vec::new();
    for (q, n) in &faces {
        soup.push([c(q[0]), c(q[1]), c(q[2])]);
        soup.push([c(q[0]), c(q[2]), c(q[3])]);
        want.extend([*n; 6]);
    }
    let m = mesh(&soup);
    m.check_closed().unwrap();
    let lit = as_level(m).smoothed();
    assert_eq!(lit.triangles.len(), 12);
    assert_eq!(lit.normals, want);
}
