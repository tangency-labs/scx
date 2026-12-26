// Written for solidcorex. Apache-2.0. Ported from solidcore at 08ddd4cd09,
// `mesh_reduce.rs` tests for pin PR #23061.
//! Repeated triangles (`scx_mesh::weld_without_repeats`): a repeat is taken out and the first
//! kept with its winding and its vertex-associated corner normals; a reduction through the
//! welded mesh equals that of the mesh without the repeat; conflicting normals are refused,
//! by name, and a reversed twin is a fin, which goes with its triangle; a closed mesh a repeat made manifold comes out outward.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic,
    clippy::chunks_exact_to_as_chunks
)]

use scx_brep::Document;
use scx_mesh::{
    MeshError, MeshRefusal, Report, Target, TriMesh, TriangleId, Unrepeated, Weld, weld,
    weld_without_repeats,
};
use scx_num::budget::{Budget, Stop};
use scx_num::units::Resolution;
use scx_num::vector3d::{Point3, Vec3};

const fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3 { x, y, z }
}

fn doc() -> Document {
    Document::with_resolution(Resolution::DEFAULT)
}

/// The soup of the triangles of `indices` over `positions`.
fn soup(positions: &[Point3], indices: &[usize]) -> Vec<[Point3; 3]> {
    indices
        .chunks_exact(3)
        .map(|t| [positions[t[0]], positions[t[1]], positions[t[2]]])
        .collect()
}

/// The corner normals the vertices carry: `per_vertex[i]` at every corner on vertex `i`.
fn corner_normals(indices: &[usize], per_vertex: &[Vec3]) -> Vec<[Vec3; 3]> {
    indices
        .chunks_exact(3)
        .map(|t| [per_vertex[t[0]], per_vertex[t[1]], per_vertex[t[2]]])
        .collect()
}

fn n(x: f64, y: f64, z: f64) -> Vec3 {
    Vec3::new(x, y, z)
}

fn refusal(e: MeshError) -> MeshRefusal {
    match e {
        MeshError::Refused(r) => r,
        other => panic!("not a refusal: {other}"),
    }
}

fn reduce_it(u: &Unrepeated, target: usize) -> scx_mesh::Reduced {
    u.reduce(
        Target::Triangles(target),
        Report::Nothing,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
}

/// Six times the signed volume of a closed mesh, summed about its first vertex.
fn six_volume(m: &TriMesh) -> f64 {
    let o = m.positions()[0];
    let v = |i: scx_mesh::VertexId| {
        let q = m.positions()[i.index()];
        Vec3::new(q.x - o.x, q.y - o.y, q.z - o.z)
    };
    m.triangles()
        .iter()
        .map(|&[a, b, c]| v(a).dot(v(b).cross(v(c))))
        .sum()
}

const TRI: [Point3; 3] = [p(0.0, 0.0, 0.0), p(2.0, 0.0, 0.0), p(0.0, 2.0, 0.0)];

#[test]
fn cyclic_repeats_keep_the_first_winding_and_vertex_associated_normals() {
    // the same triangle three times, each rotated
    let indices = [2, 0, 1, 0, 1, 2, 1, 2, 0];
    let per_vertex = [n(0.0, 0.0, 1.0), n(1.0, 0.0, 1.0), n(0.0, 1.0, 1.0)];
    let normals = corner_normals(&indices, &per_vertex);
    let u =
        weld_without_repeats(&soup(&TRI, &indices), Some(&normals), Weld::Exact, &doc()).unwrap();
    assert_eq!(u.removed, 2);
    assert_eq!(u.mesh.triangles().len(), 1);
    assert!(!u.closed);
    assert_eq!(u.normals.as_deref(), Some(&normals[..1]));
    // the kept triangle is the first as given: its corners are the soup's first triangle's
    let kept = u.mesh.triangles()[0].map(|v| u.mesh.positions()[v.index()]);
    assert_eq!(kept, soup(&TRI, &indices)[0]);
}

#[test]
fn a_soup_without_repeats_is_the_weld() {
    let indices = [0, 1, 2];
    let u = weld_without_repeats(&soup(&TRI, &indices), None, Weld::Exact, &doc()).unwrap();
    assert_eq!(u.removed, 0);
    assert_eq!(
        u.mesh,
        weld(&soup(&TRI, &indices), Weld::Exact, &doc()).unwrap()
    );
}

/// An `n` by `n` grid of unit cells, two counter-clockwise triangles each.
fn grid(n: usize) -> (Vec<Point3>, Vec<usize>) {
    let mut positions = Vec::new();
    for y in 0..=n {
        for x in 0..=n {
            positions.push(p(x as f64, y as f64, 0.0));
        }
    }
    let at = |x: usize, y: usize| y * (n + 1) + x;
    let mut indices = Vec::new();
    for y in 0..n {
        for x in 0..n {
            indices.extend([at(x, y), at(x + 1, y), at(x + 1, y + 1)]);
            indices.extend([at(x, y), at(x + 1, y + 1), at(x, y + 1)]);
        }
    }
    (positions, indices)
}

#[test]
fn taking_a_repeat_out_feeds_the_same_reduction_as_the_unique_mesh() {
    let (positions, unique) = grid(2);
    let mut repeated = unique.clone();
    repeated.extend_from_slice(&unique[..3]);
    let expected = reduce_it(
        &weld_without_repeats(&soup(&positions, &unique), None, Weld::Exact, &doc()).unwrap(),
        4,
    );
    assert!(expected.mesh.triangles().len() < 8, "the fixture reduces");
    let u = weld_without_repeats(&soup(&positions, &repeated), None, Weld::Exact, &doc()).unwrap();
    assert_eq!(u.removed, 1);
    let actual = reduce_it(&u, 4);
    assert_eq!(actual, expected);
    // `weld` itself refuses the soup with the repeat
    let e = weld(&soup(&positions, &repeated), Weld::Exact, &doc()).unwrap_err();
    assert!(matches!(
        refusal(e),
        MeshRefusal::NonManifoldEdge { .. } | MeshRefusal::Winding { .. }
    ));
}

#[test]
fn a_repeat_with_conflicting_corner_normals_is_refused() {
    let indices = [0, 1, 2, 1, 2, 0];
    let mut normals = vec![[n(0.0, 0.0, 1.0); 3]; 2];
    normals[1][0] = n(1.0, 0.0, 1.0);
    let e = weld_without_repeats(&soup(&TRI, &indices), Some(&normals), Weld::Exact, &doc())
        .unwrap_err();
    assert!(matches!(
        refusal(e),
        MeshRefusal::RepeatedNormals { triangle } if triangle.index() == 1
    ));
}

/// The twins run the three vertices opposite ways: a repeat would be left in once, and these
/// bound nothing, their areas and volumes cancelling, so both go, as in `weld`. A third triangle
/// on the vertices is left, with its own normals.
#[test]
fn a_reversed_twin_is_not_a_repeat() {
    let twins = soup(&TRI, &[0, 1, 2, 2, 1, 0]);
    let u = weld_without_repeats(&twins, None, Weld::Exact, &doc()).unwrap();
    assert_eq!((u.mesh.triangles().len(), u.removed), (0, 2));
    assert!(!u.closed);
    assert_eq!(u.mesh.fins().len(), 1);
    assert_eq!(u.mesh.fins()[0].map(TriangleId::index), [0, 1]);
    assert_eq!(u.mesh, weld(&twins, Weld::Exact, &doc()).unwrap());

    let three = soup(&TRI, &[0, 1, 2, 2, 1, 0, 0, 1, 2]);
    let up = |z: f64| [n(0.0, 0.0, z); 3];
    let normals = [up(1.0), up(2.0), up(3.0)];
    let u = weld_without_repeats(&three, Some(&normals), Weld::Exact, &doc()).unwrap();
    assert_eq!((u.mesh.triangles().len(), u.removed), (1, 2));
    assert_eq!(u.normals, Some(vec![up(3.0)]));
    assert_eq!(u.mesh, weld(&three, Weld::Exact, &doc()).unwrap());
}

#[test]
fn normals_are_counted_and_finite() {
    let s = soup(&TRI, &[0, 1, 2]);
    let e = weld_without_repeats(&s, Some(&[]), Weld::Exact, &doc()).unwrap_err();
    assert!(matches!(
        refusal(e),
        MeshRefusal::NormalsCount {
            triangles: 1,
            normals: 0
        }
    ));
    let bad = [[n(0.0, 0.0, 1.0), n(f64::NAN, 0.0, 0.0), n(0.0, 0.0, 1.0)]];
    let e = weld_without_repeats(&s, Some(&bad), Weld::Exact, &doc()).unwrap_err();
    assert!(matches!(refusal(e), MeshRefusal::NormalNotFinite { .. }));
}

#[test]
fn a_repeat_between_unique_triangles_keeps_the_later_unique_normals() {
    let positions = [
        p(0.0, 0.0, 0.0),
        p(2.0, 0.0, 0.0),
        p(0.0, 2.0, 0.0),
        p(5.0, 0.0, 0.0),
        p(7.0, 0.0, 0.0),
        p(5.0, 2.0, 0.0),
    ];
    let indices = [0, 1, 2, 1, 2, 0, 3, 4, 5];
    let per_vertex = [
        n(0.0, 0.0, 1.0),
        n(1.0, 0.0, 1.0),
        n(0.0, 1.0, 1.0),
        n(0.0, 0.0, 2.0),
        n(1.0, 0.0, 2.0),
        n(0.0, 1.0, 2.0),
    ];
    let normals = corner_normals(&indices, &per_vertex);
    let u = weld_without_repeats(
        &soup(&positions, &indices),
        Some(&normals),
        Weld::Exact,
        &doc(),
    )
    .unwrap();
    assert_eq!(u.removed, 1);
    assert_eq!(u.mesh.triangles().len(), 2);
    assert_eq!(u.normals.unwrap(), [&normals[..1], &normals[2..]].concat());
    assert!(!u.closed);
}

const TET: [Point3; 4] = [
    p(0.0, 0.0, 0.0),
    p(2.0, 0.0, 0.0),
    p(0.0, 2.0, 0.0),
    p(0.0, 0.0, 2.0),
];

#[test]
fn a_repaired_closed_mesh_comes_out_outward_whichever_way_it_was_written() {
    let outward = [0, 2, 1, 0, 1, 3, 0, 3, 2, 1, 2, 3];
    let per_vertex = [
        n(0.0, 0.0, 1.0),
        n(1.0, 0.0, 1.0),
        n(0.0, 1.0, 1.0),
        n(1.0, 1.0, 1.0),
    ];
    for reverse in [false, true] {
        let mut indices = outward.to_vec();
        if reverse {
            for t in indices.chunks_exact_mut(3) {
                t.swap(1, 2);
            }
        }
        indices.extend_from_within(..3);
        let normals = corner_normals(&indices, &per_vertex);
        let u = weld_without_repeats(&soup(&TET, &indices), Some(&normals), Weld::Exact, &doc())
            .unwrap();
        assert!(u.closed);
        assert_eq!(u.removed, 1);
        let r = reduce_it(&u, 1);
        assert!(six_volume(&r.mesh) > 0.0, "reverse={reverse}");
        // every kept corner normal follows its vertex through the turn
        let normals = r.normals.unwrap();
        for (tri, nrm) in r.mesh.triangles().iter().zip(&normals) {
            for (v, got) in tri.iter().zip(nrm) {
                let q = r.mesh.positions()[v.index()];
                let i = TET.iter().position(|t| *t == q).unwrap();
                assert_eq!(*got, per_vertex[i]);
            }
        }
    }
}

#[test]
fn a_mesh_with_no_repeat_is_not_turned() {
    let inward = [0, 1, 2, 0, 3, 1, 0, 2, 3, 1, 3, 2];
    let u = weld_without_repeats(&soup(&TET, &inward), None, Weld::Exact, &doc()).unwrap();
    assert_eq!((u.removed, u.closed), (0, true));
    let r = reduce_it(&u, 1);
    assert!(six_volume(&r.mesh) < 0.0, "left as written");
}

#[test]
fn a_repaired_closed_mesh_of_no_volume_is_refused() {
    // a flat tetrahedron (its fourth corner in the plane of the others), a face repeated
    let positions = [
        p(0.0, 0.0, 0.0),
        p(2.0, 0.0, 0.0),
        p(0.0, 2.0, 0.0),
        p(0.5, 0.5, 0.0),
    ];
    let indices = [0, 2, 1, 0, 1, 3, 0, 3, 2, 1, 2, 3, 0, 2, 1];
    let u = weld_without_repeats(&soup(&positions, &indices), None, Weld::Exact, &doc()).unwrap();
    assert!(u.closed && u.removed == 1);
    let e = u
        .reduce(
            Target::Triangles(1),
            Report::Nothing,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap_err();
    assert!(matches!(refusal(e), MeshRefusal::NoVolume { .. }));
}
