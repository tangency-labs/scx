// Written for solidcorex. Apache-2.0.
//! SolidCraft's mesh-body tests (batch B28 of row PF3018) restated on scx's [`weld`]: each
//! test names the SolidCraft test it carries in its doc comment, with its path at
//! SolidCraft's `origin/main` (`crates/kernel-solidcore/src/...`).

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use scx_brep::Document;
use scx_mesh::{MeshError, MeshRefusal, Weld, weld};
use scx_num::vector3d::Point3;

fn soup(points: &[Point3], triangles: &[[usize; 3]]) -> Vec<[Point3; 3]> {
    triangles.iter().map(|t| t.map(|i| points[i])).collect()
}

/// SolidCraft's `mesh_winding_cannot_close_a_nonorientable_surface`
/// (`crates/kernel-solidcore/src/tests.rs`): the six-vertex projective plane on the points
/// ±x, ±y, ±z. Each side belongs to two triangles, but no winding runs every side both ways
/// (the surface is not orientable), so the mesh is refused as two triangles running a side the
/// same way, never taken as closed.
#[test]
fn mesh_winding_cannot_close_a_nonorientable_surface() {
    let p = [
        Point3::new(1.0, 0.0, 0.0),
        Point3::new(0.0, 1.0, 0.0),
        Point3::new(0.0, 0.0, 1.0),
        Point3::new(-1.0, 0.0, 0.0),
        Point3::new(0.0, -1.0, 0.0),
        Point3::new(0.0, 0.0, -1.0),
    ];
    let t = [
        [0, 1, 2],
        [0, 1, 3],
        [0, 2, 4],
        [0, 3, 5],
        [0, 4, 5],
        [1, 2, 5],
        [1, 3, 4],
        [1, 4, 5],
        [2, 3, 4],
        [2, 3, 5],
    ];
    // Each side twice.
    let mut uses = std::collections::BTreeMap::new();
    for tri in &t {
        for (a, b) in [(tri[0], tri[1]), (tri[1], tri[2]), (tri[2], tri[0])] {
            *uses.entry((a.min(b), a.max(b))).or_insert(0) += 1;
        }
    }
    assert!(uses.values().all(|n| *n == 2));
    let got = weld(&soup(&p, &t), Weld::Exact, &Document::default());
    assert!(
        matches!(got, Err(MeshError::Refused(MeshRefusal::Winding { .. }))),
        "{got:?}"
    );
}

/// SolidCraft's `export_mesh_refuses_a_spec_out_of_range_and_gives_a_mesh_bodys_own_triangles`
/// (`crates/kernel-solidcore/src/mesh_memo_tests.rs`), its mesh half: a tetrahedron given as
/// four triangles is those four triangles, closed. The spec half is scx-tess's
/// (`sc_b28.rs`).
#[test]
fn a_mesh_of_given_triangles_is_those_triangles() {
    let p = [
        Point3::ORIGIN,
        Point3::new(1.0, 0.0, 0.0),
        Point3::new(0.0, 1.0, 0.0),
        Point3::new(0.0, 0.0, 1.0),
    ];
    let t = [[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]];
    let m = weld(&soup(&p, &t), Weld::Exact, &Document::default()).unwrap();
    assert_eq!(m.triangles().len(), 4);
    assert_eq!(m.positions().len(), 4);
    m.check_closed().unwrap();
}
