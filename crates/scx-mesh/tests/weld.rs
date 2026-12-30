// Written for solidcorex. Apache-2.0.
//! `weld` and the manifold check (research 78 ME1): the closed polyhedra (tetrahedron,
//! cube, octahedron) welded exactly from their soups with the closed forms' vertex and
//! triangle counts; a soup with perturbed duplicates welded within a distance to the first
//! corners' points; both welds idempotent and their classes independent of the soup's
//! order; near misses kept as distinct vertices; single-precision duplicates joined within
//! a distance and not exactly; and each refusal (a cluster wider than twice the distance, a
//! collapsed triangle, non-manifold edge and vertex, winding, not finite, a distance below
//! the resolution) naming its vertex, edge, triangle or corner, and an open mesh telling
//! its edge.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_brep::Document;
use scx_mesh::{MeshError, MeshRefusal, TriMesh, TriangleId, Weld, weld};
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::Point3;

const fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3 { x, y, z }
}

fn doc() -> Document {
    Document::with_resolution(Resolution::DEFAULT)
}

fn exact(s: &[[Point3; 3]]) -> Result<TriMesh, MeshError> {
    weld(s, Weld::Exact, &doc())
}

fn within(s: &[[Point3; 3]], d: f64) -> Result<TriMesh, MeshError> {
    weld(s, Weld::Within(Length::from_mm(d)), &doc())
}

fn soup(points: &[Point3], tris: &[[usize; 3]]) -> Vec<[Point3; 3]> {
    tris.iter()
        .map(|t| [points[t[0]], points[t[1]], points[t[2]]])
        .collect()
}

/// The soup of a mesh's own triangles.
fn soup_of(mesh: &TriMesh) -> Vec<[Point3; 3]> {
    let at = |v: scx_mesh::VertexId| mesh.positions()[v.index()];
    mesh.triangles()
        .iter()
        .map(|t| [at(t[0]), at(t[1]), at(t[2])])
        .collect()
}

fn refusal(r: Result<TriMesh, MeshError>) -> MeshRefusal {
    match r {
        Err(MeshError::Refused(why)) => why,
        Err(other) => panic!("not a refusal: {other}"),
        Ok(w) => panic!("welded: {w:?}"),
    }
}

const TETRA: [Point3; 4] = [
    p(0.0, 0.0, 0.0),
    p(1.0, 0.0, 0.0),
    p(0.0, 1.0, 0.0),
    p(0.0, 0.0, 1.0),
];
const TETRA_TRIS: [[usize; 3]; 4] = [[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]];

/// The unit cube's corners by bits `x + 2y + 4z`, and its twelve triangles outward.
fn cube() -> ([Point3; 8], [[usize; 3]; 12]) {
    let c = |i: usize| p((i & 1) as f64, ((i >> 1) & 1) as f64, ((i >> 2) & 1) as f64);
    let corners = [c(0), c(1), c(2), c(3), c(4), c(5), c(6), c(7)];
    let tris = [
        [0, 2, 3],
        [0, 3, 1], // z = 0, normal -z
        [4, 5, 7],
        [4, 7, 6], // z = 1
        [0, 1, 5],
        [0, 5, 4], // y = 0
        [2, 6, 7],
        [2, 7, 3], // y = 1
        [0, 4, 6],
        [0, 6, 2], // x = 0
        [1, 3, 7],
        [1, 7, 5], // x = 1
    ];
    (corners, tris)
}

const OCTA: [Point3; 6] = [
    p(1.0, 0.0, 0.0),
    p(-1.0, 0.0, 0.0),
    p(0.0, 1.0, 0.0),
    p(0.0, -1.0, 0.0),
    p(0.0, 0.0, 1.0),
    p(0.0, 0.0, -1.0),
];
const OCTA_TRIS: [[usize; 3]; 8] = [
    [0, 2, 4],
    [2, 1, 4],
    [1, 3, 4],
    [3, 0, 4],
    [2, 0, 5],
    [1, 2, 5],
    [3, 1, 5],
    [0, 3, 5],
];

fn closed(points: &[Point3], tris: &[[usize; 3]], vertices: usize) {
    let s = soup(points, tris);
    let m = exact(&s).unwrap();
    assert_eq!(m.positions().len(), vertices);
    assert_eq!(m.triangles().len(), tris.len());
    assert_eq!(m.check_closed(), Ok(()));
    // Euler: V - E + F = 2 with E = 3F/2.
    assert_eq!(2 * vertices, 4 + tris.len());
    // Within a distance, corners a unit apart stay apart: the same mesh.
    assert_eq!(within(&s, 1.0e-3).unwrap(), m);
}

#[test]
fn the_closed_polyhedra_weld_to_their_vertices() {
    closed(&TETRA, &TETRA_TRIS, 4);
    let (corners, tris) = cube();
    closed(&corners, &tris, 8);
    closed(&OCTA, &OCTA_TRIS, 6);
}

#[test]
fn vertices_are_numbered_and_placed_by_first_corner() {
    let m = exact(&soup(&TETRA, &TETRA_TRIS)).unwrap();
    // First corners in soup order: 0, 2, 1, then 3.
    assert_eq!(m.positions(), &[TETRA[0], TETRA[2], TETRA[1], TETRA[3]]);
    let ids: Vec<[usize; 3]> = m
        .triangles()
        .iter()
        .map(|t| t.map(scx_mesh::VertexId::index))
        .collect();
    assert_eq!(ids, [[0, 1, 2], [0, 2, 3], [0, 3, 1], [2, 1, 3]]);
    // A negative zero is zero.
    let mut s = soup(&TETRA, &TETRA_TRIS);
    s[1][0].x = -0.0;
    assert_eq!(exact(&s).unwrap().positions().len(), 4);
}

/// A small deterministic offset in `[-1, 1]` per corner and axis.
fn jitter(i: usize, axis: usize) -> f64 {
    let h = (i as u64 * 3 + axis as u64 + 1).wrapping_mul(0x9E37_79B9_7F4A_7C15);
    ((h >> 11) as f64 / (1_u64 << 53) as f64) * 2.0 - 1.0
}

/// The cube's soup, every corner but the first moved up to `d / 4` on each axis: each
/// class's diameter within `d / 2 * sqrt(3)`, under `d`.
fn jittered_cube(d: f64) -> Vec<[Point3; 3]> {
    let (corners, tris) = cube();
    let mut s = soup(&corners, &tris);
    for (i, q) in s.iter_mut().flatten().enumerate().skip(1) {
        let e = d / 4.0;
        *q = p(
            q.x + e * jitter(i, 0),
            q.y + e * jitter(i, 1),
            q.z + e * jitter(i, 2),
        );
    }
    s
}

#[test]
fn perturbed_duplicates_weld_within_a_distance_to_the_first_corners_points() {
    let d = 1.0e-3;
    let s = jittered_cube(d);
    // Exactly, nothing joins: 36 corners, 36 vertices, every triangle alone.
    assert_eq!(exact(&s).unwrap().positions().len(), 36);
    let m = within(&s, d).unwrap();
    assert_eq!(m.positions().len(), 8);
    assert_eq!(m.check_closed(), Ok(()));
    // Each vertex at its class's first corner's point, bit for bit.
    let flat: Vec<Point3> = s.iter().flatten().copied().collect();
    for (k, t) in m.triangles().iter().enumerate() {
        for (c, v) in t.iter().enumerate() {
            let r = flat[3 * k + c];
            let first = flat
                .iter()
                .position(|q| {
                    (q.x - r.x).abs() < d && (q.y - r.y).abs() < d && (q.z - r.z).abs() < d
                })
                .unwrap();
            assert_eq!(m.positions()[v.index()], flat[first]);
        }
    }
    // Idempotent: its own soup welds to the same mesh, within the distance or exactly.
    assert_eq!(within(&soup_of(&m), d).unwrap(), m);
    assert_eq!(exact(&soup_of(&m)).unwrap(), m);
}

/// Whether corners `i` and `j` of the soup are one vertex.
fn same(m: &TriMesh, i: usize, j: usize) -> bool {
    let v = |k: usize| m.triangles()[k / 3][k % 3];
    v(i) == v(j)
}

#[test]
fn a_reordered_soup_has_the_same_classes() {
    let d = 1.0e-3;
    let s = jittered_cube(d);
    // Triangles reversed, each one's corners rotated: corner k of triangle t goes to
    // corner (k + 1) % 3 of triangle n - 1 - t.
    let n = s.len();
    let moved = |k: usize| 3 * (n - 1 - k / 3) + (k % 3 + 1) % 3;
    let mut r = vec![[p(0.0, 0.0, 0.0); 3]; n];
    for k in 0..3 * n {
        r[moved(k) / 3][moved(k) % 3] = s[k / 3][k % 3];
    }
    let (a, b) = (within(&s, d).unwrap(), within(&r, d).unwrap());
    for i in 0..3 * n {
        for j in 0..3 * n {
            assert_eq!(same(&a, i, j), same(&b, moved(i), moved(j)));
        }
    }
    let (a, b) = (exact(&s).unwrap(), exact(&r).unwrap());
    for i in 0..3 * n {
        for j in 0..3 * n {
            assert_eq!(same(&a, i, j), same(&b, moved(i), moved(j)));
        }
    }
}

#[test]
fn a_near_miss_is_kept_as_its_own_vertex() {
    let d = 1.0e-3;
    let mut s = soup(&TETRA, &TETRA_TRIS);
    // The last triangle's apex, two distances off: not joined, not refused.
    s[3][2] = p(0.0, 0.0, 1.0 + 2.0 * d);
    let m = within(&s, d).unwrap();
    assert_eq!(m.positions().len(), 5);
    let Err(MeshError::Refused(MeshRefusal::OpenEdge { a, b })) = m.check_closed() else {
        panic!("closed");
    };
    // Vertex 3 is the apex (first in triangle 1); the lowest lone edge is 1-3.
    assert_eq!((a.index(), b.index()), (3, 1));
}

#[test]
fn single_precision_duplicates_join_within_a_distance_not_exactly() {
    // A cube near 1000 whose odd corners were computed differently and rounded to single
    // precision: a unit or two of it apart (6.1e-5 there).
    let (corners, tris) = cube();
    let place = |q: Point3| p(1000.1 + 10.0 * q.x, -500.3 + 10.0 * q.y, 250.7 + 10.0 * q.z);
    let f32_of = |v: f64| f64::from(v as f32);
    let mut s: Vec<[Point3; 3]> = soup(&corners, &tris)
        .into_iter()
        .map(|t| {
            t.map(place)
                .map(|q| p(f32_of(q.x), f32_of(q.y), f32_of(q.z)))
        })
        .collect();
    for (i, q) in s.iter_mut().flatten().enumerate() {
        if i % 2 == 1 {
            let nudge = |v: f64| f32_of(v * (1.0 + 1.0e-7));
            *q = p(nudge(q.x), nudge(q.y), nudge(q.z));
        }
    }
    if let Ok(m) = exact(&s) {
        assert!(m.positions().len() > 8);
    }
    let m = within(&s, 1.0e-3).unwrap();
    assert_eq!(m.positions().len(), 8);
    assert_eq!(m.check_closed(), Ok(()));
}

#[test]
fn a_cluster_wider_than_twice_the_distance_is_refused_by_its_vertex() {
    let d = 1.0e-3;
    // Corner 0 of each triangle on a line 0.9 d apart, the others far and distinct.
    let chain = |k: usize| {
        let x = 0.9 * d * k as f64;
        [
            p(x, 0.0, 0.0),
            p(x, 10.0 + k as f64, 0.0),
            p(x, 0.0, 10.0 + k as f64),
        ]
    };
    let three: Vec<_> = (0..3).map(chain).collect(); // diameter 1.8 d: one class
    let why = refusal(within(&three, d));
    assert!(matches!(why, MeshRefusal::NonManifoldVertex { vertex } if vertex.index() == 0));
    let four: Vec<_> = (0..4).map(chain).collect(); // 2.7 d: too wide
    let MeshRefusal::ClusterTooWide { vertex } = refusal(within(&four, d)) else {
        panic!();
    };
    assert_eq!(vertex.index(), 0);
}

/// Every order of `0..n`.
fn orders(n: usize) -> Vec<Vec<usize>> {
    if n == 0 {
        return vec![Vec::new()];
    }
    let put = |o: Vec<usize>| {
        (0..n).map(move |at| {
            let mut o = o.clone();
            o.insert(at, n - 1);
            o
        })
    };
    orders(n - 1).into_iter().flat_map(put).collect()
}

/// A tetrahedron whose three triangles at the apex have it at 0, 0.0009 and 0.0018 along x (issue 704).
/// Within 0.001 the first and the last are joined by the one between them alone, so a weld that looked
/// at one corner after the other would part them in some orders of the triangles. In each of the 24, and with
/// the three places dealt out in each way, it is one vertex, at the place of the corner that comes first, and
/// the mesh is closed. Welded exactly the three stay apart and the mesh is open.
#[test]
fn a_chain_of_three_corners_is_one_vertex_in_every_order_of_the_triangles() {
    let d = 1.0e-3;
    for places in orders(3) {
        let mut s = soup(&TETRA, &TETRA_TRIS);
        let apexes = s.iter_mut().flatten().filter(|q| **q == TETRA[3]);
        let mut seen = 0;
        for (q, k) in apexes.zip(&places) {
            q.x += 0.0009 * *k as f64;
            seen += 1;
        }
        assert_eq!(seen, 3);
        let order = orders(4);
        assert_eq!(order.len(), 24);
        for order in order {
            let what = format!("{places:?}, {order:?}");
            let turned: Vec<_> = order.iter().map(|&t| s[t]).collect();
            let m = within(&turned, d).unwrap();
            assert_eq!(m.positions().len(), 4, "{what}");
            assert_eq!(m.check_closed(), Ok(()), "{what}");
            let high = |q: &&Point3| q.z > 0.5;
            let first = turned.iter().flatten().find(high).unwrap();
            let apex: Vec<_> = m.positions().iter().filter(high).collect();
            assert_eq!(apex, [first], "{what}");
            let apart = exact(&turned).unwrap();
            assert_eq!(apart.positions().len(), 6, "{what}");
            assert!(apart.check_closed().is_err(), "{what}");
        }
    }
}

#[test]
fn a_collapsed_triangle_is_refused_by_it() {
    let d = 1.0e-3;
    let mut s = soup(&TETRA, &TETRA_TRIS);
    s.insert(2, [TETRA[1], p(1.0 + d / 2.0, 0.0, 0.0), TETRA[2]]);
    let MeshRefusal::Collapsed { triangle } = refusal(within(&s, d)) else {
        panic!();
    };
    assert_eq!(triangle.index(), 2);
    // Exactly, a sliver alone keeps its own corner.
    let sliver = [[TETRA[1], p(1.0 + d / 2.0, 0.0, 0.0), TETRA[2]]];
    assert_eq!(exact(&sliver).unwrap().positions().len(), 3);
    assert!(matches!(
        refusal(within(&sliver, d)),
        MeshRefusal::Collapsed { triangle } if triangle.index() == 0
    ));
}

#[test]
fn two_sheets_at_one_vertex_are_refused_by_it() {
    let mut points = TETRA.to_vec();
    points.extend([p(0.0, 0.0, -1.0), p(-1.0, 0.0, 0.0), p(0.0, -1.0, 0.0)]);
    // A second tetrahedron sharing only vertex 0.
    let mut tris = TETRA_TRIS.to_vec();
    tris.extend([[0, 5, 6], [0, 6, 4], [0, 4, 5], [4, 6, 5]]);
    let why = refusal(exact(&soup(&points, &tris)));
    let MeshRefusal::NonManifoldVertex { vertex } = why else {
        panic!("{why:?}");
    };
    assert_eq!(vertex.index(), 0);
}

#[test]
fn an_edge_of_three_triangles_is_refused_by_it() {
    let points = [
        p(0.0, 0.0, 0.0),
        p(1.0, 0.0, 0.0),
        p(0.0, 1.0, 0.0),
        p(0.0, -1.0, 0.0),
        p(0.0, 0.0, 1.0),
    ];
    let why = refusal(exact(&soup(&points, &[[0, 1, 2], [1, 0, 3], [0, 1, 4]])));
    let MeshRefusal::NonManifoldEdge { a, b } = why else {
        panic!("{why:?}");
    };
    assert_eq!((a.index(), b.index()), (0, 1));
}

#[test]
fn a_flipped_or_repeated_triangle_is_refused_by_it() {
    let mut tris = TETRA_TRIS;
    tris[3] = [1, 3, 2];
    let why = refusal(exact(&soup(&TETRA, &tris)));
    let MeshRefusal::Winding { triangle } = why else {
        panic!("{why:?}");
    };
    assert_eq!(triangle.index(), 3);
    // A triangle repeated alone: each edge run twice the same way. (In a closed mesh a
    // repeat makes its edges three triangles', refused as non-manifold edges.)
    let why = refusal(exact(&soup(&TETRA, &[[0, 1, 2], [0, 1, 2]])));
    let MeshRefusal::Winding { triangle } = why else {
        panic!("{why:?}");
    };
    assert_eq!(triangle.index(), 1);
}

#[test]
fn an_open_mesh_welds_and_says_where_it_opens() {
    let m = exact(&soup(&TETRA, &TETRA_TRIS[..3])).unwrap();
    // Vertices 0, 2, 1, 3 become 0, 1, 2, 3; the missing face is (2, 1, 3) in ids, so the
    // lone edges are 1-2, 2-3 and 1-3; the lowest is 1-2, which triangle 0 runs 1 to 2.
    let Err(MeshError::Refused(MeshRefusal::OpenEdge { a, b })) = m.check_closed() else {
        panic!("closed");
    };
    assert_eq!((a.index(), b.index()), (1, 2));
}

#[test]
fn a_corner_not_finite_or_a_distance_below_the_resolution_is_refused() {
    let mut s = soup(&TETRA, &TETRA_TRIS);
    s[1][2].y = f64::NAN;
    let MeshRefusal::NotFinite { at } = refusal(exact(&s)) else {
        panic!();
    };
    assert_eq!((at.triangle.index(), at.corner), (1, 2));
    let s = soup(&TETRA, &TETRA_TRIS);
    for bad in [1.0e-6, 0.0, -1.0, f64::NAN, f64::INFINITY] {
        assert_eq!(refusal(within(&s, bad)), MeshRefusal::WeldBelowResolution);
    }
    // At the resolution itself, accepted.
    assert!(within(&s, Resolution::DEFAULT.zone().mm()).is_ok());
}

/// The six-vertex projective plane (the pin's `mesh_winding_cannot_close_a_nonorientable_surface`):
/// every edge belongs to two triangles, yet no winding makes every pair of uses opposite, so
/// the soup is refused by name for its winding and no closed mesh is made of it. A closed
/// surface that is not orientable bounds no volume.
#[test]
fn a_nonorientable_closed_surface_is_refused_for_its_winding() {
    let tris = [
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
    let points = [
        p(1.0, 0.0, 0.0),
        p(0.0, 1.0, 0.0),
        p(0.0, 0.0, 1.0),
        p(-1.0, 0.0, 0.0),
        p(0.0, -1.0, 0.0),
        p(0.0, 0.0, -1.0),
    ];
    let e = exact(&soup(&points, &tris)).unwrap_err();
    assert!(
        matches!(e, MeshError::Refused(MeshRefusal::Winding { .. })),
        "{e:?}"
    );
}

/// The pin's fin: two opposite triangles on one side of a closed tetrahedron, ahead of its own
/// triangles and among them. Both go, with the vertex they alone are on.
#[test]
fn a_fin_is_taken_out_and_named() {
    let clean = exact(&soup(&TETRA, &TETRA_TRIS)).unwrap();
    assert!(clean.fins().is_empty());
    let mut points = TETRA.to_vec();
    points.push(p(0.5, -1.0, 0.0));
    for at in [[0, 0], [1, 4], [4, 5]] {
        let mut tris = TETRA_TRIS.to_vec();
        tris.insert(at[0], [0, 1, 4]);
        tris.insert(at[1], [1, 0, 4]);
        let w = exact(&soup(&points, &tris)).unwrap();
        let named: Vec<_> = tris
            .iter()
            .enumerate()
            .filter(|(_, t)| t.contains(&4))
            .map(|(i, _)| i)
            .collect();
        assert_eq!(w.fins().len(), 1);
        assert_eq!(w.fins()[0].map(TriangleId::index).to_vec(), named);
        assert_eq!(soup_of(&w), soup(&TETRA, &TETRA_TRIS));
        assert_eq!(w.positions().len(), 4);
        w.check_closed().unwrap();
    }
}

/// What is left once a fin goes is checked as any mesh is, and named as it lies in the soup: the
/// fin is first, so the tetrahedron's triangle `i` is the soup's `i + 2`.
#[test]
fn a_mesh_still_bad_without_its_fin_is_refused_by_its_place_in_the_soup() {
    let mut points = TETRA.to_vec();
    points.push(p(0.5, -1.0, 0.0));
    let with = |rest: &[[usize; 3]]| {
        let fin = [[0, 1, 4], [1, 0, 4]];
        exact(&soup(&points, &[&fin[..], rest].concat()))
    };
    // The last triangle turned over: it runs the side it shares with the first the same way.
    let mut turned = TETRA_TRIS;
    turned[3].swap(1, 2);
    assert!(matches!(
        refusal(with(&turned)),
        MeshRefusal::Winding { triangle } if triangle.index() == 5
    ));
    // A triangle given twice the same way is no fin: three triangles on each of its sides.
    let mut twice = TETRA_TRIS.to_vec();
    twice.push(TETRA_TRIS[0]);
    assert!(matches!(
        refusal(with(&twice)),
        MeshRefusal::NonManifoldEdge { .. }
    ));
    // One missing: open, and said so.
    let open = with(&TETRA_TRIS[1..]).unwrap();
    assert!(matches!(
        open.check_closed(),
        Err(MeshError::Refused(MeshRefusal::OpenEdge { .. }))
    ));
}
