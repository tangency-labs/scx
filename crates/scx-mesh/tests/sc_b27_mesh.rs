// Written for solidcorex. Apache-2.0.
//! PF3018 B27: SolidCraft's mesh-body tests (`crates/kernel-solidcore/src/tests.rs`,
//! `body_lump_tests.rs`) restated on scx-mesh: a triangle soup welds to a closed
//! [`TriMesh`] with exact counts, its [`faceted`] body measures as the closed form says,
//! points classify against it, and a soup the weld cannot take is refused by name.
//! SolidCraft's mesh body is its own held type (a mesh that the solid ops refuse); scx keeps
//! a mesh a [`TriMesh`] and makes an exact body of it only through [`faceted`].

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::disallowed_methods
)]

use std::collections::BTreeSet;

use scx_bodyq::{PointClass, classify_point};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, RegionId};
use scx_mass::faceted_volume;
use scx_mesh::{Fit, MeshError, MeshRefusal, TriMesh, Weld, faceted, weld};
use scx_num::budget::{Budget, Stop};
use scx_num::math::Affine;
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};

fn doc() -> Document {
    Document::with_resolution(Resolution::DEFAULT)
}

fn body(mesh: &TriMesh) -> Brep {
    let (doc, stop) = (doc(), Stop::new());
    let mut scratch = Scratch::new();
    let settings = Settings::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    faceted(
        mesh,
        Fit {
            deviation: Length::from_mm(1e-3),
        },
        &mut cx,
    )
    .unwrap()
    .made
    .body
}

/// The 10 mm cube as 12 triangles with each corner repeated per triangle, as SolidCraft's
/// test builds it (its corners `c(i)` by the bits of `i`, its sides as quads).
fn cube_soup() -> Vec<[Point3; 3]> {
    let c = |i: u32| {
        Point3::new(
            f64::from(i & 1) * 10.0,
            f64::from((i >> 1) & 1) * 10.0,
            f64::from((i >> 2) & 1) * 10.0,
        )
    };
    let quads = [
        [0, 2, 3, 1],
        [4, 5, 7, 6],
        [0, 1, 5, 4],
        [2, 6, 7, 3],
        [0, 4, 6, 2],
        [1, 3, 7, 5],
    ];
    let mut soup = Vec::new();
    for q in quads {
        for t in [[q[0], q[2], q[1]], [q[0], q[3], q[2]]] {
            soup.push(t.map(c));
        }
    }
    soup
}

/// SolidCraft's cube triangles run clockwise seen from outside (its mesh body orients them
/// on construction); scx's weld takes them counter-clockwise about their outward normal. The
/// same soup, turned.
fn outward(soup: &[[Point3; 3]]) -> Vec<[Point3; 3]> {
    soup.iter().map(|t| [t[0], t[2], t[1]]).collect()
}

fn edges(m: &TriMesh) -> usize {
    let mut e = BTreeSet::new();
    for t in m.triangles() {
        for (a, b) in [(t[0], t[1]), (t[1], t[2]), (t[2], t[0])] {
            e.insert((a.min(b), a.max(b)));
        }
    }
    e.len()
}

/// SolidCraft `mesh_bodies_move_measure_and_refuse_solid_ops`
/// (`crates/kernel-solidcore/src/tests.rs`), its kernel half: the cube's 36 corners weld to
/// 8 vertices, 12 triangles and 18 edges, closed; its faceted body is 1000 mm³ (the closed
/// form), turned or mirrored alike; a corner that is not finite and a triangle with two
/// corners in one place are refused by name. (The refusals of fillet, Boolean and STEP
/// export on a mesh body, and its ray hits, are SolidCraft's held mesh type: scx's ops take
/// only exact bodies, so there is nothing to refuse.)
#[test]
fn mesh_bodies_move_measure_and_refuse_solid_ops() {
    let soup = outward(&cube_soup());
    let m = weld(&soup, Weld::Exact, &doc()).unwrap();
    m.check_closed().unwrap();
    assert_eq!(
        (m.triangles().len(), edges(&m), m.positions().len()),
        (12, 18, 8)
    );
    let v = faceted_volume(&body(&m)).unwrap();
    assert!((v - 1000.0).abs() < 1e-9, "{v}");
    // Turned about z by 0.7 and moved 5 along x; mirrored in x = 0 (each triangle turned
    // back, so it still runs counter-clockwise from outside).
    let turn = Affine::rotation(Point3::ORIGIN, Vec3::Z, 0.7).unwrap();
    let mirror = Affine::reflection(Point3::ORIGIN, Vec3::X).unwrap();
    let shift = Vec3::new(5.0, 0.0, 0.0);
    let turned: Vec<[Point3; 3]> = soup
        .iter()
        .map(|t| t.map(|p| turn.apply(p) + shift))
        .collect();
    let mirrored: Vec<[Point3; 3]> = soup
        .iter()
        .map(|t| [t[0], t[2], t[1]].map(|p| mirror.apply(p)))
        .collect();
    for (how, s) in [("turned", turned), ("mirrored", mirrored)] {
        let m = weld(&s, Weld::Exact, &doc()).unwrap();
        m.check_closed().unwrap();
        let v = faceted_volume(&body(&m)).unwrap();
        assert!((v - 1000.0).abs() < 1e-9, "{how}: {v}");
    }
    let mut nan = soup.clone();
    nan[0][1] = Point3::new(f64::NAN, 0.0, 0.0);
    let e = weld(&nan, Weld::Exact, &doc()).unwrap_err();
    assert!(
        matches!(e, MeshError::Refused(MeshRefusal::NotFinite { .. })),
        "{e:?}"
    );
    let mut collapsed = soup.clone();
    collapsed[0][1] = collapsed[0][0];
    let e = weld(&collapsed, Weld::Exact, &doc()).unwrap_err();
    assert!(
        matches!(e, MeshError::Refused(MeshRefusal::Collapsed { .. })),
        "{e:?}"
    );
    // A single triangle is an open mesh: accepted, and not closed.
    let sheet = weld(
        &[[
            Point3::ORIGIN,
            Point3::new(10.0, 0.0, 0.0),
            Point3::new(0.0, 10.0, 0.0),
        ]],
        Weld::Exact,
        &doc(),
    )
    .unwrap();
    assert!(sheet.check_closed().is_err());
}

/// SolidCraft `points_classify_against_a_mesh_body`
/// (`crates/kernel-solidcore/src/body_lump_tests.rs`): the tetrahedron of the origin and the
/// three 10 mm axis points, as a mesh, holds `(1, 1, 1)`, not `(5, 5, 5)` (beyond its slant
/// face `x + y + z = 10`), and has `(1, 1, 0)` and `(10, 0, 0)` on its boundary.
#[test]
fn points_classify_against_a_mesh_body() {
    let p = [
        Point3::ORIGIN,
        Point3::new(10.0, 0.0, 0.0),
        Point3::new(0.0, 10.0, 0.0),
        Point3::new(0.0, 0.0, 10.0),
    ];
    // SolidCraft's triangles, which already run counter-clockwise from outside.
    let soup: Vec<[Point3; 3]> = [[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]]
        .iter()
        .map(|t| t.map(|k: usize| p[k]))
        .collect();
    let m = weld(&soup, Weld::Exact, &doc()).unwrap();
    m.check_closed().unwrap();
    let b = body(&m);
    let v = faceted_volume(&b).unwrap();
    assert!((v - 1000.0 / 6.0).abs() < 1e-9, "{v}");
    for (q, want) in [
        (Point3::new(1.0, 1.0, 1.0), "inside"),
        (Point3::new(5.0, 5.0, 5.0), "outside"),
        (Point3::new(1.0, 1.0, 0.0), "boundary"),
        (Point3::new(10.0, 0.0, 0.0), "boundary"),
    ] {
        let got = match classify_point(&b, q, &mut Budget::unlimited(), &Stop::new()).unwrap() {
            PointClass::In(r) if r == RegionId::OUTSIDE => "outside",
            PointClass::In(_) => "inside",
            PointClass::On(_) => "boundary",
            other => panic!("{other:?}"),
        };
        assert_eq!(got, want, "{q:?}");
    }
}

/// SolidCraft `packed_mesh_winding_repairs_pairs_and_leaves_non_manifold_edges_alone`
/// (`crates/kernel-solidcore/src/tests.rs`), restated: SolidCraft's display packing drops a
/// triangle with a repeated corner, turns a triangle wound against its neighbour and keeps a
/// fan of three on one edge; scx's weld takes no repair route and refuses each by name
/// ([`MeshRefusal::Collapsed`], [`MeshRefusal::Winding`], [`MeshRefusal::NonManifoldEdge`]),
/// and welds the repaired soup.
#[test]
fn packed_mesh_faults_are_refused_by_name() {
    let p = |x: f64, y: f64, z: f64| Point3::new(x, y, z);
    // The pair sharing the side (1, 0, 0)-(0, 1, 0), wound against each other.
    let quad = [
        [p(0., 0., 0.), p(1., 0., 0.), p(0., 1., 0.)],
        [p(1., 0., 0.), p(0., 1., 0.), p(1., 1., 0.)],
    ];
    let e = weld(&quad, Weld::Exact, &doc()).unwrap_err();
    assert!(
        matches!(e, MeshError::Refused(MeshRefusal::Winding { .. })),
        "{e:?}"
    );
    // Repaired as SolidCraft does: the second turned.
    let fixed = [quad[0], [quad[1][0], quad[1][2], quad[1][1]]];
    let m = weld(&fixed, Weld::Exact, &doc()).unwrap();
    assert_eq!((m.positions().len(), m.triangles().len()), (4, 2));
    // A triangle whose first and second corners are one point (positions 0 and 9).
    let e = weld(
        &[[p(0., 0., 0.), p(0., 0., 0.), p(1., 0., 0.)]],
        Weld::Exact,
        &doc(),
    )
    .unwrap_err();
    assert!(
        matches!(e, MeshError::Refused(MeshRefusal::Collapsed { .. })),
        "{e:?}"
    );
    // Three triangles on the side (10, 0, 0)-(11, 0, 0).
    let fan = [
        [p(10., 0., 0.), p(11., 0., 0.), p(10., 1., 0.)],
        [p(10., 0., 0.), p(11., 0., 0.), p(10., 0., 1.)],
        [p(10., 0., 0.), p(11., 0., 0.), p(10., -1., 0.)],
    ];
    let e = weld(&fan, Weld::Exact, &doc()).unwrap_err();
    assert!(
        matches!(e, MeshError::Refused(MeshRefusal::NonManifoldEdge { .. })),
        "{e:?}"
    );
}
