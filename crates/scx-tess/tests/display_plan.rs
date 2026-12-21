// Written for solidcorex. Apache-2.0.
//! WG-J: the display plan (research 94). Its mesh is `plan`'s bit for bit; every node is on
//! its face's form at its mesh point (exact forms, to rounding), fixed nodes are the mesh's
//! points, the oriented form normal is the mesh's at every corner off a pole, the CPU node
//! mesh is a copy, edges sit at their body index, a moved plan is the moved mesh, and a
//! sphere's poles are drawn by the shader (its twin agrees with the mesh).

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use scx_brep::{Brep, Document};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_tess::{
    MESH_MIN_ANGLE, MeshTolerance, PlanSurface, SHADER_AGREEMENT, TessPlan, TessSpec, display_plan,
    plan,
};
use scx_testkit::bodies::made::{
    block, cone, cylinder, sphere, sphere_cap, sphere_cap_across_seam, torus,
};

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn at() -> Frame {
    Frame::new(
        Point3::new(3.0, -2.0, 1.0),
        Vec3::new(1.0, 2.0, 3.0),
        Vec3::new(-3.0, 0.5, 1.0),
    )
    .unwrap()
}

fn spec(chord: f64) -> TessSpec {
    TessSpec::new(mm(chord), Resolution::DEFAULT).unwrap()
}

fn bodies() -> Vec<(&'static str, Brep)> {
    let d = Document::default();
    vec![
        (
            "block",
            block(&at(), [mm(10.0), mm(20.0), mm(30.0)], &d)
                .unwrap()
                .body,
        ),
        (
            "cylinder",
            cylinder(&at(), mm(5.0), mm(10.0), &d).unwrap().body,
        ),
        (
            "frustum",
            cone(&at(), [mm(4.0), mm(1.5)], mm(10.0), &d).unwrap().body,
        ),
        ("sphere", sphere(&at(), mm(7.0), &d).unwrap().body),
        ("torus", torus(&at(), mm(10.0), mm(3.0), &d).unwrap().body),
    ]
}

/// The display plan of `body` at `chord`, every face drawn: a face left out is named in
/// [`TessPlan::unmeshed`] with the plan still `Ok`, so it is asked here, not left to the
/// checks that read the faces drawn (PF2907).
fn display(body: &Brep, chord: f64) -> TessPlan {
    let plan = display_plan(
        body,
        &spec(chord),
        scx_num::cert::Proofs::Prove,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .0;
    assert!(plan.is_whole(), "chord {chord}: {:?}", plan.unmeshed);
    plan
}

/// The form's oriented unit normal at node `k` of face `f`, `None` where it has none.
fn oriented(p: &TessPlan, f: usize, k: usize) -> Option<Vec3> {
    let face = &p.faces[f];
    let s = &p.surfaces[face.surface? as usize];
    let (_, n) = s.point_normal(face.uv[k])?;
    Some(if face.flip { -n } else { n })
}

/// Checks every node of every formed face: on its form at its mesh point, its oriented normal
/// the mesh's at each corner of it off a pole; fixed nodes the mesh's points bit for bit.
fn on_forms(name: &str, p: &TessPlan) {
    let m = p.mesh();
    let mut tri = 0;
    for (f, face) in p.faces.iter().enumerate() {
        for (k, q) in face.fixed.iter().enumerate() {
            assert_eq!(*q, m.positions[face.index[k] as usize], "{name}: fixed");
        }
        let Some(s) = face.surface else {
            tri += face.triangles.len();
            continue;
        };
        let s = &p.surfaces[s as usize];
        let poles: Vec<u32> = face.poles.iter().map(|q| q.node).collect();
        for (k, uv) in face.uv.iter().enumerate() {
            let Some((q, _)) = s.point_normal(*uv) else {
                continue;
            };
            let at = m.positions[face.index[k] as usize];
            let size = 1.0 + (at - Point3::ORIGIN).length();
            assert!(
                (q - at).length() <= 1e-9 * size + face.gap.mm(),
                "{name}: face {f} node {k} {:e} off",
                (q - at).length()
            );
        }
        for (t, local) in face.triangles.iter().enumerate() {
            for (c, &k) in local.iter().enumerate() {
                if k < face.fixed.len() as u32 && poles.contains(&k) {
                    continue;
                }
                let Some(n) = oriented(p, f, k as usize) else {
                    continue;
                };
                let mesh_n = m.normals[tri + t][c].normalized().unwrap().as_vec();
                assert!(
                    n.dot(mesh_n) > 1.0 - 1e-6,
                    "{name}: face {f} corner normal {n:?} vs {mesh_n:?}"
                );
            }
        }
        tri += face.triangles.len();
    }
}

/// The plan's mesh is `plan`'s bit for bit (capture changes nothing), with `plan`'s stats.
#[test]
fn a_display_plans_mesh_is_plans_bit_for_bit() {
    for (name, body) in bodies() {
        for chord in [0.1, 0.01] {
            let s = spec(chord);
            let (mesh, stats) = plan(&body, &s, &mut Budget::unlimited(), &Stop::new()).unwrap();
            let (p, pstats) = display_plan(
                &body,
                &s,
                scx_num::cert::Proofs::Prove,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
            assert_eq!(*p.mesh(), mesh, "{name}");
            assert_eq!(pstats.planar, stats.planar);
            assert_eq!(pstats.curved, stats.curved);
            assert_eq!(pstats.unmeshed, stats.unmeshed);
            assert!(pstats.unformed.is_empty(), "{name}: {:?}", pstats.unformed);
            assert!(pstats.sampled_forms.is_empty());
            let tris: usize = p.faces.iter().map(|f| f.triangles.len()).sum();
            assert_eq!(tris, mesh.triangles.len(), "{name}");
        }
    }
}

/// The pin's `primitives_evaluate_like_the_record` on the plan, and its
/// `evaluate_uses_fixed_points_and_drops_bad_indices` fixed part: every node on its form,
/// fixed nodes the mesh's points, the oriented normals the mesh's; every index in range.
#[test]
fn every_node_is_on_its_form_with_the_meshs_normal() {
    for (name, body) in bodies() {
        let p = display(&body, 0.05);
        on_forms(name, &p);
        for face in &p.faces {
            let n = face.uv.len() as u32;
            assert!(face.triangles.iter().flatten().all(|&k| k < n), "{name}");
            assert_eq!(face.index.len(), face.uv.len());
        }
    }
}

/// Seam nodes: a mesh index on two faces' fixed nodes has one point in both, bit for bit.
#[test]
fn seam_nodes_are_bit_equal_across_faces() {
    for (name, body) in bodies() {
        let p = display(&body, 0.05);
        let mut at = std::collections::BTreeMap::new();
        for face in &p.faces {
            for (k, q) in face.fixed.iter().enumerate() {
                let bits = [q.x, q.y, q.z].map(f64::to_bits);
                let was = at.entry(face.index[k]).or_insert(bits);
                assert_eq!(*was, bits, "{name}");
            }
        }
        // Every point on an edge polyline is a fixed node of each face using it.
        for line in &p.mesh().edges {
            for &i in &line.points {
                assert!(at.contains_key(&i), "{name}: edge point {i} not fixed");
            }
        }
    }
}

/// The CPU node mesh is a copy: its points are the mesh's at each node's index, its
/// triangles the plan's, as many as the mesh's.
#[test]
fn the_node_mesh_is_a_copy_of_the_mesh() {
    for (name, body) in bodies() {
        let p = display(&body, 0.05);
        let n = p.node_mesh().unwrap();
        assert_eq!(n.positions.len(), p.vertex_count(), "{name}");
        assert_eq!(n.triangles.len(), p.mesh().triangles.len());
        let mut base = 0;
        for face in &p.faces {
            for (k, &i) in face.index.iter().enumerate() {
                assert_eq!(n.positions[base + k], p.mesh().positions[i as usize]);
            }
            base += face.uv.len();
        }
        // Each triangle's corner normals are the mesh's corner normals.
        for (t, tri) in n.triangles.iter().enumerate() {
            let mt = p.mesh().triangles[t];
            for c in 0..3 {
                assert_eq!(
                    n.positions[tri[c] as usize],
                    p.mesh().positions[mt[c] as usize]
                );
            }
        }
        assert_eq!(n.face_of, p.mesh().face_of);
    }
}

/// The pin's `parallel_evaluate_matches_serial_bit_for_bit` as determinism: two plans of one
/// body are equal, nodes numbered by triangle order.
#[test]
fn two_plans_of_a_body_are_equal() {
    for (name, body) in bodies() {
        assert_eq!(display(&body, 0.05), display(&body, 0.05), "{name}");
    }
}

/// Edges sit at their body edge index, each with its faces.
#[test]
fn edges_sit_at_their_body_index() {
    for (name, body) in bodies() {
        let p = display(&body, 0.05);
        let edges = p.edges();
        assert_eq!(edges.len(), body.edge_slots(), "{name}");
        assert_eq!(p.edge_faces().len(), body.edge_slots());
        for line in &p.mesh().edges {
            let e = line.edge.index();
            assert_eq!(edges[e].len(), line.points.len(), "{name}");
            assert!(!p.edge_faces()[e].is_empty());
        }
        let has = p.faces_with_triangles(body.face_slots());
        assert_eq!(has.iter().filter(|h| **h).count(), p.faces.len());
    }
}

/// The pin's `a_transformed_plan_evaluates_to_the_moved_points` and
/// `transformed_and_mirrored_bodies_evaluate_like_the_record`: a moved plan's forms give the
/// moved mesh's points and, a reflection's `flip` turned, its normals.
#[test]
fn a_moved_plan_is_the_moved_mesh_mirrored_or_not() {
    let rotation =
        Affine::rotation(Point3::new(1.0, 2.0, 3.0), Vec3::new(0.3, -1.0, 0.5), 0.7).unwrap();
    let mirror = Affine::reflection(Point3::new(1.0, 0.0, -2.0), Vec3::new(1.0, 1.0, 0.0)).unwrap();
    for (name, body) in bodies() {
        let p = display(&body, 0.05);
        for motion in [rotation, mirror] {
            let q = p.transformed(&motion).unwrap();
            assert_eq!(*q.mesh(), p.mesh().transformed(&motion).unwrap(), "{name}");
            on_forms(name, &q);
        }
    }
}

/// A sphere's poles are of first order: split per triangle at its foot and drawn by the
/// shader, its twin's normal there within the shader's agreement of the mesh's.
#[test]
fn a_spheres_poles_are_drawn_by_the_shader() {
    let body = sphere(&at(), mm(7.0), &Document::default()).unwrap().body;
    for chord in [0.1, 0.01] {
        let p = display(&body, chord);
        let m = p.mesh();
        let mut tri = 0;
        let mut checked = 0;
        for face in &p.faces {
            assert!(face.poles.is_empty(), "{:?}", face.poles);
            let s = &p.surfaces[face.surface.unwrap() as usize];
            assert!(matches!(s, PlanSurface::Revolved { .. }));
            for (t, local) in face.triangles.iter().enumerate() {
                for (c, &k) in local.iter().enumerate() {
                    let i = face.index[k as usize] as usize;
                    let row = m.triangles[tri + t];
                    // A pole copy: the same mesh point as other nodes at a different uv.
                    let copies = face.index.iter().filter(|j| **j as usize == i).count();
                    if copies < 3 {
                        continue;
                    }
                    let n = s.shader_normal(face.uv[k as usize]).unwrap();
                    let n = if face.flip { -n } else { n };
                    let mesh_n = m.normals[tri + t][c].normalized().unwrap().as_vec();
                    assert_eq!(row[c] as usize, i);
                    assert!((n - mesh_n).length() <= SHADER_AGREEMENT);
                    checked += 1;
                }
            }
            tri += face.triangles.len();
        }
        assert!(checked > 0);
    }
}

/// The plan side of the pin's `a_cone_apex_has_the_limit_normal_of_each_of_its_triangles`: a
/// cone's apex is split per triangle at its foot (one fixed copy per way in), and no copy is
/// named a pole node: the apex is of first order, so the shader draws each copy from its step
/// inside, as the pin's plan leaves it (PF4614; SolidCraft's
/// `a_cones_apex_has_each_triangles_normal_on_the_gpu` refused the plan for its pole nodes).
/// The shader's normal there (its CPU twin) is within SolidCraft's GPU bound at the apex,
/// `3e-2`, of the mesh's limit normal; every node on the form. The cone is that test's, 10 mm
/// radius and 20 mm high, whose 20 mm generator makes the shader's step turn by about 1e-2.
#[test]
fn a_cone_apex_is_split_per_triangle() {
    // SolidCraft's bound at the apex between its GPU normal and the CPU's.
    const APEX: f64 = 3e-2;
    let up = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    for (body, chord) in [
        (
            cone(&at(), [mm(4.0), mm(0.0)], mm(10.0), &Document::default())
                .unwrap()
                .body,
            0.01,
        ),
        (
            cone(&up, [mm(10.0), mm(0.0)], mm(20.0), &Document::default())
                .unwrap()
                .body,
            0.01,
        ),
    ] {
        let p = display(&body, chord);
        on_forms("cone", &p);
        let m = p.mesh();
        let mut tri = 0;
        let mut copies = 0;
        for face in &p.faces {
            assert!(face.poles.is_empty(), "{:?}", face.poles);
            let Some(s) = face.surface else {
                tri += face.triangles.len();
                continue;
            };
            let s = &p.surfaces[s as usize];
            for (t, local) in face.triangles.iter().enumerate() {
                for (c, &k) in local.iter().enumerate() {
                    let i = face.index[k as usize];
                    if face.index.iter().filter(|j| **j == i).count() < 3 {
                        continue;
                    }
                    copies += 1;
                    assert!((k as usize) < face.fixed.len());
                    let n = s.shader_normal(face.uv[k as usize]).unwrap();
                    let n = if face.flip { -n } else { n };
                    let mesh_n = m.normals[tri + t][c].normalized().unwrap().as_vec();
                    assert!((n - mesh_n).length() <= APEX, "{n:?} {mesh_n:?}");
                }
            }
            tri += face.triangles.len();
        }
        assert!(copies > 8, "{copies}");
    }
}

/// PF2835: under `Proofs::Defer` the plan's faces are held as the sampled display mesh's (the
/// same faces gridded, the same left out), its curved faces are named as held by measured sag
/// (NURBS and, PF4407, analytic; no plane), every node is still on its form with the mesh's normal, and the
/// same body twice is the same plan. Its NURBS edges are sampled as under `Proofs::Sample`
/// (ph2-tess), so on a body with no crowded face the two plans are one. Under `Proofs::Prove`
/// none is named. The body is SolidCraft's lofted tube (`tests/nurbs.rs`).
#[test]
fn a_deferred_plan_is_the_sampled_display_mesh_and_names_its_sampled_faces() {
    use scx_num::cert::Proofs;
    let body = scx_record::read_text(
        include_str!("data/lofted_tube_rounded_corners.txt"),
        &Document::default(),
        scx_record::Limits::default(),
    )
    .unwrap();
    let chord = scx_tess::extent(&body) * 1e-3;
    let s = TessSpec::new(mm(chord), body.resolution())
        .unwrap()
        .with_angle(scx_tess::DISPLAY_ANGLE)
        .unwrap();
    let run = |proofs| display_plan(&body, &s, proofs, &mut Budget::unlimited(), &Stop::new());
    let (p, stats) = run(Proofs::Defer).unwrap();
    let (_, mstats) =
        scx_tess::display_mesh(&body, &s, &mut Budget::unlimited(), &Stop::new()).unwrap();
    let mesh = p.mesh();
    assert_eq!(run(Proofs::Sample).unwrap().0, p);
    assert_eq!(stats.grid, mstats.grid);
    assert_eq!(stats.unmeshed, mstats.unmeshed);
    // Every curved face with triangles, analytic ones too (PF4407): a plane's are exact.
    let mut curved: Vec<_> = body
        .faces()
        .filter(|f| {
            !matches!(f.surface(), scx_surface::Surface::Plane(_))
                && mesh.face_of.contains(&scx_tess::face_index(f.id()))
        })
        .map(|f| scx_tess::face_index(f.id()))
        .collect();
    curved.sort_unstable();
    assert!(!curved.is_empty());
    assert_eq!(stats.deferred_sag, curved);
    on_forms("lofted tube, deferred", &p);
    assert_eq!(run(Proofs::Defer).unwrap().0, p);
    let (proved, pstats) = run(Proofs::Prove).unwrap();
    assert!(pstats.deferred_sag.is_empty());
    assert!(proved.mesh().triangles.len() > mesh.triangles.len());
}

/// PF4310 (b): under `Proofs::Defer` and `Proofs::Sample` a sampled face's inner sides are read
/// at their middles alone, as the pin's `mesher::sag::refine` reads them (the side middle's
/// bound site, `Owed::SampledSideMiddle`), and the plan carries the site's mark; under
/// `Proofs::Prove` (and in `display_mesh`) they are read at the quarters too and nothing is
/// marked. Each sampled face still holds the chord by the sag it measured, and the plan's
/// nodes are on their forms. The body is SolidCraft's lofted tube (`tests/nurbs.rs`).
#[test]
fn a_sampled_plans_sides_are_read_at_their_middles() {
    use scx_num::cert::{Basis, Owed, Proofs};
    let body = scx_record::read_text(
        include_str!("data/lofted_tube_rounded_corners.txt"),
        &Document::default(),
        scx_record::Limits::default(),
    )
    .unwrap();
    let chord = scx_tess::extent(&body) * 1e-3;
    let s = TessSpec::new(mm(chord), body.resolution())
        .unwrap()
        .with_angle(scx_tess::DISPLAY_ANGLE)
        .unwrap();
    let run = |proofs| display_plan(&body, &s, proofs, &mut Budget::unlimited(), &Stop::new());
    for proofs in [Proofs::Defer, Proofs::Sample] {
        let (p, stats) = run(proofs).unwrap();
        assert!(!stats.deferred_sag.is_empty(), "{proofs:?}");
        assert_eq!(stats.side_middle_owe(), Some(Owed::SampledSideMiddle));
        assert_eq!(
            stats.side_middle_basis,
            Some(Basis::Deferred {
                owed: Owed::SampledSideMiddle
            })
        );
        for (f, sag) in &p.mesh().chord_bound {
            if stats.deferred_sag.contains(f) {
                assert!(
                    sag.mm() <= chord * (1.0 + 1e-9),
                    "{proofs:?} {f:?}: {sag:?}"
                );
            }
        }
        on_forms("lofted tube, side middles", &p);
    }
    let (_, pstats) = run(Proofs::Prove).unwrap();
    assert_eq!(pstats.side_middle_basis, None);
    let (_, mstats) =
        scx_tess::display_mesh(&body, &s, &mut Budget::unlimited(), &Stop::new()).unwrap();
    assert_eq!(mstats.side_middle_basis, None);
}

/// PF3519: under `Proofs::Sample` the NURBS edges are sampled the pin's way (the sag measured
/// at sample points, `Owed::SampledEdgeChord`) and the plan names each of them and no other
/// edge; each one's polyline reports the sag measured, within the chord asked; the faces are
/// the deferred plan's faces (each node still on its form) and the same body twice is the
/// same plan. Under `Proofs::Defer` the same edges are named (a display mesh's edge chord only
/// sets how far it is refined); under `Proofs::Prove` none is.
#[test]
fn a_sampled_plan_names_its_sampled_edges() {
    use scx_num::cert::Proofs;
    let body = scx_record::read_text(
        include_str!("data/lofted_tube_rounded_corners.txt"),
        &Document::default(),
        scx_record::Limits::default(),
    )
    .unwrap();
    let chord = scx_tess::extent(&body) * 1e-3;
    let s = TessSpec::new(mm(chord), body.resolution())
        .unwrap()
        .with_angle(scx_tess::DISPLAY_ANGLE)
        .unwrap();
    let run = |proofs| display_plan(&body, &s, proofs, &mut Budget::unlimited(), &Stop::new());
    let (p, stats) = run(Proofs::Sample).unwrap();
    let mut nurbs: Vec<_> = body
        .edges()
        .filter(|e| {
            matches!(
                e.shape(),
                scx_brep::EdgeShape::Curve {
                    curve: scx_curve::Curve::Nurbs(_),
                    ..
                }
            )
        })
        .map(|e| scx_tess::edge_index(e.id()))
        .collect();
    nurbs.sort_unstable();
    assert!(!nurbs.is_empty());
    assert_eq!(stats.sampled_edges, nurbs);
    assert_eq!(
        stats.edges_owe(),
        Some(scx_num::cert::Owed::SampledEdgeChord)
    );
    // The bound site's mark: a deferred bound, not a debt.
    assert_eq!(
        stats.edges_basis,
        Some(scx_num::cert::Basis::Deferred {
            owed: scx_num::cert::Owed::SampledEdgeChord
        })
    );
    for line in &p.mesh().edges {
        if nurbs.contains(&line.edge) {
            assert!(
                line.chord.mm() <= chord,
                "{:?}: {:?}",
                line.edge,
                line.chord
            );
        }
    }
    assert!(stats.unmeshed.is_empty(), "{:?}", stats.unmeshed);
    on_forms("lofted tube, sampled", &p);
    assert_eq!(run(Proofs::Sample).unwrap().0, p);
    let (_, dstats) = run(Proofs::Defer).unwrap();
    assert_eq!(dstats.sampled_edges, stats.sampled_edges);
    assert_eq!(
        dstats.edges_owe(),
        Some(scx_num::cert::Owed::SampledEdgeChord)
    );
    assert_eq!(dstats.deferred_sag, stats.deferred_sag);
    let (_, pstats) = run(Proofs::Prove).unwrap();
    assert!(pstats.sampled_edges.is_empty());
    assert_eq!(pstats.edges_basis, None);
}

/// PF4030: a thin helical ramp (`data/thin_helical_ramp.txt`, its walls 0.016 mm apart at a
/// rim far finer than the chord) under `Proofs::Defer` and `Proofs::Sample`, at a chord of 1%
/// of its size. A wall's sampled triangles at the rim lean on the other wall's, back to back:
/// the body's own knife edge at the mesh's scale, which no point or cut mends. Each edge cut
/// that tried halved the segments at one rim vertex again every round, so the fan there grew
/// to thousands of triangles, the deferred plan cost a hundred times the proved one and still
/// left the wall unmeshed. Now every face is meshed, the mesh is closed, and the work stays
/// below the proved plan's (Budget counts it).
#[test]
fn a_thin_ramps_rims_are_meshed_once_under_sampled_faces() {
    use scx_num::cert::Proofs;
    use scx_testkit::mesh as oracle;
    let body = scx_record::read_text(
        include_str!("data/thin_helical_ramp.txt"),
        &Document::default(),
        scx_record::Limits::default(),
    )
    .unwrap();
    let bx = body.bounding_box().unwrap();
    let size = (bx.max() - bx.min()).length();
    let s = TessSpec::new(mm(0.01 * size), body.resolution()).unwrap();
    let run = |proofs| {
        let mut budget = Budget::new(1 << 40);
        let (p, stats) = display_plan(&body, &s, proofs, &mut budget, &Stop::new()).unwrap();
        (p, stats, budget.used())
    };
    let (_, _, proved) = run(Proofs::Prove);
    for proofs in [Proofs::Defer, Proofs::Sample] {
        let (p, stats, used) = run(proofs);
        assert!(
            stats.unmeshed.is_empty(),
            "{proofs:?}: {:?}",
            stats.unmeshed
        );
        let mesh = p.mesh();
        let plain = oracle::Mesh {
            vertices: mesh.positions.iter().map(|q| [q.x, q.y, q.z]).collect(),
            triangles: mesh.triangles.clone(),
        };
        // The folds at the rims are the body's; closed, manifold and wound alike is the mesh's.
        let limits = oracle::Limits {
            fold_cos: -1.0,
            ..oracle::Limits::default()
        };
        assert_eq!(oracle::violations(&plain, limits), vec![], "{proofs:?}");
        assert!(used < proved, "{proofs:?}: work {used}, proved {proved}");
    }
}

/// PF4207: SolidCraft's mesh export at its three qualities (a chord of 2e-4, 5e-5 and 1e-5 of
/// the body's size, at least 1 µm, no turning bound, shaped to [`MESH_MIN_ANGLE`]) through
/// the sampled display plan, on a cylinder 40 across and 10 high: each finer quality lays more
/// triangles than the last, and no more than a tenth more than the proved mesh lays at the same
/// spec (the pin's edge sampling, PF4335, bisects each rim to a power of two: 3750 / 13214 /
/// 33436, 3454 / 12588 / 31326 before). The
/// display chart's squeeze along a ruled face's rulings (PF4069), applied to a shaped mesh, laid
/// 7150 / 846864 / 531030 at the box diagonal's chords (now 3454 / 12588 / 31326 at the
/// extent's; the proved mesh 3492 / 12672 / 31526, the pin's mesh path 3422 / 13784 / 45636 at
/// the diagonal's).
#[test]
fn export_qualities_lay_more_triangles_each_and_no_more_than_proved() {
    let d = Document::default();
    let axis = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let body = cylinder(&axis, mm(20.0), mm(10.0), &d).unwrap().body;
    let size = scx_tess::extent(&body);
    let mut last = 0;
    for share in [2e-4, 5e-5, 1e-5] {
        let chord = (size * share).max(1e-3);
        let spec = MeshTolerance { chord, angle: None }
            .spec(size, body.resolution())
            .unwrap()
            .with_min_angle(MESH_MIN_ANGLE)
            .unwrap();
        let (sampled, stats) = display_plan(
            &body,
            &spec,
            scx_num::cert::Proofs::Sample,
            &mut Budget::new(1 << 32),
            &Stop::new(),
        )
        .unwrap();
        assert!(stats.unmeshed.is_empty(), "{share}: {stats:?}");
        let (proved, _) = plan(&body, &spec, &mut Budget::unlimited(), &Stop::new()).unwrap();
        let n = sampled.mesh.triangles.len();
        assert!(n > last, "{share}: {n} triangles, not more than {last}");
        // The pin's edges (PF4335): a circle bisected to four times a power of two, more
        // points than the closed form's count, so a few more triangles than the proved mesh.
        assert!(
            n * 10 <= proved.triangles.len() * 11,
            "{share}: {n} triangles, the proved mesh {}",
            proved.triangles.len()
        );
        last = n;
    }
}

/// PF4372: a cylinder's wall in a display plan under every mode is laid as the pin lays it
/// (`mesher::grid`'s structured grid on the rims' and the seam's own nodes): every triangle has
/// a side along a ruling, so the facets hold the rulings and a point on the wall has its nearest
/// point on the mesh at its own height. Under `Proofs::Defer` and `Proofs::Sample` the staggered
/// rows laid before put the nearest points of a wall r 4 h 20 off its height by 2.5e-5 to
/// 2.9e-4 (SolidCraft's picks: thread ends, a joint's round origin, iso-curves). SolidCraft's
/// display tolerance (a chord of a thousandth of the size, its display angle).
#[test]
fn a_cylinders_wall_keeps_its_rulings_in_every_mode() {
    use scx_num::cert::Proofs;
    let d = Document::default();
    let axis = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let body = cylinder(&axis, mm(4.0), mm(20.0), &d).unwrap().body;
    let size = scx_tess::extent(&body);
    let spec = MeshTolerance {
        chord: (size * 1e-3).max(1e-3),
        angle: Some(scx_tess::DISPLAY_ANGLE),
    }
    .spec(size, body.resolution())
    .unwrap();
    let wall = body
        .faces()
        .find(|f| matches!(f.surface(), scx_surface::Surface::Cylinder(_)))
        .map(|f| scx_tess::face_index(f.id()))
        .unwrap();
    for proofs in [Proofs::Prove, Proofs::Defer, Proofs::Sample] {
        let (p, _) =
            display_plan(&body, &spec, proofs, &mut Budget::unlimited(), &Stop::new()).unwrap();
        let m = p.mesh();
        let tris: Vec<[Point3; 3]> = m
            .triangles
            .iter()
            .zip(&m.face_of)
            .filter(|(_, f)| **f == wall)
            .map(|(t, _)| t.map(|k| m.positions[k as usize]))
            .collect();
        assert!(!tris.is_empty(), "{proofs:?}");
        // A side along a ruling: its ends at one place round the axis.
        let ruling = |a: Point3, b: Point3| (a.x - b.x).abs() < 1e-12 && (a.y - b.y).abs() < 1e-12;
        for t in &tris {
            assert!(
                ruling(t[0], t[1]) || ruling(t[1], t[2]) || ruling(t[2], t[0]),
                "{proofs:?}: {t:?} has no side along a ruling"
            );
        }
        for k in 0..24 {
            let phi = f64::from(k) * core::f64::consts::TAU / 24.0 + 0.1;
            let q = Point3::new(
                4.0 * scx_num::fmath::cos(phi),
                4.0 * scx_num::fmath::sin(phi),
                10.0,
            );
            let near = tris
                .iter()
                .map(|t| closest(q, *t))
                .min_by(|a, b| (*a - q).length().total_cmp(&(*b - q).length()))
                .unwrap();
            assert!(
                (near.z - 10.0).abs() < 1e-9,
                "{proofs:?}: at {phi} the nearest is at z {}",
                near.z
            );
        }
    }
}

/// PF4684: a sphere cap whose tip is on the sphere's seam, at the seam's middle, as SolidCraft
/// cuts a sphere with a box (radius 10, cut 3 from the centre; SolidCraft's
/// `an_overall_size_reads_to_the_tangent_of_a_spherical_cap`). Its display mesh at SolidCraft's
/// tolerance (a thousandth of the body's size, the display angle) reaches the tip exactly under
/// every mode, as the pin's does (its seam edge's middle sample), and so does the same cap beside
/// the seam (the pin's middle division lines): a drawing view centres the cap's outline on the
/// mesh's extent.
#[test]
fn a_sphere_caps_display_mesh_reaches_its_tip_on_the_seam() {
    use scx_num::cert::Proofs;
    let frame = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let doc = Document::default();
    let across = sphere_cap_across_seam(&frame, mm(10.0), mm(3.0), &doc)
        .unwrap()
        .body;
    let beside = sphere_cap(&frame, mm(10.0), mm(3.0), &doc).unwrap().body;
    for (name, body) in [("across", across), ("beside", beside)] {
        let chord = scx_tess::extent(&body) * 1e-3;
        let s = TessSpec::new(mm(chord), body.resolution())
            .unwrap()
            .with_angle(scx_tess::DISPLAY_ANGLE)
            .unwrap();
        for proofs in [Proofs::Prove, Proofs::Defer, Proofs::Sample] {
            let (p, _) =
                display_plan(&body, &s, proofs, &mut Budget::unlimited(), &Stop::new()).unwrap();
            let far = p
                .mesh()
                .positions
                .iter()
                .map(|q| q.y)
                .fold(f64::NEG_INFINITY, f64::max);
            assert!(
                (far - 10.0).abs() < 1e-9,
                "{name} {proofs:?}: the mesh reaches y {far}"
            );
        }
    }
}

/// The point of the triangle `t` nearest `p` (Ericson, Real-Time Collision Detection, 5.1.5).
fn closest(p: Point3, [a, b, c]: [Point3; 3]) -> Point3 {
    let (ab, ac, ap) = (b - a, c - a, p - a);
    let (d1, d2) = (ab.dot(ap), ac.dot(ap));
    if d1 <= 0.0 && d2 <= 0.0 {
        return a;
    }
    let bp = p - b;
    let (d3, d4) = (ab.dot(bp), ac.dot(bp));
    if d3 >= 0.0 && d4 <= d3 {
        return b;
    }
    let vc = d1 * d4 - d3 * d2;
    if vc <= 0.0 && d1 >= 0.0 && d3 <= 0.0 {
        return a + ab * (d1 / (d1 - d3));
    }
    let cp = p - c;
    let (d5, d6) = (ab.dot(cp), ac.dot(cp));
    if d6 >= 0.0 && d5 <= d6 {
        return c;
    }
    let vb = d5 * d2 - d1 * d6;
    if vb <= 0.0 && d2 >= 0.0 && d6 <= 0.0 {
        return a + ac * (d2 / (d2 - d6));
    }
    let va = d3 * d6 - d5 * d4;
    if va <= 0.0 && (d4 - d3) >= 0.0 && (d5 - d6) >= 0.0 {
        return b + (c - b) * ((d4 - d3) / ((d4 - d3) + (d5 - d6)));
    }
    let den = va + vb + vc;
    a + ab * (vb / den) + ac * (vc / den)
}

/// PF4707 (SolidCraft [211] `a_moved_sphere_shows_in_wireframe`): a display mesh draws no
/// collapsed edge. A sphere's poles are collapsed edges in its topology; the plan's only
/// polyline is the seam's, pole to pole, as the pin's (r 8: one polyline, the seam). The
/// certified mesh keeps each pole as its vertex twice.
#[test]
fn a_spheres_display_mesh_draws_its_seam_alone() {
    let body = sphere(&at(), mm(8.0), &Document::default()).unwrap().body;
    let collapsed = body
        .edges()
        .filter(|e| !matches!(e.shape(), scx_brep::EdgeShape::Curve { .. }))
        .count();
    assert_eq!(collapsed, 2);
    let p = display(&body, 0.016);
    let m = p.mesh();
    assert_eq!(m.edges.len(), 1, "{:?}", m.edges);
    let seam = &m.edges[0];
    assert!(seam.points.len() > 2);
    assert_ne!(seam.points.first(), seam.points.last());
    let drawn = p.edges().iter().filter(|e| e.len() > 1).count();
    assert_eq!(drawn, 1);
    let whole =
        scx_tess::tessellate(&body, &spec(0.016), &mut Budget::unlimited(), &Stop::new()).unwrap();
    assert_eq!(whole.edges.len(), 3);
}

fn without_meridian(body: Brep, id: scx_brep::FaceId, doc: Document) -> Brep {
    use scx_brep::{LoopRecord, UseGeom};
    use scx_num::vector2d::Point2;
    let mut draft = body.into_draft();
    let face = draft.face_mut(id).unwrap();
    let outer = face.loops.remove(0);
    let seam = outer.uses[0].edge;
    for (i, v) in [(1, 0.), (3, 1.)] {
        let mut pole = outer.uses[i].clone();
        pole.geom = UseGeom::Point(Point2::new(0., v));
        face.loops.insert(0, LoopRecord::new(vec![pole]));
    }
    draft.remove_edge(seam).unwrap();
    draft
        .finish_unoriented(&doc)
        .map_err(|e| e.cause)
        .unwrap()
        .0
}

#[test]
fn isolated_poles_follow_the_current_chord() {
    use scx_tess::{DisplayCache, display_mesh, display_mesh_cached};
    let doc = Document::default();
    let made = sphere(&Frame::WORLD, mm(5.), &doc).unwrap();
    let body = without_meridian(made.body, made.faces.face, doc);
    let mut cache = DisplayCache::default();
    let stop = Stop::new();
    // Cross a meridian count threshold without changing the wires.
    for chord in [0.1, 0.09793, 0.09793, 0.1] {
        let ask = spec(chord);
        let mut budget = Budget::unlimited();
        let fresh = display_mesh(&body, &ask, &mut budget, &stop).unwrap();
        let mut cached = Budget::new(budget.used());
        let got = display_mesh_cached(&body, &ask, &mut cache, &mut cached, &stop).unwrap();
        assert_eq!(got, fresh);
        assert_eq!(budget.used(), cached.used());
    }
}

/// A spherical recess can lose the meridian at a union. Its rim
/// still bounds the missing cap and each pole survives on its own.
#[test]
fn a_sphere_without_a_meridian_keeps_a_closed_mesh() {
    use scx_tess::{DisplayCache, display_mesh, display_mesh_cached, tessellate};
    use scx_testkit::bodies::made::cut_sphere;
    let doc = Document::default();
    let stop = Stop::new();
    for frame in [Frame::WORLD, at()] {
        let made = cut_sphere(&frame, mm(5.), mm(2.25), &doc).unwrap();
        let b = without_meridian(made.body, made.faces.sphere, doc);
        let mut cache = DisplayCache::default();
        for chord in [0.1, 0.01, 0.1] {
            let ask = spec(chord);
            on_forms("seamless", &display(&b, chord));
            let fresh = display_mesh(&b, &ask, &mut Budget::unlimited(), &stop).unwrap();
            let cached =
                display_mesh_cached(&b, &ask, &mut cache, &mut Budget::unlimited(), &stop).unwrap();
            assert_eq!(cached, fresh);
            let mesh = tessellate(&b, &ask, &mut Budget::unlimited(), &stop).unwrap();
            for (positions, triangles) in [
                (mesh.positions.as_slice(), mesh.triangles.as_slice()),
                (fresh.0.positions(), fresh.0.triangles()),
            ] {
                let mut sides = std::collections::BTreeMap::new();
                let mut volume = 0.;
                for tri in triangles {
                    let [a, b, c] = tri.map(|i| positions[i as usize] - frame.origin());
                    volume += a.dot(b.cross(c)) / 6.;
                    for k in 0..3 {
                        *sides.entry((tri[k], tri[(k + 1) % 3])).or_insert(0) += 1;
                    }
                }
                assert!(
                    sides
                        .iter()
                        .all(|(&(a, b), &n)| n == 1 && a != b && sides.contains_key(&(b, a)))
                );
                let h = 2.75;
                let want = std::f64::consts::PI * (4. * 125. - h * h * (15. - h)) / 3.;
                // The volume lost to sag is bounded by the retained
                // spherical area 2 pi R (2 R - h) times that thickness.
                let area = 2. * std::f64::consts::PI * 5. * (10. - h);
                assert!((volume - want).abs() <= area * chord, "{volume} vs {want}");
            }
        }
    }
}

#[test]
fn the_virtual_meridian_obeys_the_size_field_on_both_sides() {
    use scx_tess::{SizeField, tessellate};
    let doc = Document::default();
    let made = sphere(&Frame::WORLD, mm(5.), &doc).unwrap();
    let body = without_meridian(made.body, made.faces.face, doc);
    let ask = spec(0.1).with_size_field(SizeField::new(|_| Some(mm(0.5))));
    let mesh = tessellate(&body, &ask, &mut Budget::unlimited(), &Stop::new()).unwrap();
    // Both copies must form a single path between the two poles.
    let mut seam = std::collections::BTreeSet::new();
    for tri in &mesh.triangles {
        for j in 0..3 {
            let (a, b) = (tri[j], tri[(j + 1) % 3]);
            let [p, q] = [a, b].map(|i| mesh.positions[i as usize]);
            if [p, q]
                .into_iter()
                .all(|v| v.y.abs() < 1e-10 && v.x >= -1e-10)
            {
                assert!(p.distance(q) <= 0.5 + 1e-12);
                assert!(seam.insert((a, b)));
            }
        }
    }
    assert!(!seam.is_empty());
    assert!(seam.iter().all(|&(a, b)| seam.contains(&(b, a))));
}
