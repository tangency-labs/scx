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
use scx_tess::{PlanSurface, SHADER_AGREEMENT, TessPlan, TessSpec, display_plan, plan};
use scx_testkit::bodies::made::{block, cone, cylinder, sphere, torus};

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
            assert!(matches!(s, PlanSurface::Nurbs { .. }));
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
/// cone's apex is split per triangle at its foot (one fixed copy per way in), each copy
/// either drawn by the shader within its agreement of the mesh's limit normal or named a
/// `Limit` pole node; every node on the form.
#[test]
fn a_cone_apex_is_split_per_triangle() {
    let body = cone(&at(), [mm(4.0), mm(0.0)], mm(10.0), &Document::default())
        .unwrap()
        .body;
    let p = display(&body, 0.01);
    on_forms("cone", &p);
    let m = p.mesh();
    let mut tri = 0;
    let mut copies = 0;
    for face in &p.faces {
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
                let named = face.poles.iter().any(|q| q.node == k);
                if !named {
                    let n = s.shader_normal(face.uv[k as usize]).unwrap();
                    let n = if face.flip { -n } else { n };
                    let mesh_n = m.normals[tri + t][c].normalized().unwrap().as_vec();
                    assert!(
                        (n - mesh_n).length() <= SHADER_AGREEMENT,
                        "{n:?} {mesh_n:?}"
                    );
                }
            }
        }
        tri += face.triangles.len();
    }
    assert!(copies > 0);
}

/// PF2835: under `Proofs::Defer` the plan's mesh is the sampled display mesh's bit for bit,
/// its NURBS faces are named as held by measured sag (and no other face is), every node is
/// still on its form with the mesh's normal, and the same body twice is the same plan. Under
/// `Proofs::Prove` none is named. The body is SolidCraft's lofted tube (`tests/nurbs.rs`).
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
    let (m, mstats) =
        scx_tess::display_mesh(&body, &s, &mut Budget::unlimited(), &Stop::new()).unwrap();
    let mesh = p.mesh();
    assert_eq!(mesh.positions, m.positions());
    assert_eq!(mesh.triangles, m.triangles());
    assert_eq!(mesh.normals, m.normals());
    assert_eq!(mesh.face_of, m.face_of());
    assert_eq!(mesh.edges, m.edges());
    assert_eq!(mesh.chord_bound, m.sag());
    assert_eq!(stats.grid, mstats.grid);
    assert_eq!(stats.unmeshed, mstats.unmeshed);
    let mut nurbs: Vec<_> = body
        .faces()
        .filter(|f| {
            matches!(
                f.surface(),
                scx_surface::Surface::Nurbs(_) | scx_surface::Surface::Procedural(_)
            ) && mesh.face_of.contains(&scx_tess::face_index(f.id()))
        })
        .map(|f| scx_tess::face_index(f.id()))
        .collect();
    nurbs.sort_unstable();
    assert!(!nurbs.is_empty());
    assert_eq!(stats.deferred_sag, nurbs);
    on_forms("lofted tube, deferred", &p);
    assert_eq!(run(Proofs::Defer).unwrap().0, p);
    let (proved, pstats) = run(Proofs::Prove).unwrap();
    assert!(pstats.deferred_sag.is_empty());
    assert!(proved.mesh().triangles.len() > mesh.triangles.len());
}
