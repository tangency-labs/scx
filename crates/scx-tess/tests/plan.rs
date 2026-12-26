// Written for solidcorex. Apache-2.0.
//! PT5: the pin's mesh options, plan and stats in scx-tess. `MeshTolerance` makes the spec
//! the pin's rules make (chord raised to a millionth of the body, angle to a degree, the
//! angle binding only above its sag floor) and refuses what the pin would default; the
//! angle floor drops facets only where the turn's sag is below it, the mesh still closed
//! and within the chord; `plan` gives `tessellate`'s mesh bit for bit on a body it meshes
//! whole, with counts per method; a rigid motion keeps a mesh closed and outward, its
//! bounds widened only by rounding; a preview budget admits and charges triangles.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use scx_brep::{Brep, Document};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Owed, Proofs};
use scx_num::fmath::{atan2, cos};
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_record::{Limits, read_text};
use scx_surface::Surface;
use scx_tess::{
    DISPLAY_ANGLE, DISPLAY_ANGLE_FLOOR, MIN_DISPLAY_ANGLE, Mesh, MeshTolerance, PreviewBudget,
    TessDefect, TessError, TessRefusal, TessSpec, display_plan, extent, plan, spec_for, tessellate,
};
use scx_testkit::bodies::made::{Span, block, cone, cylinder, extrude, sphere, torus};
use scx_testkit::mesh as oracle;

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

/// `mesh` as the display family draws it: a collapsed edge (its vertex twice) has no
/// polyline there (PF4707), so a certified mesh compares with a plan without them.
fn drawn(mut mesh: Mesh) -> Mesh {
    mesh.edges
        .retain(|line| !line.points.windows(2).all(|w| w[0] == w[1]));
    mesh
}

fn mesh_of(body: &Brep, spec: &TessSpec) -> Mesh {
    tessellate(body, spec, &mut Budget::unlimited(), &Stop::new()).unwrap()
}

fn adapt(mesh: &Mesh) -> oracle::Mesh {
    oracle::Mesh {
        vertices: mesh.positions.iter().map(|q| [q.x, q.y, q.z]).collect(),
        triangles: mesh.triangles.clone(),
    }
}

fn closed(name: &str, mesh: &Mesh) {
    let v = oracle::violations(&adapt(mesh), oracle::Limits::default());
    assert!(v.is_empty(), "{name}: {v:?}");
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

#[test]
fn the_tolerance_makes_the_pins_spec() {
    let res = Resolution::DEFAULT;
    // The chord is raised to a millionth of the body; the angle to a degree.
    let s = MeshTolerance::chord(1e-9).spec(1e3, res).unwrap();
    assert_eq!(
        (s.chord(), s.angle(), s.angle_floor()),
        (mm(1e-3), None, None)
    );
    let s = MeshTolerance {
        chord: 0.1,
        angle: Some(1e-3),
    }
    .spec(10.0, res)
    .unwrap();
    assert_eq!(s.chord(), mm(0.1));
    assert_eq!(s.angle(), Some(MIN_DISPLAY_ANGLE));
    assert_eq!(s.angle_floor(), Some(mm(0.1 * 1e-3)));
    // A size that is not finite raises nothing.
    let s = MeshTolerance::display(0.05).spec(f64::NAN, res).unwrap();
    assert_eq!((s.chord(), s.angle()), (mm(0.05), Some(DISPLAY_ANGLE)));
    // What the pin defaults or drops is refused.
    for bad in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        let e = MeshTolerance::chord(bad).spec(10.0, res).unwrap_err();
        assert_eq!(e.name(), "chord", "{bad}");
        let e = MeshTolerance {
            chord: 0.1,
            angle: Some(bad),
        }
        .spec(10.0, res)
        .unwrap_err();
        assert_eq!(e.name(), "angle", "{bad}");
    }
    for bad in [-1e-3, f64::NAN, f64::INFINITY] {
        let e = spec(0.1).with_angle_floor(mm(bad)).unwrap_err();
        assert_eq!(e.name(), "angle_floor", "{bad}");
    }
    // The constructors.
    assert_eq!(
        MeshTolerance::display_of(200.0),
        MeshTolerance::display(0.2)
    );
    assert_eq!(MeshTolerance::display_of(0.1), MeshTolerance::display(1e-3));
    assert_eq!(
        MeshTolerance::export_of(100.0),
        MeshTolerance::chord(100.0 * 2e-4)
    );
    assert_eq!(
        MeshTolerance::preview(100.0, 0),
        MeshTolerance::display(1.0)
    );
    assert_eq!(
        MeshTolerance::preview(100.0, 99),
        MeshTolerance::display(1.0 / 8.0)
    );
    // The key tells tolerances apart.
    let a = MeshTolerance::display(0.1);
    assert_eq!(a.key(), MeshTolerance::display(0.1).key());
    assert_ne!(a.key(), MeshTolerance::chord(0.1).key());
    assert_ne!(a.key(), MeshTolerance::display(0.1f64.next_up()).key());
}

#[test]
fn the_extent_bounds_the_body_and_does_not_turn() {
    let d = Document::default();
    // A sphere's vertices and seam points lie on it, so their centroid lies in its ball: the
    // extent is at least the diameter's half and at most twice the diameter.
    let s = extent(&sphere(&at(), mm(7.0), &d).unwrap().body);
    assert!(s > 7.0 && s <= 28.0, "{s}");
    let b = |f: &Frame| extent(&block(f, [mm(10.0), mm(20.0), mm(30.0)], &d).unwrap().body);
    let half = 0.5 * (100.0f64 + 400.0 + 900.0).sqrt();
    let s0 = b(&Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap());
    assert!((s0 - 2.0 * half).abs() < 1e-9, "{s0}");
    assert!((b(&at()) - s0).abs() < 1e-9);
}

#[test]
fn the_angle_floor_drops_only_facets_that_sag_below_it() {
    let d = Document::default();
    let angled = |c: f64, floor: Option<f64>| {
        let s = spec(c).with_angle(DISPLAY_ANGLE).unwrap();
        floor.map_or_else(|| s.clone(), |f| s.clone().with_angle_floor(mm(f)).unwrap())
    };
    // A thin pin: its turn of 20 degrees sags 0.05 * (1 - cos 10) = 7.6e-4 mm.
    for (name, body) in [
        ("pin", cylinder(&at(), mm(0.05), mm(10.0), &d).unwrap().body),
        ("bead", sphere(&at(), mm(0.05), &d).unwrap().body),
    ] {
        let all = mesh_of(&body, &angled(0.01, None));
        let floored = mesh_of(&body, &angled(0.01, Some(1e-3)));
        assert!(
            floored.triangles.len() < all.triangles.len(),
            "{name}: {} !< {}",
            floored.triangles.len(),
            all.triangles.len()
        );
        closed(name, &floored);
        for (_, c) in &floored.chord_bound {
            assert!(*c <= mm(0.01), "{name}: {c:?}");
        }
        // A floor below the sag changes nothing.
        assert_eq!(mesh_of(&body, &angled(0.01, Some(1e-4))), all, "{name}");
    }
    // At a body's own scale the angle binds everywhere above its floor: the same mesh.
    for (name, body) in bodies() {
        let all = mesh_of(&body, &angled(0.05, None));
        assert_eq!(mesh_of(&body, &angled(0.05, Some(5e-5))), all, "{name}");
    }
}

/// Under the radius where a turn of the angle sags the floor, a facet of a thin pin may turn
/// more than the angle only while it sags no more than the floor (solidcore's rule for a facet,
/// `Turn::exceeds`), read here off the corners on the circle. And the mesh does not jump there: just
/// under that radius it is no finer than just over it.
#[test]
fn a_thin_pin_turns_past_the_angle_only_where_it_sags_under_the_floor() {
    let d = Document::default();
    let (chord, angle) = (0.03, 0.045);
    let floor = chord * DISPLAY_ANGLE_FLOOR;
    let limit = floor / (1.0 - cos(0.5 * angle));
    let ask = MeshTolerance {
        chord,
        angle: Some(angle),
    };
    let frame = at();
    let mut counts = Vec::new();
    for share in [0.03, 0.15, 0.6, 0.99, 1.01] {
        let r = share * limit;
        let body = cylinder(&frame, mm(r), mm(1.0), &d).unwrap().body;
        let s = spec_for(&ask, &body).unwrap();
        for proofs in [Proofs::Defer, Proofs::Sample, Proofs::Prove] {
            let mut budget = Budget::new(1 << 24);
            let (plan, _) = display_plan(&body, &s, proofs, &mut budget, &Stop::new()).unwrap();
            assert!(plan.unmeshed.is_empty(), "{share} {proofs:?}");
            let mesh = plan.mesh();
            for (t, normals) in mesh.triangles.iter().zip(&mesh.normals) {
                // a cap's facets are flat
                if normals[0].dot(frame.z().as_vec()).abs() > 0.5 {
                    continue;
                }
                let out = t.map(|i| {
                    let p = mesh.positions[i as usize] - frame.origin();
                    p - frame.z().as_vec() * p.dot(frame.z().as_vec())
                });
                for (i, j) in [(0, 1), (1, 2), (2, 0)] {
                    let turn = atan2(out[i].cross(out[j]).length(), out[i].dot(out[j]));
                    let sag = r * (1.0 - cos(0.5 * turn));
                    assert!(
                        turn <= angle * (1.0 + 1e-9) || sag <= floor * (1.0 + 1e-9),
                        "{share} {proofs:?}: turns {turn}, sags {sag} over {floor}"
                    );
                }
            }
            counts.push((share, mesh.triangles.len()));
        }
    }
    let [.., a, b, c, x, y, z] = counts[..] else {
        panic!("fifteen counts")
    };
    for ((_, under), (_, over)) in [(a, x), (b, y), (c, z)] {
        assert!(under <= over, "{counts:?}");
    }
}

#[test]
fn a_plan_of_a_whole_body_is_its_mesh() {
    for c in [0.2, 0.01] {
        for (name, body) in bodies() {
            let s = spec_for(&MeshTolerance::display(c), &body).unwrap();
            let (mesh, stats) = plan(&body, &s, &mut Budget::unlimited(), &Stop::new()).unwrap();
            assert_eq!(mesh, drawn(mesh_of(&body, &s)), "{name} at {c}");
            assert!(stats.unmeshed.is_empty() && stats.unsampled_edges.is_empty());
            assert_eq!(stats.meshed(), body.faces().len(), "{name}");
            let planes = body
                .faces()
                .filter(|f| matches!(f.surface(), Surface::Plane(_)))
                .count();
            assert_eq!((stats.planar, stats.grid), (planes, 0), "{name}");
            let with = mesh.faces_with_triangles(body.face_slots());
            assert_eq!(with.iter().filter(|&&m| m).count(), body.faces().len());
        }
    }
}

#[test]
fn a_plan_ends_on_budget_and_stop() {
    let (_, body) = bodies().swap_remove(3);
    let e = plan(&body, &spec(0.001), &mut Budget::new(10), &Stop::new()).unwrap_err();
    assert!(matches!(e, TessError::Exhausted { .. }), "{e:?}");
    let stop = Stop::new();
    stop.set();
    let e = plan(&body, &spec(0.01), &mut Budget::unlimited(), &stop).unwrap_err();
    assert_eq!(e, TessError::Cancelled);
}

#[test]
fn a_rigid_motion_keeps_the_mesh_closed_and_outward() {
    for (name, body) in bodies() {
        let mesh = mesh_of(&body, &spec(0.01));
        let turn =
            Affine::rotation(Point3::new(1.0, 2.0, 3.0), Vec3::new(1.0, -1.0, 2.0), 0.7).unwrap();
        let mirror =
            Affine::reflection(Point3::new(5.0, 0.0, 0.0), Vec3::new(1.0, 1.0, 0.0)).unwrap();
        for (how, m) in [("turned", turn), ("mirrored", mirror)] {
            let moved = mesh.transformed(&m).unwrap();
            closed(&format!("{name} {how}"), &moved);
            for (p, q) in mesh.positions.iter().zip(&moved.positions) {
                assert_eq!(m.apply(*p), *q);
            }
            for ((f, c), (g, d)) in mesh.chord_bound.iter().zip(&moved.chord_bound) {
                assert_eq!(f, g);
                assert!(*d >= *c && d.mm() <= c.mm() * (1.0 + 1e-8) + 1e-9, "{name}");
            }
        }
        let grow = Affine::uniform_scaling(Point3::ORIGIN, 2.0).unwrap();
        let e = mesh.transformed(&grow).unwrap_err();
        assert_eq!(e, TessError::Refused(TessRefusal::Motion), "{name}");
    }
}

#[test]
fn a_preview_budget_admits_and_charges_triangles() {
    let (_, body) = bodies().swap_remove(1);
    let mesh = mesh_of(
        &body,
        &spec_for(&MeshTolerance::preview(extent(&body), 1), &body).unwrap(),
    );
    let n = mesh.triangles.len();
    let mut b = PreviewBudget::new(n + 1);
    b.admit(n + 1).unwrap();
    assert_eq!(
        b.admit(n + 2).unwrap_err(),
        TessError::Refused(TessRefusal::Preview {
            needed: n + 2,
            remaining: n + 1
        })
    );
    b.charge(&mesh).unwrap();
    assert_eq!(b.remaining(), 1);
    // Refused, nothing charged.
    assert_eq!(b.charge(&mesh).unwrap_err().name(), "preview");
    let mut bad = mesh.clone();
    bad.positions[0] = Point3::new(f64::NAN, 0.0, 0.0);
    let mut b = PreviewBudget::new(n);
    assert_eq!(
        b.charge(&bad).unwrap_err(),
        TessError::Refused(TessRefusal::NotFinite)
    );
    assert_eq!(b.remaining(), n);
}

/// A 5 mm disc 2 mm thick with a square hole whose corners come within `gap` of its rim.
fn thin_walled(gap: f64) -> Brep {
    let d = Document::default();
    let h = (5.0 - gap) * core::f64::consts::FRAC_1_SQRT_2;
    let q = |x: f64, y: f64| Point2::new(x, y);
    let pts = [q(-h, -h), q(h, -h), q(h, h), q(-h, h)];
    let hole = (0..4)
        .map(|k| Segment::line(pts[k], pts[(k + 1) % 4]))
        .collect();
    let rim = vec![Segment::circle(q(0.0, 0.0), 5.0, Sense::Forward)];
    let r = Region::new(rim, vec![hole], d.resolution()).unwrap();
    extrude(&r, &at(), Span::new(mm(0.0), mm(2.0)), &d)
        .unwrap()
        .body
}

/// The rim's chords sag up to the spec's inwards, across the hole's corners 1 µm in: they are
/// cut until they clear them, in the plan as in the mesh.
#[test]
fn a_plan_of_a_wall_thinner_than_its_chords_is_its_mesh() {
    let body = thin_walled(1e-3);
    for chord in [0.01, 5e-4] {
        let s = spec(chord);
        let (whole, stats) = plan(&body, &s, &mut Budget::unlimited(), &Stop::new()).unwrap();
        assert!(stats.unmeshed.is_empty(), "{stats:?}");
        closed("thin-walled", &whole);
        assert_eq!(whole, mesh_of(&body, &s));
        captured("thin-walled", &body, &s, &whole);
    }
}

/// Review B2's capture check: the display plan's mesh is `mesh`, each face's triangles as
/// many as the mesh's, and every node's form point at its mesh point (exact forms).
fn captured(name: &str, body: &Brep, s: &TessSpec, mesh: &Mesh) {
    let (p, _) = display_plan(
        body,
        s,
        Proofs::Prove,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert_eq!(p.mesh(), mesh, "{name}");
    for face in &p.faces {
        let tris = mesh.face_of.iter().filter(|f| **f == face.face).count();
        assert_eq!(face.triangles.len(), tris, "{name}");
        let Some(k) = face.surface else { continue };
        let form = &p.surfaces[k as usize];
        for (uv, &i) in face.uv.iter().zip(&face.index) {
            let (q, _) = form.point_normal(*uv).unwrap();
            let at = mesh.positions[i as usize];
            let size = 1.0 + (at - Point3::ORIGIN).length();
            assert!((q - at).length() <= 1e-9 * size + face.gap.mm(), "{name}");
        }
    }
}

/// A wrong body: one plane's two loops cross. The mesh refuses that face; a display plan fills
/// it leniently (the pin's `plan_or_fill`, PF1475), naming it with the mesh's refusal and
/// owing `LenientFill`, and meshes every other face.
#[test]
fn a_plan_fills_leniently_the_face_whose_loops_cross_and_meshes_the_rest() {
    let text = include_str!("data/wrong_loops_cross.txt");
    let body = read_text(text, &Document::default(), Limits::default()).unwrap();
    let s = spec(0.01);
    let e = tessellate(&body, &s, &mut Budget::unlimited(), &Stop::new()).unwrap_err();
    let TessError::Defect(TessDefect::Crossing { face: left }) = e else {
        panic!("{e:?}");
    };
    let (mesh, stats) = plan(&body, &s, &mut Budget::unlimited(), &Stop::new()).unwrap();
    assert!(stats.unmeshed.is_empty(), "{stats:?}");
    assert!(stats.unsampled_edges.is_empty());
    let filled: Vec<_> = stats.lenient.iter().map(|r| (r.face, &r.reason)).collect();
    assert_eq!(filled, [(left, &e)]);
    assert_eq!(stats.owed, Some(Owed::LenientFill));
    assert_eq!(stats.planar + stats.curved + stats.grid, body.faces().len());
    // Every face has triangles, each within the chord.
    let with = mesh.faces_with_triangles(body.face_slots());
    for f in body.faces() {
        assert!(with[f.id().index()], "{:?}", f.id());
    }
    for (f, c) in &mesh.chord_bound {
        assert!(*c <= mm(0.01), "{f:?}");
    }
    captured("loops-cross", &body, &s, &mesh);
}
