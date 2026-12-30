// Written for solidcorex. Apache-2.0.
//! brep-bench's `boolean/unequal-lens-aslant` and `singular/ball-dimpled-a-hair-from-its-
//! cutters-pole`: two balls whose meeting circle passes a hair from a pole of the smaller one
//! (its south pole lies 0.8 um, then 80 nm, inside the larger ball), so the circle's pcurve
//! on the smaller sphere sweeps round the pole in u, and its enclosure is not finite over a
//! part through the pass until that part is halved many times (scx-brep `boundary.rs` and
//! scx-mass `enclose.rs`, `SPLITS`). The
//! common and the cut are the closed forms' lens volumes; the pin gives 42.245011348187845
//! and 4188.4725011621595.

#![allow(missing_docs, clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_tess::{TessSpec, tessellate};
use scx_testkit::bodies::made::sphere;
use scx_testkit::mesh as oracle;
use scx_testkit::ssi_truth::sphere_lens_volume;

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn ball(c: [f64; 3], r: f64, doc: Document) -> Brep {
    let f = Frame::new(Point3::new(c[0], c[1], c[2]), Vec3::Z, Vec3::X).unwrap();
    sphere(&f, Length::from_mm(r), &doc).unwrap().body
}

fn op(a: &Brep, b: &Brep, which: BooleanOp, doc: Document) -> Brep {
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = boolean(a, b, which, &mut cx)
        .unwrap_or_else(|e| panic!("{which:?}: {e}"))
        .body;
    scx_check::contract(&body, &mut cx, scx_check::Contacts::Refused)
        .unwrap_or_else(|e| panic!("{which:?}: contract {e:?}"));
    body
}

fn near(got: f64, want: f64) {
    assert!(
        (got - want).abs() <= 1e-9 * want,
        "volume {got}, want {want}"
    );
}

#[test]
fn unequal_lens_aslant_is_the_lens() {
    let doc = Document::default();
    let c = [4.231, 3.467, 2.653];
    let (a, b) = (ball([0.0; 3], 5.511, doc), ball(c, 3.317, doc));
    let d = (c[0] * c[0] + c[1] * c[1] + c[2] * c[2]).sqrt();
    near(
        volume(&op(&a, &b, BooleanOp::Intersect, doc)),
        sphere_lens_volume(5.511, 3.317, d),
    );
}

/// The dimpled ball and its exact volume.
fn dimpled(doc: Document) -> (Brep, f64) {
    let (z, t) = (5.501_f64, 120_f64.to_radians());
    let rho = (10.4_f64 * 10.4 - z * z).sqrt();
    let c = [rho * fmath::cos(t), rho * fmath::sin(t), z];
    let (a, b) = (ball([0.0; 3], 10.0, doc), ball(c, 0.8, doc));
    let d = (c[0] * c[0] + c[1] * c[1] + c[2] * c[2]).sqrt();
    (
        op(&a, &b, BooleanOp::Subtract, doc),
        4.0 / 3.0 * PI * 1000.0 - sphere_lens_volume(10.0, 0.8, d),
    )
}

#[test]
fn ball_dimpled_a_hair_from_its_cutters_pole_loses_the_lens() {
    let (body, exact) = dimpled(Document::default());
    near(volume(&body), exact);
}

/// `body` meshes at every chord, from the brep-bench runner's (5e-5 of the box's diagonal) to
/// 1 mm, with no fold or other violation and its volume within the chord's bound of `exact`.
fn meshes_at_every_chord(body: &Brep, exact: f64, doc: Document) {
    let bb = body.bounding_box().unwrap();
    let size = (bb.max() - bb.min()).length();
    for chord in [size * 5e-5, 1e-2, 1e-1, 1.0] {
        let spec = TessSpec::new(Length::from_mm(chord), doc.resolution()).unwrap();
        let m = tessellate(body, &spec, &mut Budget::unlimited(), &Stop::new())
            .unwrap_or_else(|e| panic!("{chord}: {e}"));
        let m = oracle::Mesh {
            vertices: m.positions.iter().map(|p| [p.x, p.y, p.z]).collect(),
            triangles: m.triangles,
        };
        let bad = oracle::violations(&m, oracle::Limits::default());
        assert!(bad.is_empty(), "{chord}: {bad:?}");
        let gap = oracle::volume_gap(&m, exact, oracle::chord_bound(chord, m.area()));
        assert!(gap.holds(), "{chord}: {gap:?}");
    }
}

/// PF1558: the dimple's rim passes about 0.1 um from the small ball's pole, so a side of its
/// boundary short in space runs half round the pole in `uv`; it is cut. The pin leaves the
/// dimple unmeshed at the runner's chord and at 1, and folds one triangle at its pole at 0.01
/// and 0.1.
#[test]
fn ball_dimpled_a_hair_from_its_cutters_pole_meshes_at_every_chord() {
    let doc = Document::default();
    let (body, exact) = dimpled(doc);
    meshes_at_every_chord(&body, exact, doc);
}

/// The lens's rim passes 2.4e-4 rad from the small ball's pole: at 1 mm a side of it from a
/// hair off the pole strays in `uv` from its chord, and is cut.
#[test]
fn unequal_lens_aslant_meshes_at_every_chord() {
    let doc = Document::default();
    let c = [4.231, 3.467, 2.653];
    let body = op(
        &ball([0.0; 3], 5.511, doc),
        &ball(c, 3.317, doc),
        BooleanOp::Intersect,
        doc,
    );
    let d = (c[0] * c[0] + c[1] * c[1] + c[2] * c[2]).sqrt();
    meshes_at_every_chord(&body, sphere_lens_volume(5.511, 3.317, d), doc);
}

// The farthest point from the centre is a vertex. The nearest is the foot
// on the triangle's plane if it falls inside, otherwise on one of its edges.
fn sphere_chord(o: Point3, [p, q, r]: [Point3; 3]) -> f64 {
    let [a, b, c] = [p, q, r].map(|x| x - o);
    let n = (b - a).cross(c - a);
    assert!(a.dot(n) > 0.0, "inward or flat triangle on {o:?}");
    let inner = if [a.cross(b), b.cross(c), c.cross(a)]
        .iter()
        .all(|v| n.dot(*v) >= 0.0)
    {
        a.dot(n) / n.length()
    } else {
        [(p, q), (q, r), (r, p)]
            .into_iter()
            .map(|(x, y)| o.distance(scx_num::line::nearest_on_segment(o, x, y).0))
            .fold(f64::INFINITY, f64::min)
    };
    (3.0 - inner).max(a.length().max(b.length()).max(c.length()) - 3.0)
}

fn angle_of([p, q, r]: [Point3; 3]) -> f64 {
    [(q - p, r - p), (p - q, r - q), (p - r, q - r)]
        .into_iter()
        .map(|(a, b)| fmath::atan2(a.cross(b).length(), a.dot(b)))
        .fold(PI, f64::min)
}

// Check the actual triangles, independently of the mesher's chord bounds.
// Each pole on the common rim must be one vertex used by both faces.
fn check_join(body: &Brep, spec: &TessSpec, rim: &[Point3]) {
    let chord = spec.chord().mm();
    let (mesh, stats) = scx_tess::plan(body, spec, &mut Budget::unlimited(), &Stop::new()).unwrap();
    assert!(stats.unmeshed.is_empty(), "{chord}: {:?}", stats.unmeshed);
    assert_eq!(body.faces().len(), 2);
    assert_eq!(mesh.triangles.len(), mesh.face_of.len());
    let shared: Vec<_> = rim
        .iter()
        .map(|p| {
            mesh.positions
                .iter()
                .position(|q| p.distance(*q) < 1e-10)
                .unwrap() as u32
        })
        .collect();
    for face in body.faces() {
        let scx_surface::Surface::Sphere(sphere) = face.surface() else {
            panic!("expected a sphere")
        };
        let o = sphere.frame().origin();
        let id = scx_tess::face_index(face.id());
        let triangles = mesh
            .triangles
            .iter()
            .zip(&mesh.face_of)
            .filter_map(|(t, &f)| (f == id).then_some(t));
        assert!(triangles.clone().next().is_some(), "{id:?}");
        for v in &shared {
            assert!(
                triangles.clone().any(|t| t.contains(v)),
                "{id:?} misses {v}"
            );
        }
        let mut least = PI;
        for t in triangles {
            let tri = t.map(|i| *mesh.positions.get(i as usize).unwrap());
            let sag = sphere_chord(o, tri);
            assert!(sag <= chord, "{id:?}: {sag} > {chord}");
            // Shaping reports the minimum away from the pole triangles.
            if spec.curved_min_angle().is_some()
                && tri.iter().all(|p| ((p.z - o.z).abs() - 3.0).abs() > 1e-12)
            {
                least = least.min(angle_of(tri));
            }
        }
        if let Some(target) = spec.curved_min_angle() {
            if let Some(short) = stats.unshaped.iter().find(|u| u.face == id) {
                assert!(least < target && (short.angle - least).abs() < 1e-10);
            } else {
                assert!(least >= target, "{id:?}: {}", least.to_degrees());
            }
        }
    }
    let raw = oracle::Mesh {
        vertices: mesh.positions.iter().map(|p| [p.x, p.y, p.z]).collect(),
        triangles: mesh.triangles,
    };
    let bad = oracle::violations(&raw, oracle::Limits::default());
    assert!(bad.is_empty(), "{chord}: {bad:?}");
}

// #2730: x + y + z = 3 goes through the first sphere's north pole and
// the second's south pole. The seam splits one pole's run in two.
#[test]
fn joined_balls_mesh_through_both_poles() {
    let doc = Document::default();
    let rim = [Point3::new(0.0, 0.0, 3.0), Point3::new(2.0, 2.0, -1.0)];
    let body = op(
        &ball([0.0; 3], 3.0, doc),
        &ball([2.0; 3], 3.0, doc),
        BooleanOp::Union,
        doc,
    );
    near(
        volume(&body),
        72.0 * PI - sphere_lens_volume(3.0, 3.0, 12.0_f64.sqrt()),
    );
    for chord in [0.05, 0.02, 0.01, 0.005, 0.002, 0.001] {
        let spec = TessSpec::new(Length::from_mm(chord), doc.resolution()).unwrap();
        check_join(&body, &spec, &rim);
        let shaped = spec.with_min_angle(scx_tess::MESH_MIN_ANGLE).unwrap();
        check_join(&body, &shaped, &rim);
        // A chord-only curved face in a shaped mesh still has pole fans.
        let capped = shaped.with_faces(scx_tess::FaceModes {
            curved: scx_tess::CurvedFaces::Chord,
            ..Default::default()
        });
        check_join(&body, &capped, &rim);
    }
}

#[test]
fn joined_balls_keep_the_poles_across_different_seams() {
    let doc = Document::default();
    let spec = TessSpec::new(Length::from_mm(0.05), doc.resolution())
        .unwrap()
        .with_min_angle(scx_tess::MESH_MIN_ANGLE)
        .unwrap();
    for x in [Vec3::Y, -Vec3::X, Vec3::new(1.0, -1.0, 0.0)] {
        let make = |c| {
            let f = Frame::new(Point3::new(c, c, c), Vec3::Z, x).unwrap();
            sphere(&f, Length::from_mm(3.0), &doc).unwrap().body
        };
        let body = op(&make(0.0), &make(2.0), BooleanOp::Union, doc);
        check_join(
            &body,
            &spec,
            &[Point3::new(0.0, 0.0, 3.0), Point3::new(2.0, 2.0, -1.0)],
        );
    }
}

#[test]
fn joined_balls_whose_rim_misses_the_poles() {
    let doc = Document::default();
    let a = ball([0.0; 3], 3.0, doc);
    let spec = TessSpec::new(Length::from_mm(0.05), doc.resolution()).unwrap();
    let shaped = spec
        .clone()
        .with_min_angle(scx_tess::MESH_MIN_ANGLE)
        .unwrap();
    for c in [
        [2.0, 2.0, 0.0],
        [3.0, 0.0, 0.0],
        [1.0, 1.0, 1.0],
        [2.0, 1.0, 3.0],
    ] {
        let body = op(&a, &ball(c, 3.0, doc), BooleanOp::Union, doc);
        check_join(&body, &spec, &[]);
        check_join(&body, &shaped, &[]);
    }
}
