// Written for solidcorex. Apache-2.0.
//! The mesh family by outcome (research 78 ME10): a body made by `scx_make` is tessellated,
//! written as STL, read back, welded and reconstructed, and the result is judged against the
//! body's closed form, never against any recorded output.
//!
//! - ASCII STL carries every `f64`: the soup read back is the soup written, bit for bit, and
//!   the weld of it is the weld of the original, so the reconstruction of the file is the
//!   reconstruction of the mesh.
//! - Binary STL rounds each coordinate to the nearest `f32`: the mesh read back is within
//!   `2^-24` of each coordinate (relative) and the reconstruction stays within the fit.
//! - The reconstructed volume is the closed form's within `2 A (deviation + chord)` (A the
//!   boundary's area; the proven deviation is the reconstruction's own certificate), for a
//!   block, a cylinder, a cone, a sphere and a ring torus, each in a plain frame and a
//!   tilted one, and for the octahedron's faceted form (`4/3 r³`).
//! - Run twice: the form, the faces' triangle lists, the proof's bounds and the volume are
//!   equal by bits, and so is every STL byte written.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_brep::op::PlainCx;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_make::{block, cone, cylinder, sphere, torus};
use scx_mass::{RelAccuracy, volume};
use scx_mesh::stl::{self, Format};
use scx_mesh::{Fit, Proof, Reconstructed, TriMesh, Weld, reconstruct, weld};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_tess::{TessSpec, tessellate};
use scx_testkit::solid::{self, Solid};

const FIT: f64 = 0.05;
const CHORD: f64 = 0.01;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn doc() -> Document {
    Document::with_resolution(Resolution::DEFAULT)
}

fn frames() -> [Frame; 2] {
    [
        Frame::new(
            Point3::ORIGIN,
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap(),
        Frame::new(
            Point3::new(125.0, -212.5, 60.0),
            Vec3::new(1.0, 2.0, 3.0),
            Vec3::new(-3.0, 0.5, 1.0),
        )
        .unwrap(),
    ]
}

fn soup_of(body: &Brep) -> Vec<[Point3; 3]> {
    let spec = TessSpec::new(mm(CHORD), doc().resolution()).unwrap();
    let t = tessellate(body, &spec, &mut Budget::unlimited(), &Stop::new()).unwrap();
    t.triangles
        .iter()
        .map(|c| c.map(|i| t.positions[i as usize]))
        .collect()
}

fn welded(soup: &[[Point3; 3]]) -> TriMesh {
    weld(soup, Weld::Exact, &doc()).unwrap()
}

fn rebuild(mesh: &TriMesh) -> Reconstructed {
    let doc = doc();
    let (settings, stop) = (Settings::new(), Stop::new());
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    reconstruct(mesh, Fit { deviation: mm(FIT) }, &mut cx).unwrap()
}

fn volume_of(body: &Brep) -> f64 {
    volume(
        body,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn deviation(r: &Reconstructed) -> f64 {
    match r.proof {
        Proof::Proven { deviation, .. } if deviation.mm() <= FIT => deviation.mm(),
        ref other => panic!("not proven within the fit: {other:?}"),
    }
}

fn bits(soup: &[[Point3; 3]]) -> Vec<[u64; 9]> {
    soup.iter()
        .map(|[a, b, c]| [a.x, a.y, a.z, b.x, b.y, b.z, c.x, c.y, c.z].map(f64::to_bits))
        .collect()
}

fn mesh_bits(m: &TriMesh) -> (Vec<[u64; 3]>, Vec<[usize; 3]>) {
    (
        m.positions()
            .iter()
            .map(|p| [p.x, p.y, p.z].map(f64::to_bits))
            .collect(),
        m.triangles()
            .iter()
            .map(|t| t.map(scx_mesh::VertexId::index))
            .collect(),
    )
}

/// What a run states, as bits: the form, each face's triangles, the proof's bounds and the
/// body's volume.
fn fingerprint(r: &Reconstructed) -> String {
    let faces: Vec<Vec<usize>> = r
        .faces
        .iter()
        .map(|s| s.triangles.iter().map(|t| t.index()).collect())
        .collect();
    let proof = match r.proof {
        Proof::Proven { deviation, lower } => {
            format!("{:x} {:x}", deviation.mm().to_bits(), lower.mm().to_bits())
        }
        ref other => format!("{other:?}"),
    };
    format!(
        "{:?} {faces:?} {proof} {:x}",
        r.form,
        volume_of(&r.body).to_bits()
    )
}

/// The volume is the closed form's within `2 A (deviation + chord)`.
fn assert_volume(r: &Reconstructed, truth: &Solid, what: &str) {
    let bound = 2.0 * truth.area * (deviation(r) + CHORD);
    let v = volume_of(&r.body);
    assert!(
        (v - truth.volume()).abs() <= bound,
        "{what}: volume {v}, closed form {}, bound {bound}",
        truth.volume()
    );
}

/// One body through every path: ASCII and binary STL, then reconstruction, twice.
fn assert_outcome(body: &Brep, truth: &Solid, what: &str) {
    let soup = soup_of(body);
    let mesh = welded(&soup);
    let direct = rebuild(&mesh);
    assert_volume(&direct, truth, what);

    // ASCII: the file is the soup, so the mesh is the same mesh and so is its reconstruction.
    let text = stl::write(&soup, Format::Ascii).unwrap();
    let back = stl::read(&text).unwrap().facets;
    assert_eq!(bits(&back), bits(&soup), "{what}: ascii soup");
    let again = welded(&back);
    assert_eq!(mesh_bits(&again), mesh_bits(&mesh), "{what}: ascii mesh");
    // Run twice: the same input, the same bytes out and the same answer.
    assert_eq!(text, stl::write(&soup, Format::Ascii).unwrap(), "{what}");
    assert_eq!(fingerprint(&rebuild(&mesh)), fingerprint(&direct), "{what}");

    // Binary: each coordinate moves by at most half an `f32` ulp; the points are a fixed point
    // of write-then-read, and the reconstruction of it is within the fit of the body.
    let bytes = stl::write(&soup, Format::Binary).unwrap();
    let narrow = stl::read(&bytes).unwrap().facets;
    for (a, b) in soup.iter().flatten().zip(narrow.iter().flatten()) {
        for (x, y) in [(a.x, b.x), (a.y, b.y), (a.z, b.z)] {
            assert!((x - y).abs() <= x.abs() / 16_777_216.0, "{what}: {x} {y}");
        }
    }
    assert_eq!(
        bits(
            &stl::read(&stl::write(&narrow, Format::Binary).unwrap())
                .unwrap()
                .facets
        ),
        bits(&narrow),
        "{what}: binary points are a fixed point"
    );
    let r = rebuild(&welded(&narrow));
    assert_volume(&r, truth, &format!("{what} (binary)"));
}

#[test]
fn a_block_survives_the_file() {
    for (k, f) in frames().iter().enumerate() {
        let b = block(
            f,
            [mm(20.0), mm(10.0), mm(4.0)],
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap()
        .body;
        let t = solid::block(20.0, 10.0, 4.0).unwrap();
        assert_outcome(&b, &t, &format!("block {k}"));
    }
}

#[test]
fn a_cylinder_survives_the_file() {
    for (k, f) in frames().iter().enumerate() {
        let b = cylinder(f, mm(6.0), mm(3.0), &mut PlainCx::new().cx(&doc()))
            .unwrap()
            .body;
        assert_outcome(
            &b,
            &solid::cylinder(6.0, 3.0).unwrap(),
            &format!("cylinder {k}"),
        );
    }
}

#[test]
fn a_cone_survives_the_file() {
    for (k, f) in frames().iter().enumerate() {
        let b = cone(
            f,
            [mm(7.0), mm(3.0)],
            mm(5.0),
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap()
        .body;
        let t = solid::cone(7.0, 3.0, 5.0).unwrap();
        assert_outcome(&b, &t, &format!("cone {k}"));
    }
}

#[test]
fn a_sphere_survives_the_file() {
    for (k, f) in frames().iter().enumerate() {
        let b = sphere(f, mm(5.0), &mut PlainCx::new().cx(&doc()))
            .unwrap()
            .body;
        assert_outcome(&b, &solid::sphere(5.0).unwrap(), &format!("sphere {k}"));
    }
}

#[test]
fn a_ring_torus_survives_the_file() {
    for (k, f) in frames().iter().enumerate() {
        let b = torus(f, mm(8.0), mm(2.0), &mut PlainCx::new().cx(&doc()))
            .unwrap()
            .body;
        assert_outcome(&b, &solid::torus(8.0, 2.0).unwrap(), &format!("torus {k}"));
    }
}

/// The octahedron of radius `r` about the origin, outward, with integer coordinates: both
/// formats hold it exactly, and its faceted body has the closed form `4/3 r³` exactly.
#[test]
fn an_octahedron_is_exact_in_both_formats() {
    let r = 10.0;
    let v = [
        Point3::new(r, 0.0, 0.0),
        Point3::new(-r, 0.0, 0.0),
        Point3::new(0.0, r, 0.0),
        Point3::new(0.0, -r, 0.0),
        Point3::new(0.0, 0.0, r),
        Point3::new(0.0, 0.0, -r),
    ];
    // One triangle per octant, counter-clockwise seen from outside.
    let soup: Vec<[Point3; 3]> = [
        (0, 2, 4),
        (2, 1, 4),
        (1, 3, 4),
        (3, 0, 4),
        (2, 0, 5),
        (1, 2, 5),
        (3, 1, 5),
        (0, 3, 5),
    ]
    .iter()
    .map(|&(a, b, c)| [v[a], v[b], v[c]])
    .collect();
    let truth = 4.0 / 3.0 * r * r * r;
    for f in [Format::Ascii, Format::Binary] {
        let bytes = stl::write(&soup, f).unwrap();
        let back = stl::read(&bytes).unwrap().facets;
        assert_eq!(bits(&back), bits(&soup), "{f:?}");
        let r1 = rebuild(&welded(&back));
        assert_eq!(r1.body.faces().len(), 8, "{f:?}");
        assert!((volume_of(&r1.body) - truth).abs() <= 1e-9 * truth, "{f:?}");
        let r2 = rebuild(&welded(&stl::read(&bytes).unwrap().facets));
        assert_eq!(fingerprint(&r1), fingerprint(&r2), "{f:?}");
    }
}
