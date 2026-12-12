// Written for solidcorex. Apache-2.0.
//! SolidCraft's `a_sphere_is_a_sphere_face_with_its_centre_and_radius` (PF3018 batch B25;
//! `crates/exchange/tests/contract.rs`), restated on scx's sphere and [`tessellate`] with no
//! exchange snapshot: a ball of radius 8 about (1, 2, 3) has sphere faces only, of that centre
//! and radius; its mesh is closed and outward, its points on the sphere, its volume short of
//! `4/3 pi 8^3` by no more than the chord times the area (SolidCraft's tolerance, 2e-4 of the
//! box's diagonal), and a finer chord comes closer.
#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;

use scx_brep::Document;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_tess::{Mesh, TessSpec, tessellate};
use scx_testkit::bodies::made::sphere;
use scx_testkit::mesh as oracle;

fn mesh_at(body: &scx_brep::Brep, chord: f64) -> Mesh {
    let spec = TessSpec::new(Length::from_mm(chord), Resolution::DEFAULT).unwrap();
    tessellate(body, &spec, &mut Budget::unlimited(), &Stop::new()).unwrap()
}

fn adapt(mesh: &Mesh) -> oracle::Mesh {
    oracle::Mesh {
        vertices: mesh.positions.iter().map(|q| [q.x, q.y, q.z]).collect(),
        triangles: mesh.triangles.clone(),
    }
}

#[test]
fn a_sphere_is_a_sphere_face_with_its_centre_and_radius() {
    let centre = Point3::new(1.0, 2.0, 3.0);
    let at = Frame::new(centre, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
    let body = sphere(&at, Length::from_mm(8.0), &Document::default())
        .unwrap()
        .body;
    for f in body.faces() {
        let Surface::Sphere(s) = f.surface() else {
            panic!("{:?}", f.surface())
        };
        assert!((s.radius().mm() - 8.0).abs() < 1e-9);
        assert!((s.frame().origin() - centre).length() < 1e-9);
    }
    let exact = 4.0 / 3.0 * PI * 512.0;
    let tol = 2e-4 * 16.0 * 3f64.sqrt();
    let coarse = mesh_at(&body, tol);
    for p in &coarse.positions {
        assert!(((*p - centre).length() - 8.0).abs() < 1e-6, "{p:?}");
    }
    let m = adapt(&coarse);
    let v = m.signed_volume();
    assert!(
        v <= exact && exact - v <= oracle::chord_bound(tol, 4.0 * PI * 64.0),
        "{v} vs {exact}"
    );
    let fine = adapt(&mesh_at(&body, 0.001)).signed_volume();
    assert!(fine <= exact && exact - fine < exact - v, "{fine} vs {v}");
}
