// Written for solidcorex. Apache-2.0.
//! PF3018 B27: SolidCraft `a_cylinder_wall_split_along_its_seam_meshes_round`
//! (`crates/kernel-solidcore/src/display_mesh_tests.rs`): a cup, a 100 mm disc 10 thick with a
//! 96 mm pocket 8 deep cut into its top, as Shell leaves it. In SolidCraft's kernel the cut
//! split the outer wall's seam at the pocket's floor and the wall was meshed as fans from
//! those vertices across the disc. Here: the cut's mesh at the display chord and finer is
//! closed, holds the cup's volume `pi (50^2 10 - 48^2 8)` within 1%, and no triangle of the
//! outer wall reaches in from it.

#![allow(
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::panic,
    clippy::disallowed_methods,
    clippy::trivially_copy_pass_by_ref
)]

use core::f64::consts::PI;
use std::collections::BTreeMap;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_tess::{Mesh, MeshTolerance, extent, face_index, spec_for, tessellate};
use scx_testkit::bodies::made::{Region, Segment, Span, extrude};

fn disc(r: f64, z0: f64, z1: f64, d: &Document) -> Brep {
    let f = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let region = Region::new(
        vec![Segment::circle(Point2::new(0.0, 0.0), r, Sense::Forward)],
        vec![],
        d.resolution(),
    )
    .unwrap();
    extrude(
        &region,
        &f,
        Span::new(Length::from_mm(z0), Length::from_mm(z1)),
        d,
    )
    .unwrap()
    .body
}

fn mesh_volume(m: &Mesh) -> f64 {
    m.triangles
        .iter()
        .map(|t| {
            let [a, b, c] = t.map(|k| m.positions[k as usize].to_vec());
            a.dot(b.cross(c)) / 6.0
        })
        .sum()
}

fn open_sides(m: &Mesh) -> usize {
    let mut sides: BTreeMap<(u32, u32), i32> = BTreeMap::new();
    for t in &m.triangles {
        for (p, q) in [(t[0], t[1]), (t[1], t[2]), (t[2], t[0])] {
            *sides.entry((p.min(q), p.max(q))).or_default() += 1;
        }
    }
    sides.values().filter(|n| **n != 2).count()
}

#[test]
fn a_cylinder_wall_split_along_its_seam_meshes_round() {
    let d = Document::default();
    let mut p = PlainCx::new();
    let cup = boolean(
        &disc(50.0, 0.0, 10.0, &d),
        &disc(48.0, 2.0, 20.0, &d),
        BooleanOp::Subtract,
        &mut p.cx(&d),
    )
    .unwrap()
    .body;
    let exact = PI * (50.0 * 50.0 * 10.0 - 48.0 * 48.0 * 8.0);
    let outer: Vec<usize> = cup
        .faces()
        .filter(|f| {
            matches!(f.surface(), Surface::Cylinder(c) if (c.radius().mm() - 50.0).abs() < 1e-6)
        })
        .map(|f| face_index(f.id()).index())
        .collect();
    assert_eq!(outer.len(), 1, "one outer wall");
    let display = MeshTolerance::display_of(extent(&cup)).chord;
    for tol in [display, 0.1, 0.01] {
        let spec = spec_for(&MeshTolerance::chord(tol), &cup).unwrap();
        let m = tessellate(&cup, &spec, &mut Budget::unlimited(), &Stop::new()).unwrap();
        assert_eq!(open_sides(&m), 0, "tolerance {tol}");
        let v = mesh_volume(&m);
        assert!(
            (v - exact).abs() < exact * 0.01,
            "tolerance {tol}: mesh volume {v:.1}, exact {exact:.1}"
        );
        for (t, f) in m.triangles.iter().zip(&m.face_of) {
            if !outer.contains(&f.index()) {
                continue;
            }
            let [a, b, c] = t.map(|k| m.positions[k as usize].to_vec());
            let centre = (a + b + c) * (1.0 / 3.0);
            let r = centre.x.hypot(centre.y);
            assert!(
                r > 50.0 - 10.0 * tol.max(0.05),
                "tolerance {tol}: an outer wall triangle passes {r:.2} mm from the axis"
            );
        }
    }
}
