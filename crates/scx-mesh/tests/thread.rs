// Written for solidcorex. Apache-2.0.
//! #1343: a ten-turn M10 cut. A triangle on a narrow strip can stand nearly
//! upright even if its vertices lie on the surface and the mesh is closed.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use core::f64::consts::FRAC_1_SQRT_2;
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_make::{Screw, ScrewAxis, screw};
use scx_mass::{RelAccuracy, volume};
use scx_mesh::mesh_mass;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::cos;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::screw_line;
use scx_tess::{TessSpec, face_index, tessellate};
use scx_testkit::{bodies::made, mesh as oracle};
use std::collections::BTreeMap;

/// Extend the 60° flanks to a sharp root. At the rod each half of the
/// groove spans 7P/16, leaving P/8 for the crest. Leave both ends as cut.
fn threaded_rod(doc: Document) -> Brep {
    let pitch = 1.5;
    let turns = 10.0;
    let radius = 5.0;
    let h = 3.0_f64.sqrt() * pitch / 2.0;
    let root = radius - 7.0 * h / 8.0;
    let outer = radius + 0.075;
    let half = (outer - root) / 3.0_f64.sqrt();
    let tip = Point2::new(root, 0.0);
    let low = Point2::new(outer, -half);
    let high = Point2::new(outer, half);
    let triangle = Region::new(
        vec![
            Segment::line(tip, low),
            Segment::line(low, high),
            Segment::line(high, tip),
        ],
        vec![],
        doc.resolution(),
    )
    .unwrap();
    let meridian = Frame::new(Point3::ORIGIN, -Vec3::Y, Vec3::X).unwrap();
    let axis = ScrewAxis {
        origin: Point3::ORIGIN,
        direction: Vec3::Z,
    };
    let motion = Screw {
        pitch,
        turns,
        law: vec![],
    };
    let mut plain = PlainCx::new();
    let cutter = screw(&triangle, &meridian, axis, &motion, &mut plain.cx(&doc))
        .unwrap()
        .body;
    let rod = made::cylinder(
        &Frame::WORLD,
        Length::from_mm(radius),
        Length::from_mm(turns * pitch),
        &doc,
    )
    .unwrap()
    .body;
    boolean(&rod, &cutter, BooleanOp::Subtract, &mut plain.cx(&doc))
        .unwrap()
        .body
}

#[test]
fn no_triangle_stands_upright_on_the_thread() {
    let doc = Document::default();
    let body = threaded_rod(doc);
    let chord = 0.1;
    let spec = TessSpec::new(Length::from_mm(chord), doc.resolution()).unwrap();
    let mesh = tessellate(&body, &spec, &mut Budget::unlimited(), &Stop::new()).unwrap();

    // Every live face must contribute triangles and a proof for their whole area.
    assert_eq!(mesh.triangles.len(), mesh.normals.len());
    assert_eq!(mesh.triangles.len(), mesh.face_of.len());
    let mut limits = BTreeMap::new();
    let mut flanks = 0;
    for face in body.faces() {
        let id = face_index(face.id());
        assert!(mesh.face_of.contains(&id), "no triangles on {id:?}");
        let (_, bound) = mesh.chord_bound.iter().find(|(f, _)| *f == id).unwrap();
        assert!(bound.mm() <= chord, "{id:?}: {bound:?}");

        // At the ends the cylindrical land can have a larger tilt (45° limit).
        // On the two flanks, swept from straight lines, keep it below 15°.
        let limit = if screw_line(face.surface()).is_some() {
            flanks += 1;
            cos(15.0_f64.to_radians())
        } else {
            FRAC_1_SQRT_2
        };
        limits.insert(id, limit);
    }

    assert!(flanks >= 2, "missing screw flanks");

    // Each face has its own normals at the shared vertices of the sharp root.
    // Use the signed cosine: an inward triangle must fail too.
    for (i, t) in mesh.triangles.iter().enumerate() {
        let [a, b, c] = t.map(|j| mesh.positions[j as usize]);
        let n = (b - a).cross(c - a);
        let face = mesh.face_of[i];
        let limit = limits[&face];
        for (corner, normal) in mesh.normals[i].iter().enumerate() {
            let cosine = n.direction_cosine(*normal, 0.0).unwrap();
            assert!(
                cosine > limit,
                "{face:?}, triangle {i}, corner {corner}: cosine {cosine} <= {limit}"
            );
        }
    }

    let check = oracle::Mesh {
        vertices: mesh.positions.iter().map(|p| [p.x, p.y, p.z]).collect(),
        triangles: mesh.triangles.clone(),
    };
    let bad = oracle::violations(&check, oracle::Limits::default());
    assert!(bad.is_empty(), "{bad:?}");
    let reference = volume(
        &body,
        RelAccuracy::new(1e-8).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    let measured = mesh_mass(&mesh.positions, &mesh.triangles)
        .unwrap()
        .signed_volume();
    let bound = oracle::chord_bound(chord, check.area());
    assert!(
        (measured - reference).abs() <= bound,
        "{measured} vs {reference}, bound {bound}"
    );
}
