// Written for solidcorex. Apache-2.0.
//! brep-bench sweep/helical-pipe-forty-turns (row PF2432): a disk of radius 1 swept along a
//! helix of radius 10 rising 5 a turn. The runner meshes it at a chord of 2.5e-4, which its
//! one NURBS wall needs about 300 000 lattice points a turn for: forty turns past 12 million,
//! once refused for passing a lattice cap of 4e6 (the mesh's index holds a thousand times
//! that). The pin thins such a face's grid to 150 000 points and holds no chord there;
//! scx lays every point the proved bound asks, so the mesh keeps the chord.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::{PI, TAU};

use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document};
use scx_make::{Path, PathFrame, Piece, Shape, sweep};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_planar::{Region, Segment};
use scx_tess::{Mesh, TessError, TessSpec, tessellate};

const RISE: f64 = 5.0 / TAU;

/// The runner's chord on this body.
const CHORD: f64 = 2.5e-4;

fn pipe(turns: f64, doc: Document) -> Brep {
    let disk = Region::new(
        vec![Segment::circle(Point2::new(0.0, 0.0), 1.0, Sense::Forward)],
        Vec::new(),
        doc.resolution(),
    )
    .unwrap();
    let path = Path::new(
        &[Piece::Helix {
            centre: Point3::ORIGIN,
            axis: UnitVec3::Z,
            start: Point3::new(10.0, 0.0, 0.0),
            angle: turns * TAU,
            rise: RISE,
        }],
        doc.resolution(),
    )
    .unwrap();
    let plane = Frame::new(
        Point3::new(10.0, 0.0, 0.0),
        Vec3::new(0.0, 10.0, RISE),
        Vec3::X,
    )
    .unwrap();
    sweep(
        &disk,
        &plane,
        &path,
        &PathFrame::Shaped(Shape::PLAIN),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

/// The volume the triangles enclose, about the first vertex.
fn enclosed(mesh: &Mesh) -> f64 {
    let o = mesh.positions[0];
    mesh.triangles
        .iter()
        .map(|t| {
            let [a, b, c] = t.map(|i| mesh.positions[i as usize] - o);
            a.dot(b.cross(c)) / 6.0
        })
        .sum()
}

#[test]
fn a_helical_pipe_wall_past_four_million_points_meshes_within_its_chord() {
    let turns = 16.0;
    let doc = Document::default();
    let body = pipe(turns, doc);
    let spec = TessSpec::new(Length::from_mm(CHORD), body.resolution()).unwrap();
    let mesh = tessellate(&body, &spec, &mut Budget::unlimited(), &Stop::new()).unwrap();
    // The wall's lattice alone is past the 4e6 it was once refused at.
    assert!(mesh.positions.len() > 4_000_000, "{}", mesh.positions.len());
    for (face, bound) in &mesh.chord_bound {
        assert!(bound.mm() <= CHORD, "{face:?}: chord bound {}", bound.mm());
    }
    // Every point of the surface is within the chord of the mesh, so the volume the mesh
    // encloses is the solid's, less at most the chord over the surface's area.
    let length = turns * fmath::hypot(TAU * 10.0, 5.0);
    let (volume, area) = (PI * length, TAU * length + 2.0 * PI);
    let v = enclosed(&mesh);
    assert!(
        (v - volume).abs() <= CHORD * area,
        "volume {v} want {volume} within {}",
        CHORD * area
    );
}

#[test]
fn a_lattice_the_budget_cannot_pay_for_runs_it_out() {
    let doc = Document::default();
    let body = pipe(16.0, doc);
    let spec = TessSpec::new(Length::from_mm(CHORD), body.resolution()).unwrap();
    // The wall needs over 4e6 points, a unit each; the edges and the caps take far fewer.
    let r = tessellate(&body, &spec, &mut Budget::new(1_000_000), &Stop::new());
    assert!(
        matches!(r, Err(TessError::Exhausted { limit: 1_000_000 })),
        "{:?}",
        r.map(|m| m.positions.len())
    );
}
