// Written for solidcorex. Apache-2.0.
//! SolidCraft's kernel vertex chamfer tests (`crates/kernel-solidcore/tests/vertex_chamfer.rs`,
//! #24590, row PF3018) as scx library tests. [`vertex_chamfers`] works out each corner's cut,
//! and the caller cuts each corner's tool from the body with a Boolean, as SolidCraft's
//! `chamfer_vertices` does. The corner of a box with distances d1, d2, d3 loses the
//! tetrahedron `d1 d2 d3 / 6` and gains the triangle `½ √((d1 d2)² + (d2 d3)² + (d3 d1)²)`; a
//! corner that is not square loses `⅙ |det|` of its edge vectors to the points. Each test names
//! its SolidCraft test. (A pick off every vertex and an empty pick list are the app's: here a
//! vertex is an id.)

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_blend::{VertexChamfer, VertexChamferRefusal, VertexCut, vertex_chamfers};
use scx_brep::Brep;
use scx_num::vector2d::Point2;
use scx_surface::Surface;

use crate::sc::{
    Where, block, classify, common, cut, extrude_xy, face_area, polygon, sound, vertex_at,
    vertex_cut_tool, vol,
};

/// SolidCraft's 10 x 20 x 30 block from the origin.
fn the_block() -> Brep {
    block([0.0; 3], [10.0, 20.0, 30.0])
}

/// The cuts of the corners at `at`, each with `distances`.
fn cuts(
    b: &Brep,
    at: &[[f64; 3]],
    distances: [f64; 3],
) -> Result<Vec<VertexCut>, VertexChamferRefusal> {
    let asks: Vec<VertexChamfer> = at
        .iter()
        .map(|&p| VertexChamfer {
            vertex: vertex_at(b, p),
            distances,
        })
        .collect();
    vertex_chamfers(b, &asks)
}

/// SolidCraft's `chamfer_vertices`: each corner's tool cut from the body, after the material
/// the tool meets in the body is confirmed to be the corner's tetrahedron alone (to 1e-6 of
/// its own volume, as SolidCraft's adapter checks it). `None` where it is not.
fn chamfered(b: &Brep, at: &[[f64; 3]], distances: [f64; 3]) -> Option<Brep> {
    let mut out = b.clone();
    for c in &cuts(b, at, distances).unwrap() {
        let tool = vertex_cut_tool(c);
        let taken = vol(&common(&out, &tool));
        if (taken - c.volume).abs() > 1e-6 * c.volume {
            return None;
        }
        out = cut(&out, &tool);
    }
    Some(out)
}

/// The areas of the chamfer faces of `made`: its plane faces on a cut's plane.
fn chamfer_areas(made: &Brep, cuts: &[VertexCut]) -> Vec<f64> {
    made.faces()
        .filter(|f| match f.surface() {
            Surface::Plane(p) => {
                let n = p.normal(Point2::new(0.0, 0.0));
                cuts.iter().any(|c| n.dot(*c.plane.0).abs() > 1.0 - 1e-12)
            }
            _ => false,
        })
        .map(face_area)
        .collect()
}

fn close(got: f64, want: f64, what: &str) {
    assert!(
        (got - want).abs() <= 1e-7 * want.abs().max(1.0),
        "{what}: {got} vs {want}"
    );
}

/// `vertex_chamfer.rs::a_box_corner_loses_its_tetrahedron_and_gains_one_triangle`: d = 2 at
/// the origin takes `8 / 6` and adds one face of area `√3/2 d²`; the corner is gone and what
/// lies behind the cut stays.
#[test]
fn a_box_corner_loses_its_tetrahedron_and_gains_one_triangle() {
    let b = the_block();
    let d = 2.0;
    let made = chamfered(&b, &[[0.0; 3]], [d; 3]).unwrap();
    sound("corner", &made);
    close(vol(&b) - vol(&made), d * d * d / 6.0, "removed");
    assert_eq!(made.faces().count(), 7);
    let areas = chamfer_areas(&made, &cuts(&b, &[[0.0; 3]], [d; 3]).unwrap());
    assert_eq!(areas.len(), 1);
    close(areas[0], 3f64.sqrt() / 2.0 * d * d, "area");
    assert_eq!(
        classify(&made, [0.3, 0.3, 0.3]),
        Where::Outside,
        "the corner is gone"
    );
    assert_eq!(
        classify(&made, [1.0, 1.0, 0.5]),
        Where::Inside,
        "behind the cut stays"
    );
}

/// `vertex_chamfer.rs::unequal_distances_go_along_x_then_y_then_z`: at the far corner, 1
/// along -X, 2 along -Y and 3 along -Z take `1 * 2 * 3 / 6`; the triangle's area is
/// `½ √(2² + 6² + 3²)` and the plane passes through the three points.
#[test]
fn unequal_distances_go_along_x_then_y_then_z() {
    let b = the_block();
    let far = [10.0, 20.0, 30.0];
    let (d1, d2, d3) = (1.0, 2.0, 3.0);
    let made = chamfered(&b, &[far], [d1, d2, d3]).unwrap();
    sound("far corner", &made);
    close(vol(&b) - vol(&made), d1 * d2 * d3 / 6.0, "removed");
    let areas = chamfer_areas(&made, &cuts(&b, &[far], [d1, d2, d3]).unwrap());
    assert_eq!(areas.len(), 1);
    let area = 0.5 * ((d1 * d2) * (d1 * d2) + (d2 * d3) * (d2 * d3) + (d3 * d1) * (d3 * d1)).sqrt();
    close(areas[0], area, "area");
    for p in [[9.0, 20.0, 30.0], [10.0, 18.0, 30.0], [10.0, 20.0, 27.0]] {
        assert_eq!(classify(&made, p), Where::On, "{p:?}");
    }
}

/// `vertex_chamfer.rs::every_corner_of_a_box_at_once`: d = 2 at all eight corners takes
/// `8 * 8 / 6` and adds eight triangles of `√3/2 d²`.
#[test]
fn every_corner_of_a_box_at_once() {
    let b = the_block();
    let d = 2.0;
    let mut corners = Vec::new();
    for x in [0.0, 10.0] {
        for y in [0.0, 20.0] {
            for z in [0.0, 30.0] {
                corners.push([x, y, z]);
            }
        }
    }
    let made = chamfered(&b, &corners, [d; 3]).unwrap();
    sound("eight corners", &made);
    close(vol(&b) - vol(&made), 8.0 * d * d * d / 6.0, "removed");
    assert_eq!(made.faces().count(), 6 + 8);
    let areas = chamfer_areas(&made, &cuts(&b, &corners, [d; 3]).unwrap());
    assert_eq!(areas.len(), 8);
    for a in areas {
        close(a, 3f64.sqrt() / 2.0 * d * d, "area");
    }
}

/// A prism on the right triangle (0, 0), (10, 0), (0, 10), 10 high.
fn prism() -> Brep {
    extrude_xy(
        polygon(&[[0.0, 0.0], [10.0, 0.0], [0.0, 10.0]]),
        vec![],
        0.0,
        10.0,
    )
}

/// `vertex_chamfer.rs::a_corner_of_45_degrees_loses_a_sixth_of_its_determinant`: at
/// (10, 0, 0) the edges leave along -X, (-1, 1, 0)/√2 and +Z; d = 2 gives the points (8, 0, 0),
/// (10 - √2, √2, 0) and (10, 0, 2), |det| = 4√2, so the corner loses `2√2 / 3`, and the
/// triangle's area is `½ √(40 - 16√2)`.
#[test]
fn a_corner_of_45_degrees_loses_a_sixth_of_its_determinant() {
    let b = prism();
    let at = [10.0, 0.0, 0.0];
    let made = chamfered(&b, &[at], [2.0; 3]).unwrap();
    sound("45 degree corner", &made);
    let s = 2f64.sqrt();
    close(vol(&b) - vol(&made), 2.0 * s / 3.0, "removed");
    let areas = chamfer_areas(&made, &cuts(&b, &[at], [2.0; 3]).unwrap());
    assert_eq!(areas.len(), 1);
    close(areas[0], 0.5 * (40.0 - 16.0 * s).sqrt(), "area");
}

/// `vertex_chamfer.rs::what_is_not_a_plain_corner_is_refused`: distances not above 0 or not
/// finite, one as long as its edge, a vertex twice, and two corners whose cuts meet on the
/// 10 long edge between them (5 + 5) are refused; 4.9 + 4.9 builds, taking `2 * 4.9 / 6`.
#[test]
fn what_is_not_a_plain_corner_is_refused() {
    let b = the_block();
    let o = [0.0; 3];
    let refused = |at: &[[f64; 3]], d: [f64; 3]| cuts(&b, at, d).unwrap_err();
    for d in [[0.0, 1.0, 1.0], [-1.0; 3], [f64::NAN; 3]] {
        let e = refused(&[o], d);
        assert!(
            matches!(e, VertexChamferRefusal::Distance { .. }),
            "{d:?}: {e:?}"
        );
    }
    let e = refused(&[o], [10.0, 1.0, 1.0]);
    assert!(matches!(e, VertexChamferRefusal::TooLong { .. }), "{e:?}");
    let e = refused(&[o, o], [1.0; 3]);
    assert!(matches!(e, VertexChamferRefusal::Twice { .. }), "{e:?}");
    let e = refused(&[o, [10.0, 0.0, 0.0]], [5.0, 1.0, 1.0]);
    assert!(matches!(e, VertexChamferRefusal::Overlap { .. }), "{e:?}");
    let both = chamfered(&b, &[o, [10.0, 0.0, 0.0]], [4.9, 1.0, 1.0]).unwrap();
    sound("two corners on one edge", &both);
    close(
        vol(&b) - vol(&both),
        2.0 * 4.9 / 6.0,
        "two corners sharing an edge",
    );
}

/// A 100 x 100 x 40 plate from the origin with a pocket 40 x 40 x 20 open at the top, from
/// (30, 30, 20) to (70, 70, 40).
fn pocketed_plate() -> Brep {
    let plate = block([0.0; 3], [100.0, 100.0, 40.0]);
    let pocket = block([30.0, 30.0, 20.0], [40.0, 40.0, 21.0]);
    cut(&plate, &pocket)
}

/// `vertex_chamfer.rs::a_concave_corner_is_refused_on_a_large_body_too`: the pocket's top
/// corner (30, 30, 40) is concave; its cut's tool meets the 400000 mm³ plate in far more than
/// the d = 1 tetrahedron's 1/6 mm³, so the chamfer is refused (the check is against the
/// tetrahedron's own volume, not the body's).
#[test]
fn a_concave_corner_is_refused_on_a_large_body_too() {
    let plate = pocketed_plate();
    close(
        vol(&plate),
        100.0 * 100.0 * 40.0 - 40.0 * 40.0 * 20.0,
        "the plate",
    );
    assert!(chamfered(&plate, &[[30.0, 30.0, 40.0]], [1.0; 3]).is_none());
}

/// `vertex_chamfer.rs::a_convex_corner_of_a_large_body_loses_exactly_d_cubed_over_six`: the
/// plate's corner at the origin is convex; d = 1 takes exactly 1/6 mm³ of 400000 mm³ and adds
/// one face.
#[test]
fn a_convex_corner_of_a_large_body_loses_exactly_d_cubed_over_six() {
    let plate = pocketed_plate();
    let made = chamfered(&plate, &[[0.0; 3]], [1.0; 3]).unwrap();
    sound("plate corner", &made);
    close(vol(&plate) - vol(&made), 1.0 / 6.0, "removed");
    assert_eq!(
        chamfer_areas(&made, &cuts(&plate, &[[0.0; 3]], [1.0; 3]).unwrap()).len(),
        1
    );
}
