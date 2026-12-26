// Written for solidcorex. Apache-2.0.
//! SolidCraft's surface loft along a centerline (`loft_centerline_tests.rs`, #36041, row PF7810),
//! restated on `loft_centerline_sheet`: the walls of a quarter and of half a torus, no ends.
//! Its two spline centerlines are `loft_centerline_spline.rs` (row PF7821).

use core::f64::consts::PI;

use scx_brep::Brep;
use scx_make::loft::{Section, loft_centerline_sheet};
use scx_make::{Path, Piece};
use scx_num::vector3d::{Point3, UnitVec3, Vec3};

use super::{circle, clean, close, doc, measure, p3, plane, run, v3};

const R: f64 = 20.0;

fn ring(at: Point3, x: Vec3) -> Section {
    Section::new(plane(at, x, v3(0.0, 0.0, 1.0)), circle(5.0))
}

fn walls(sections: &[Section], pieces: &[Piece]) -> Brep {
    let path = Path::new(pieces, doc().resolution()).unwrap();
    let made = run(|cx| loft_centerline_sheet(sections, &path, cx)).unwrap();
    assert_eq!((made.faces.start, made.faces.end), (None, None));
    clean(&made.body);
    assert!(
        made.body.edges().any(|e| e.fins().len() == 1),
        "the ends are open"
    );
    made.body
}

fn arc(from: Point3, angle: f64) -> Piece {
    Piece::Arc {
        centre: Point3::ORIGIN,
        axis: UnitVec3::Z,
        start: from,
        angle,
    }
}

/// `a_surface_loft_along_a_quarter_circle_makes_the_walls_of_a_quarter_torus` and
/// `a_surface_loft_follows_a_3d_sketch_arc_as_the_arc` (a sketch's arc and a 3D sketch's are one
/// piece here), circles of radius 5 at the ends of a quarter circle of radius 20: by Pappus
/// `2 pi 5 * (pi 20 / 2)`. `a_surface_loft_between_sections_on_one_plane_follows_a_half_circle`,
/// the half circle in two arcs, its ends on one plane: `2 pi 5 * pi 20`.
#[test]
fn circles_along_arcs_make_the_walls_of_part_of_a_torus() {
    let start = ring(p3(R, 0.0, 0.0), v3(1.0, 0.0, 0.0));
    let end = ring(p3(0.0, R, 0.0), v3(0.0, 1.0, 0.0));
    let far = ring(p3(-R, 0.0, 0.0), v3(1.0, 0.0, 0.0));
    let quarter = arc(p3(R, 0.0, 0.0), PI / 2.0);
    let rest = arc(p3(0.0, R, 0.0), PI / 2.0);
    for (what, sections, pieces, want) in [
        (
            "quarter",
            [start.clone(), end],
            vec![quarter],
            100.0 * PI * PI,
        ),
        ("half", [start, far], vec![quarter, rest], 200.0 * PI * PI),
    ] {
        let a = measure(&walls(&sections, &pieces)).area;
        assert!(close(a, want, 1e-3), "{what}: area {a} for {want}");
    }
}
