// Written for solidcorex. Apache-2.0.
//! `thicken` of a closed sheet whose creases are closed circles (row `PF2720`): a ring of
//! polygonal section, the polygon turned a whole turn as a sheet (`scx_make::revolve_sheet`).
//! Every crease is a parallel circle between two walls, met at its one vertex only by the
//! walls' seams, so no wall or third face ends it: the vertex's offset is where a seam's image
//! crosses the crease's image. Each result is held to its Pappus volume (the section's two
//! offset polygons, the creases met by `Join::Extend`, about the section's centroid), the
//! check (`Solid`, two shells round a void) and equal record bytes on a second run.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::TAU;

use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_make::Turn;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, Thicken, thicken};
use scx_planar::{Region, Segment};

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// The closed polygon `pts` (in the frame's `x, y` plane: x the radius, y along the axis)
/// turned a whole turn about the world's y axis, as a sheet.
fn ring(pts: &[[f64; 2]]) -> Brep {
    let n = pts.len();
    let segs = (0..n)
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % n]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect();
    let d = Document::default();
    let region = Region::new(segs, vec![], d.resolution()).unwrap();
    let world = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    scx_make::revolve_sheet(&region, &world, Turn::Full, &mut PlainCx::new().cx(&d))
        .unwrap()
        .body
}

/// The regular hexagon of side 10 about radius 40, two corners on the mid plane.
fn hexagon() -> Vec<[f64; 2]> {
    let h = 10.0 * 3.0_f64.sqrt() / 2.0;
    vec![
        [50.0, 0.0],
        [45.0, h],
        [35.0, h],
        [30.0, 0.0],
        [35.0, -h],
        [45.0, -h],
    ]
}

/// A regular hexagon's area from its apothem.
fn hex_area(apothem: f64) -> f64 {
    2.0 * 3.0_f64.sqrt() * apothem * apothem
}

fn toward(x: f64, t: f64) -> Thicken {
    Thicken::Toward {
        point: Point3::new(x, 0.0, 0.0),
        thickness: Length::from_mm(t),
    }
}

/// Holds a thicken to its volume, two shells round a void, the check and a second run's
/// bytes.
fn held(b: &Brep, how: Thicken, want: f64, faces: usize) {
    let run =
        || with_cx(|cx| thicken(b, how, Join::Extend, cx)).unwrap_or_else(|e| panic!("{e:?}"));
    let made = run().body;
    let v = volume(
        &made,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    assert!((v - want).abs() <= 1e-9 * want, "volume {v} != {want}");
    assert_eq!(made.faces().count(), faces);
    assert_eq!(made.regions().filter(|r| r.is_solid()).count(), 1);
    let class = with_cx(|cx| scx_check::check(&made, cx, Scope::Import).unwrap().class);
    assert_eq!(class, Class::Solid);
    assert_eq!(
        scx_record::encode(&made).unwrap(),
        scx_record::encode(&run().body).unwrap()
    );
}

#[test]
fn a_hexagonal_ring_sheet_thickens_both_ways_to_a_hollow_solid() {
    let sheet = ring(&hexagon());
    let a = 10.0 * 3.0_f64.sqrt() / 2.0;
    let pappus = |outer: f64, inner: f64| TAU * 40.0 * (hex_area(outer) - hex_area(inner));
    // Toward the section's centre: the wall between apothems a - 2 and a.
    held(&sheet, toward(40.0, 2.0), pappus(a, a - 2.0), 12);
    // Away from it: the creases' offsets meet past the corners, apothems a and a + 2.
    held(&sheet, toward(60.0, 2.0), pappus(a + 2.0, a), 12);
    // Both ways, one each side.
    held(
        &sheet,
        Thicken::Both {
            out: Length::from_mm(1.0),
            inside: Length::from_mm(1.0),
        },
        pappus(a + 1.0, a - 1.0),
        12,
    );
}

#[test]
fn a_rectangular_ring_sheet_thickens_both_ways_to_a_hollow_solid() {
    // Cylinders and plane annuli: radii 30..50, height 10.
    let sheet = ring(&[[30.0, -5.0], [50.0, -5.0], [50.0, 5.0], [30.0, 5.0]]);
    let pappus = |w: f64, h: f64, wi: f64, hi: f64| TAU * 40.0 * (w * h - wi * hi);
    held(&sheet, toward(40.0, 2.0), pappus(20.0, 10.0, 16.0, 6.0), 8);
    held(&sheet, toward(60.0, 2.0), pappus(24.0, 14.0, 20.0, 10.0), 8);
}
