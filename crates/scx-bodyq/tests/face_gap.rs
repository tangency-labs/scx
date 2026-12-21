// Written for solidcorex. Apache-2.0.
//! How far a face strays from another surface, as trimmed (row `PF6250`): a plate's top with
//! a round hole against a sphere a little above it, whose distance from the plate's plane
//! peaks over the hole. The pin has no such query (it samples points).
#![allow(clippy::unwrap_used, clippy::panic)]

use crate::along_common;

use along_common::doc;
use scx_bodyq::{BodyqError, FaceGap, face_surface, face_surface_gap};
use scx_brep::FaceId;
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Sphere, Surface};
use scx_testkit::bodies::made::{Hole, plate};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// The sphere of radius `100 + d` about `(10, 5, 102)`: `d` from the plate's top `z = 2` at
/// the hole's middle `(10, 5)`, and `|sqrt(rho^2 + 100^2) - 100 - d|` from its points `rho`
/// off that middle.
fn dome(d: f64) -> Surface {
    let f = Frame::new(Point3::new(10.0, 5.0, 102.0), Vec3::Z, Vec3::X).unwrap();
    Sphere::new(f, mm(100.0 + d), Sense::Forward)
        .unwrap()
        .into()
}

fn gap_at(rho2: f64, d: f64) -> f64 {
    ((rho2 + 1e4_f64).sqrt() - 100.0 - d).abs()
}

fn run(
    body: &scx_brep::Brep,
    face: FaceId,
    cell: Option<Extent2d>,
    to: &Surface,
    allowance: f64,
) -> Result<FaceGap, BodyqError> {
    face_surface_gap(
        body,
        face,
        cell,
        to,
        mm(allowance),
        &mut Budget::new(1 << 22),
        &Stop::new(),
    )
}

#[test]
fn a_holed_plate_top_against_a_dome_over_its_hole() {
    let hole = Hole {
        centre: [10.0, 5.0],
        radius: 3.0,
    };
    let m = plate(&Frame::WORLD, [20.0, 10.0], mm(2.0), &[hole], &doc()).unwrap();
    let top = m.faces.end;
    let d = 0.05;
    let to = dome(d);
    // The cell over the hole, `[7, 13] x [2, 8]`: of the face only the ring `rho >= 3` out
    // to the corners `rho^2 = 18`. The dome is `d` off at the hole's middle, under `0.0051`
    // at its rim, and `0.03996` at the cell's corners, the face's farthest there.
    let s = face_surface(&m.body, top).unwrap();
    let uv = |x: f64, y: f64| {
        s.closest_point(
            Point3::new(x, y, 2.0),
            None,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .uv
    };
    let (a, b) = (uv(7.0, 2.0), uv(13.0, 8.0));
    let cell = Extent2d::from_bounds(a.x.min(b.x), a.y.min(b.y), a.x.max(b.x), a.y.max(b.y));
    let corner = gap_at(18.0, d);
    assert!(corner < 0.045 && d > 0.045, "{corner}");
    match run(&m.body, top, cell, &to, 0.045).unwrap() {
        FaceGap::Bounded { gap } => assert!(gap.mm() >= corner && gap.mm() <= 0.045, "{gap:?}"),
        other => panic!("the hole is not the face's: {other:?}"),
    }
    // Under the corners' distance a point of the ring is proved past it.
    match run(&m.body, top, cell, &to, 0.035).unwrap() {
        FaceGap::Exceeds {
            at, gap_at_least, ..
        } => {
            let (dx, dy) = (at.x - 10.0, at.y - 5.0);
            let rho2 = dx * dx + dy * dy;
            assert!(rho2 >= 9.0 - 1e-9 && (at.z - 2.0).abs() < 1e-9, "{at:?}");
            assert!(
                gap_at_least.mm() > 0.035 && gap_at_least.mm() <= gap_at(rho2, d) + 1e-9,
                "{gap_at_least:?} at {at:?}"
            );
        }
        other => panic!("{other:?}"),
    }
    // The whole face: farthest at the plate's corners, `rho^2 = 125`.
    let far = gap_at(125.0, d);
    match run(&m.body, top, None, &to, far + 1e-3).unwrap() {
        FaceGap::Bounded { gap } => assert!(gap.mm() >= far && gap.mm() <= far + 1e-3, "{gap:?}"),
        other => panic!("{other:?}"),
    }
    assert!(matches!(
        run(&m.body, top, None, &to, far - 1e-3).unwrap(),
        FaceGap::Exceeds { .. }
    ));
    // The budget ends it undecided, with the bracket reached.
    let r = face_surface_gap(
        &m.body,
        top,
        None,
        &to,
        mm(far + 1e-3),
        &mut Budget::new(5),
        &Stop::new(),
    )
    .unwrap();
    assert!(matches!(r, FaceGap::Undecided { .. }), "{r:?}");
}
