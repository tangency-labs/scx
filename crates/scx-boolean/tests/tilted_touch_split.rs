// Written for solidcorex. Apache-2.0.
//! A hole tilted a hair into or away from a block's side, where untilted it would touch the
//! side along a line and part the block in two (PF3189, linemeet-review-1 p10).
//!
//! A block 31 x 29 x 10 less a disc of radius 25 about (18.5, 4), tangent to the back side
//! y = 29 from inside, cut through: two posts meeting only along the line x = 18.5, y = 29.
//! scx refuses that cut `ThinnerThanResolution` (the opened wall would leave two solids
//! sharing nothing, a body split: Brett's sub-resolution ruling (c), 12-10; ruling B of 12-12
//! keeps it refused until the four-fin answer is built, PF3057). Tilted by `t` radians about
//! x, the hole's tangent ruling leans off the side by at most `t` times the block's height
//! plus the pivot's distance, under the zone: by clause (a) the same place as the touch.
//!
//! Before PF3189 the tilted cut built the two posts apart through an opened mouth, Full not
//! clean: leaning into the side the hole passes the plane, so the wall's piece between the
//! mouth's lines was not read as lying on it and the guard never saw it dropped; leaning
//! away it was read as a lone piece, held only against a lump removed whole. The pin builds
//! the touch and the translated hole as an edge of four fins (valid), the tilt into the side
//! as a body failing its own check (`bug:tilted-touch-cut-fails-check`), and the tilt away as
//! 8 faces (valid).
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_boolean::{BooleanError, BooleanOp, BooleanRefusal, boolean};
use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{block, cylinder};

fn frame(o: [f64; 3], z: [f64; 3]) -> Frame {
    let zv = Vec3::new(z[0], z[1], z[2]);
    let x = Vec3::new(1.0, 0.0, 0.0);
    let x = x - zv * (x.dot(zv) / zv.dot(zv));
    Frame::new(Point3::new(o[0], o[1], o[2]), zv, x).unwrap()
}

fn plate() -> Brep {
    block(
        &frame([0.0; 3], [0.0, 0.0, 1.0]),
        [31.0, 29.0, 10.0].map(Length::from_mm),
        &Document::default(),
    )
    .unwrap()
    .body
}

/// The disc of radius 25 about (18.5, 4) through the plate (z -1 to 11), tilted `t` about x
/// at height `pivot`: its axis is (0, t, 1), so its tangent ruling stands `t (z - pivot)` past
/// the side y = 29 at height `z`.
fn tilted_disc(t: f64, pivot: f64) -> Brep {
    let start = [18.5, 4.0 - t * (pivot + 1.0), -1.0];
    cylinder(
        &frame(start, [0.0, t, 1.0]),
        Length::from_mm(25.0),
        Length::from_mm(12.0),
        &Document::default(),
    )
    .unwrap()
    .body
}

#[test]
fn a_hole_tilted_a_hair_at_a_blocks_side_is_refused_as_the_touch_is() {
    let plate = plate();
    // Leaning into the side (passing it over the whole height, or over half of it with the
    // pivot in the middle) and away from it; the largest lean 1.1e-6, a tenth of the zone.
    for (t, pivot) in [
        (1e-7, -1.0),
        (-1e-7, -1.0),
        (1e-7, -11.0),
        (1e-7, 5.0),
        (-1e-7, 5.0),
        (4e-7, 0.0),
        (-4e-7, 0.0),
    ] {
        let got = boolean(
            &plate,
            &tilted_disc(t, pivot),
            BooleanOp::Subtract,
            &mut PlainCx::new().cx(&Document::default()),
        );
        assert!(
            matches!(
                got,
                Err(BooleanError::Refused(
                    BooleanRefusal::ThinnerThanResolution { .. }
                ))
            ),
            "t {t:e} pivot {pivot}: {:?}",
            got.map(|d| d.body.regions().filter(|g| g.is_solid()).count())
        );
    }
}
