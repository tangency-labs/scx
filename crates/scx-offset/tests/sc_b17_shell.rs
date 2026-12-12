// Written for solidcorex. Apache-2.0.
//! SolidCraft's shell of a stepped plate thicker than half the step (row `PF3018`, batch B17;
//! SolidCraft `crates/engine/src/tests/robustness.rs::shell_thicker_than_half_a_step_keeps_the_step_solid`
//! at 3ca17ff6e4): a 30 x 35 x 7.5 plate with a 22.5 x 5 x 5 step cut from its top back
//! corner, hollowed to 1.5 open at its back face. The wall is held to its closed form.

#![allow(clippy::unwrap_used, clippy::panic, missing_docs)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, shell};
use scx_surface::Surface;

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn block(corner: [f64; 3], size: [f64; 3]) -> Brep {
    let f = Frame::new(
        Point3::new(corner[0], corner[1], corner[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    with_cx(|cx| scx_make::block(&f, size.map(Length::from_mm), cx))
        .unwrap()
        .body
}

/// The plane face at y = `y`.
fn face_at_y(b: &Brep, y: f64) -> FaceId {
    b.faces()
        .find(|f| match f.surface() {
            Surface::Plane(s) => {
                s.frame().z().as_vec().y.abs() > 1.0 - 1e-12
                    && (s.frame().origin().y - y).abs() < 1e-9
            }
            _ => false,
        })
        .unwrap()
        .id()
}

/// SolidCraft's `shell_thicker_than_half_a_step_keeps_the_step_solid`: the plate x 0..30,
/// y 0..35, z 0..7.5 less the block x 0..22.5, y 30..50, z 2.5..25 (a 22.5 x 5 x 5 step),
/// hollowed 1.5 inward open at its y = 35 face. The step is 5 thick and the wall 1.5, so no
/// point under the step is more than 1.25 from its top or bottom: none of it is cavity. The
/// cavity is the 4.5 high prism over the plate's inside 27 x 33.5 less the step's 22.5 x 6.5
/// (to y = 28.5): the shell is `30 35 7.5 - 22.5 5 5 - 4.5 (27 33.5 - 22.5 6.5)`, one clean
/// solid.
#[test]
fn shell_thicker_than_half_a_step_keeps_the_step_solid() {
    let plate = block([0.0; 3], [30.0, 35.0, 7.5]);
    let notch = block([0.0, 30.0, 2.5], [22.5, 20.0, 22.5]);
    let stepped = with_cx(|cx| boolean(&plate, &notch, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let open = face_at_y(&stepped, 35.0);
    let shelled = with_cx(|cx| shell(&stepped, &[open], Length::from_mm(-1.5), Join::Extend, cx))
        .unwrap_or_else(|e| panic!("{e:?}"))
        .body;
    let body = 30.0 * 35.0 * 7.5 - 22.5 * 5.0 * 5.0;
    let cavity = 4.5 * (27.0 * 33.5 - 22.5 * 6.5);
    let got = volume(
        &shelled,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    assert!((got - (body - cavity)).abs() < 1e-6, "{got}");
    assert_eq!(shelled.lumps().count(), 1);
    let r = with_cx(|cx| scx_check::check(&shelled, cx, Scope::Full)).unwrap();
    assert!(r.is_clean() && r.class == Class::Solid, "{r:?}");
}
