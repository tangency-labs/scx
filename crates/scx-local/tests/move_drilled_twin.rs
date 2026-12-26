// Written for solidcorex. Apache-2.0.
//! PF6531: a drilled block whose faces are stored as their exact NURBS images has its top
//! moved up and down. The bore's wall goes all round, so its loop is written across the
//! wall's seam: the moved rim is placed by the wall's turn, as on the analytic body. The pin
//! builds both (45.643805509807656 and 15.214601836602553).
#![allow(clippy::unwrap_used, clippy::panic)]

use crate::common;

use core::f64::consts::PI;

use common::{class, doc, mm, total_area, with_cx};
use scx_bodyq::nurbs_twin_of;
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, FaceId};
use scx_check::Class;
use scx_local::{Motion, move_faces};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

/// A 4 x 4 x 2 block on z = 0 with a round hole of radius 0.5 through its middle, its top and
/// its bore's wall.
fn drilled() -> (Brep, FaceId, FaceId) {
    let d = doc();
    let at = Frame::new(Point3::new(-2.0, -2.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let block =
        scx_make::block(&at, [mm(4.0), mm(4.0), mm(2.0)], &mut PlainCx::new().cx(&d)).unwrap();
    let at = Frame::new(Point3::new(0.0, 0.0, -1.0), Vec3::Z, Vec3::X).unwrap();
    let drill = scx_make::cylinder(&at, mm(0.5), mm(5.0), &mut PlainCx::new().cx(&d)).unwrap();
    let body = with_cx(|cx| boolean(&block.body, &drill.body, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let top = body
        .faces()
        .find(|f| f.uses().all(|u| (u.start().point().z - 2.0).abs() < 1e-9))
        .unwrap()
        .id();
    let wall = body
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .unwrap()
        .id();
    (body, top, wall)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// Moves the top of `body` by `by` and holds the result to the block's closed form,
/// `(16 - pi / 4) (2 + by)`, within the working tolerance over its whole skin.
fn moved(what: &str, body: &Brep, top: FaceId, by: f64) {
    let done = with_cx(|cx| move_faces(body, &[top], Motion::Translate(Vec3::Z * by), cx))
        .unwrap_or_else(|e| panic!("{what} by {by}: {e}"));
    let want = (16.0 - 0.25 * PI) * (2.0 + by);
    let got = vol(&done.body);
    let slack = 1e-6 * total_area(&done.body);
    assert!(
        (got - want).abs() <= slack,
        "{what} by {by}: {got} != {want}"
    );
    assert_eq!(class(&done.body), Class::Solid, "{what} by {by}");
    assert_eq!(done.body.faces().len(), 7, "{what} by {by}");
    assert_eq!(
        done.body.edges().len(),
        body.edges().len(),
        "{what} by {by}"
    );
}

fn both_ways(what: &str, body: &Brep, top: FaceId) {
    moved(what, body, top, 1.0);
    moved(what, body, top, -1.0);
}

#[test]
fn a_drilled_block_s_top_moves() {
    let (body, top, _) = drilled();
    both_ways("analytic", &body, top);
}

#[test]
fn a_drilled_block_s_twin_s_top_moves() {
    let (body, top, _) = drilled();
    let all: Vec<FaceId> = body.faces().map(scx_brep::Face::id).collect();
    let twin = nurbs_twin_of(&body, &all).unwrap();
    assert_eq!(twin.rewritten.len(), 7);
    both_ways("every face a net", &twin.body, top);
}

#[test]
fn a_block_s_top_moves_with_only_its_bore_s_wall_a_net() {
    let (body, top, wall) = drilled();
    let twin = nurbs_twin_of(&body, &[wall]).unwrap();
    assert_eq!(twin.rewritten, vec![wall]);
    both_ways("the wall a net", &twin.body, top);
}

/// Row PF8667: a plate 40 x 30 x 10 with a bore of radius 5 about z, 4 from its side at y = 4,
/// the two pieces of the side moved out and in, the wall a net and every face a net. (Out, the
/// pieces run on toward each other past their own nets' ends, where a moved net is not continued:
/// refused with every face a net.) The wall is 286 degrees of a
/// cylinder, whose net has no period: continued past both its sides over itself, a point there had
/// two places on it, and the pcurve of the rim ran off its end (`Jumps`). The volume is the
/// plate's less the bore's disc cut off at the side.
#[test]
fn the_side_a_bore_is_open_at_moves_on_nets() {
    let d = doc();
    let at = Frame::new(Point3::new(-20.0, -26.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let size = [mm(40.0), mm(30.0), mm(10.0)];
    let plate = scx_make::block(&at, size, &mut PlainCx::new().cx(&d)).unwrap();
    let at = Frame::new(Point3::new(0.0, 0.0, -5.0), Vec3::Z, Vec3::X).unwrap();
    let drill = scx_make::cylinder(&at, mm(5.0), mm(20.0), &mut PlainCx::new().cx(&d)).unwrap();
    let plain = with_cx(|cx| boolean(&plate.body, &drill.body, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let sides: Vec<FaceId> = plain
        .faces()
        .filter(|f| f.uses().all(|u| (u.start().point().y - 4.0).abs() < 1e-9))
        .filter(|f| matches!(f.surface(), Surface::Plane(_)))
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(sides.len(), 2);
    let all: Vec<FaceId> = plain.faces().map(scx_brep::Face::id).collect();
    let walls: Vec<FaceId> = plain
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .map(scx_brep::Face::id)
        .collect();
    let twin = nurbs_twin_of(&plain, &all).unwrap().body;
    let walled = nurbs_twin_of(&plain, &walls).unwrap().body;
    let both: &[f64] = &[0.5, -0.5, -1.5];
    for (what, body, by) in [
        ("analytic", &plain, both),
        ("the wall a net", &walled, both),
        ("every face a net", &twin, &[-0.5, -1.5]),
    ] {
        for &by in by {
            let done = with_cx(|cx| move_faces(body, &sides, Motion::Translate(Vec3::Y * by), cx))
                .unwrap_or_else(|e| panic!("{what} by {by}: {e}"));
            let gap = 4.0 + by;
            let disc = 25.0 * PI - 25.0 * scx_num::fmath::acos(gap / 5.0)
                + gap * (25.0 - gap * gap).sqrt();
            let want = 10.0 * (40.0 * (30.0 + by) - disc);
            let got = vol(&done.body);
            let slack = 1e-6 * total_area(&done.body);
            assert!(
                (got - want).abs() <= slack,
                "{what} by {by}: {got} != {want}"
            );
            assert_eq!(class(&done.body), Class::Solid, "{what} by {by}");
        }
    }
}
