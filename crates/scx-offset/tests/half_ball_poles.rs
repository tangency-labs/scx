// Written for solidcorex. Apache-2.0.
//! A half ball whose flat face's rim runs through its sphere's poles (the pin's
//! `local_operation::clear_sphere_poles`, tangency-labs/solidcore#3478 and #3479): the flat
//! face moved out or drafted builds as it does with the poles off the rim.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_offset::{Join, draft_faces, offset_faces};
use scx_surface::{Plane, Surface};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn class(b: &Brep) -> Class {
    with_cx(|cx| scx_check::check(b, cx, Scope::Import).unwrap().class)
}

fn counts(b: &Brep) -> [usize; 3] {
    [b.faces().count(), b.edges().count(), b.vertices().count()]
}

/// The ball r 10 at the origin less x < 0, and its flat face (the disc x = 0). With
/// `poles_on_rim` the sphere's poles are at +-z, on the flat face's rim (a great circle through
/// both); else at +-x, the rim its equator.
fn half_ball(poles_on_rim: bool) -> (Brep, FaceId) {
    let doc = Document::default();
    let frame = if poles_on_rim {
        Frame::WORLD
    } else {
        Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap()
    };
    let ball = scx_make::sphere(&frame, mm(10.0), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let left = scx_make::block(
        &Frame::new(Point3::new(-11.0, -11.0, -11.0), Vec3::Z, Vec3::X).unwrap(),
        [11.0, 22.0, 22.0].map(mm),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let b = with_cx(|cx| boolean(&ball, &left, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let flat = b
        .faces()
        .find(|f| matches!(f.surface(), Surface::Plane(_)))
        .unwrap()
        .id();
    (b, flat)
}

/// The pin's `a_half_balls_flat_face_moves_out_with_its_poles_on_the_rim`: the flat face moved
/// out 0.5 is the ball cut at x = -0.5, a cap of height 10.5, `pi 10.5^2 (30 - 10.5) / 3`,
/// whichever way the poles lie, with the half ball's faces.
#[test]
fn a_half_balls_flat_face_moves_out_with_its_poles_on_the_rim() {
    let want = PI * 110.25 * 19.5 / 3.0;
    for poles_on_rim in [false, true] {
        let (b, flat) = half_ball(poles_on_rim);
        let done = with_cx(|cx| offset_faces(&b, &[(flat, mm(0.5))], Join::Extend, cx))
            .unwrap_or_else(|e| panic!("poles on the rim {poles_on_rim}: {e:?}"));
        let got = vol(&done.body);
        assert!(
            (got - want).abs() <= 1e-9 * want,
            "poles on the rim {poles_on_rim}: {got} vs {want}"
        );
        assert_eq!(
            class(&done.body),
            Class::Solid,
            "poles on the rim {poles_on_rim}"
        );
        assert_eq!(
            counts(&done.body)[0],
            counts(&b)[0],
            "poles on the rim {poles_on_rim}"
        );
    }
}

/// The pin's `a_half_balls_flat_face_drafts_with_its_poles_on_the_rim`: the flat face drafted
/// 3 degrees about its line at z = 0, pulled up, is a plane through the ball's centre, so the
/// result is half the ball again, `2 pi 1000 / 3`, whichever way the poles lie.
#[test]
fn a_half_balls_flat_face_drafts_with_its_poles_on_the_rim() {
    let want = 2.0 * PI * 1000.0 / 3.0;
    let neutral = Plane::new(Frame::WORLD);
    for poles_on_rim in [false, true] {
        let (b, flat) = half_ball(poles_on_rim);
        let done = with_cx(|cx| {
            draft_faces(
                &b,
                &[flat],
                &neutral,
                UnitVec3::Z,
                scx_local::DraftAngle::FromPull(3f64.to_radians()),
                cx,
            )
        })
        .unwrap_or_else(|e| panic!("poles on the rim {poles_on_rim}: {e:?}"));
        let got = vol(&done.body);
        assert!(
            (got - want).abs() <= 1e-9 * want,
            "poles on the rim {poles_on_rim}: {got} vs {want}"
        );
        assert_eq!(
            class(&done.body),
            Class::Solid,
            "poles on the rim {poles_on_rim}"
        );
    }
}

/// The pin's `boss_merging_into_curved_pocket_wall_drafts_at_every_seam_azimuth` (its
/// `local_operation::clear_cone_seams`, solidcraft#26100): a block 40 x 40 x 20 with a pocket
/// r 10 from z = 0 to 15 and a boss r 3 hanging from the pocket's ceiling (z 5 to 15), its axis
/// 8 from the pocket's at 0, -36.87 and +11.42 degrees (where the boss's seam crosses the
/// cone-cone edge, and where the pocket's seam ends on the boss's notch). The block's sides,
/// the pocket's wall and the boss's wall drafted 1.5 degrees about z = 0: the block frustum less
/// the widening pocket frustum plus the overlap of the circles `R(z) = 10 + z tan 1.5` and
/// `r(z) = 3 - z tan 1.5` at 8 apart over z 5 to 15, the pin's
/// `31169.364669662580 - 4899.909825388188 + 223.831247871726 = 26493.286092146118`.
#[test]
fn a_boss_merging_into_a_curved_pocket_wall_drafts_at_every_seam_azimuth() {
    let want = 26_493.286_092_146_118;
    let doc = Document::default();
    let up = |o: [f64; 3]| Frame::new(Point3::new(o[0], o[1], o[2]), Vec3::Z, Vec3::X).unwrap();
    let neutral = Plane::new(Frame::WORLD);
    for (bx, by) in [(8.0, 0.0), (6.4, -4.8), (792.0 / 101.0, 160.0 / 101.0)] {
        let block = scx_make::block(
            &up([-20.0, -20.0, 0.0]),
            [40.0, 40.0, 20.0].map(mm),
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body;
        let pocket = scx_make::cylinder(
            &up([0.0; 3]),
            mm(10.0),
            mm(15.0),
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body;
        let boss = scx_make::cylinder(
            &up([bx, by, 5.0]),
            mm(3.0),
            mm(10.0),
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body;
        let b = with_cx(|cx| boolean(&block, &pocket, BooleanOp::Subtract, cx))
            .unwrap()
            .body;
        let b = with_cx(|cx| boolean(&b, &boss, BooleanOp::Union, cx))
            .unwrap()
            .body;
        let sides: Vec<FaceId> = b
            .faces()
            .filter(|f| match f.surface() {
                Surface::Plane(p) => p.frame().z().as_vec().z.abs() < 0.5,
                Surface::Cylinder(_) => true,
                _ => false,
            })
            .map(scx_brep::Face::id)
            .collect();
        let done = with_cx(|cx| {
            draft_faces(
                &b,
                &sides,
                &neutral,
                UnitVec3::Z,
                scx_local::DraftAngle::FromPull(1.5f64.to_radians()),
                cx,
            )
        })
        .unwrap_or_else(|e| panic!("boss at ({bx}, {by}): {e:?}"));
        let got = vol(&done.body);
        assert!(
            (got - want).abs() <= 1e-9 * want,
            "boss at ({bx}, {by}): {got} vs {want}"
        );
        assert_eq!(class(&done.body), Class::Solid, "boss at ({bx}, {by})");
    }
}

/// A 30 x 30 x 15 block with the ball r 10 about the middle of its top face taken out (a
/// half-ball pocket, its sphere facing in), and its top face. With `poles_on_rim` the sphere's
/// poles are at +-x, on the pocket's rim; else at +-z, one at the pocket's floor.
fn pocket(poles_on_rim: bool) -> (Brep, FaceId) {
    let doc = Document::default();
    let at = Point3::new(0.0, 0.0, 15.0);
    let frame = if poles_on_rim {
        Frame::new(at, Vec3::X, Vec3::Y).unwrap()
    } else {
        Frame::new(at, Vec3::Z, Vec3::X).unwrap()
    };
    let ball = scx_make::sphere(&frame, mm(10.0), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let block = scx_make::block(
        &Frame::new(Point3::new(-15.0, -15.0, 0.0), Vec3::Z, Vec3::X).unwrap(),
        [30.0, 30.0, 15.0].map(mm),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let b = with_cx(|cx| boolean(&block, &ball, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let top = b
        .faces()
        .find(|f| match f.surface() {
            Surface::Plane(p) => (p.frame().origin().z - 15.0).abs() < 1e-9,
            _ => false,
        })
        .unwrap()
        .id();
    (b, top)
}

/// The pocketed block's top face moved down and up 0.5, whichever way the pocket sphere's
/// poles lie: down, the block less the ball's cap of height 9.5, `13050 - pi 9.5^2 20.5 / 3`;
/// up, the pocket's sphere runs on past its equator, `13950 - 2000 pi / 3 - pi (50 - 1 / 24)`.
/// The pin (303f928276) builds all four to these volumes.
#[test]
fn a_pocketed_blocks_top_face_moves_with_the_pockets_poles_on_its_rim() {
    for (d, want) in [
        (-0.5, 13050.0 - PI * 90.25 * 20.5 / 3.0),
        (0.5, 13950.0 - 2000.0 * PI / 3.0 - PI * (50.0 - 1.0 / 24.0)),
    ] {
        for poles_on_rim in [false, true] {
            let (b, top) = pocket(poles_on_rim);
            let done = with_cx(|cx| offset_faces(&b, &[(top, mm(d))], Join::Extend, cx))
                .unwrap_or_else(|e| panic!("move {d}, poles on the rim {poles_on_rim}: {e:?}"));
            let got = vol(&done.body);
            assert!(
                (got - want).abs() <= 1e-9 * want,
                "move {d}, poles on the rim {poles_on_rim}: {got} vs {want}"
            );
            assert_eq!(
                class(&done.body),
                Class::Solid,
                "move {d}, poles on the rim {poles_on_rim}"
            );
        }
    }
}
