// Written for solidcorex. Apache-2.0.
//! `delete_faces` of a hole that runs 1e-4 inside a cut ball's rim (#19692, row PF1277): the
//! ball r 1200 cut flat at z = 720 (its rim r 960) less a blind hole r 115, 960 deep from
//! z = -240, on an axis at x = 844.9999. The sphere's box meets the hole's, so only a closed
//! form clears it: every deleted face lies strictly inside the ball (the hole's top rim at
//! sqrt(959.9999^2 + 720^2) = 1199.99992 from the centre), and the plane the heal runs on
//! drops the hole's loop. The healed body is the cut ball,
//! (4/3) pi 1200^3 - pi 480^2 (3 1200 - 480) / 3. A hole whose wall reaches past the ball is
//! not cleared that way. Two holes r 10 whose boxes overlap but whose walls keep 1.21 apart
//! are cleared by the first hole's tube: one deleted leaves the block less the other. A hole near a
//! wall is deleted however the wall leans to the axes (row PF9445).
#![allow(clippy::unwrap_used, clippy::panic)]

use crate::common;

use core::f64::consts::PI;

use common::{class, mm, rel, with_cx};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::{Brep, FaceId};
use scx_check::Class;
use scx_local::delete_faces;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

fn up(o: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut scx_brep::op::Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The cut ball less a hole r 115 on an axis at `x`, from z = -240 up 960 (to the cut), and
/// the hole's faces: its wall and its floor.
fn drilled(x: f64) -> (Brep, Vec<FaceId>) {
    let ball = with_cx(|cx| scx_make::sphere(&up([0.0; 3]), mm(1200.0), cx))
        .unwrap()
        .body;
    let above = with_cx(|cx| {
        scx_make::block(
            &up([-1201.0, -1201.0, 720.0]),
            [2402.0, 2402.0, 1200.0].map(mm),
            cx,
        )
    })
    .unwrap()
    .body;
    let hole = with_cx(|cx| scx_make::cylinder(&up([x, 0.0, -240.0]), mm(115.0), mm(960.0), cx))
        .unwrap()
        .body;
    let cut = with_cx(|cx| boolean(&ball, &above, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let b = with_cx(|cx| boolean(&cut, &hole, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let faces = b
        .faces()
        .filter(|f| match f.surface() {
            Surface::Cylinder(_) => true,
            Surface::Plane(_) => f.bounding_box().is_some_and(|b| b.max().z < 0.0),
            _ => false,
        })
        .map(scx_brep::Face::id)
        .collect();
    (b, faces)
}

#[test]
fn a_hole_just_inside_a_cut_balls_rim_deletes_to_the_cut_ball() {
    let (b, faces) = drilled(844.9999);
    assert_eq!(faces.len(), 2);
    let out = with_cx(|cx| delete_faces(&b, &faces, cx)).unwrap().body;
    let want = 4.0 / 3.0 * PI * (1200.0 * 1200.0 * 1200.0)
        - PI * (480.0 * 480.0) * (3.0 * 1200.0 - 480.0) / 3.0;
    let v = vol(&out);
    assert!(rel(v, want) <= 1e-9, "{v} != {want}");
    assert_eq!(class(&out), Class::Solid);
    assert_eq!(out.faces().count(), 2);
}

/// A block 100 x 100 x 50 less two holes r 10, 30 deep from its top, on axes at (30, 30) and
/// (45, 45): 21.21 apart, so their walls keep 1.21 apart while their boxes overlap.
#[test]
fn a_hole_beside_another_deletes_to_the_block_less_the_other() {
    let block = with_cx(|cx| scx_make::block(&up([0.0; 3]), [100.0, 100.0, 50.0].map(mm), cx))
        .unwrap()
        .body;
    let hole = |x: f64| {
        with_cx(|cx| scx_make::cylinder(&up([x, x, 20.0]), mm(10.0), mm(30.0), cx))
            .unwrap()
            .body
    };
    let mut b = block;
    for x in [30.0, 45.0] {
        b = with_cx(|cx| boolean(&b, &hole(x), BooleanOp::Subtract, cx))
            .unwrap()
            .body;
    }
    // The first hole's wall and floor: faces above z = 19 whose box ends before x = 41.
    let faces: Vec<FaceId> = b
        .faces()
        .filter(|f| {
            f.bounding_box()
                .is_some_and(|b| b.max().x < 41.0 && b.min().z > 19.0)
        })
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(faces.len(), 2);
    let out = with_cx(|cx| delete_faces(&b, &faces, cx)).unwrap().body;
    let want = 100.0 * 100.0 * 50.0 - PI * 100.0 * 30.0;
    let v = vol(&out);
    assert!(rel(v, want) <= 1e-9, "{v} != {want}");
    assert_eq!(class(&out), Class::Solid);
}

/// Row `PF9445`: a blind hole near a wall that leans to the axes, a bar's round one or a flat, is
/// deleted at every angle, with a flat floor and with a step above it. Its faces' boxes along the axes
/// cross the wall, the hole keeps clear of it.
#[test]
fn a_hole_near_a_wall_is_deleted_at_every_angle() {
    let cylinder =
        |o, r, h| with_cx(|cx| scx_make::cylinder(&up(o), mm(r), mm(h), cx).unwrap().body);
    let cut = |a: &Brep, b: &Brep| {
        with_cx(|cx| boolean(a, b, BooleanOp::Subtract, cx))
            .unwrap()
            .body
    };
    let bar = cylinder([0.0; 3], 12.0, 24.0);
    for turn in [0.0, 0.3, 0.8, 1.6, 2.4] {
        let (s, c) = (fmath::sin(turn), fmath::cos(turn));
        // a slab standing on its long side, its wall 12 from the origin that way
        let frame = Frame::new(
            Point3::new(12.0 * c + 20.0 * s, 12.0 * s - 20.0 * c, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(-s, c, 0.0),
        )
        .unwrap();
        let slab = with_cx(|cx| {
            let size = [40.0, 30.0, 24.0].map(mm);
            scx_make::block(&frame, size, cx).unwrap().body
        });
        for (what, part) in [("bar", &bar), ("slab", &slab)] {
            let whole = vol(part);
            for step in [false, true] {
                // to 0.05 short of the wall
                let at = |z: f64| [10.75 * c, 10.75 * s, z];
                let mut b = cut(part, &cylinder(at(21.0), 1.2, 6.0));
                if step {
                    b = cut(&b, &cylinder(at(18.0), 0.7, 6.0));
                }
                let holes: Vec<FaceId> = (b.faces())
                    .filter(|f| {
                        f.bounding_box()
                            .is_some_and(|b| b.max().x - b.min().x < 3.0 && b.min().z > 17.0)
                    })
                    .map(scx_brep::Face::id)
                    .collect();
                assert_eq!(holes.len(), if step { 4 } else { 2 });
                let out = with_cx(|cx| delete_faces(&b, &holes, cx))
                    .unwrap_or_else(|e| panic!("{what} at {turn}, step {step}: {e}"))
                    .body;
                assert!(rel(vol(&out), whole) <= 1e-12, "{what} at {turn}");
                assert_eq!(out.faces().count(), part.faces().count());
            }
        }
    }
}
