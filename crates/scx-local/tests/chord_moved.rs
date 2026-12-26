// Written for solidcorex. Apache-2.0.
//! A plane that cuts a sliver off a cylinder or a cone along two rulings, moved parallel to itself
//! (row `PF7800`, beside solidcore #37586): each ruling runs on along its own side of the round,
//! however short it is. A wall tangent to the round is the other case (`shell_opened_at_law_round.rs`
//! in scx-offset): it has one ruling, and a side to choose.
#![allow(clippy::unwrap_used, clippy::panic)]

use crate::common;

use common::{class, mm, with_cx};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::Brep;
use scx_brep::op::Scratch;
use scx_check::Class;
use scx_local::replace_faces;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Plane, Surface};

const RADIUS: f64 = 100.0;

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The distance from the axis of a chord `half` wide to each side.
fn chord(half: f64) -> f64 {
    (RADIUS * RADIUS - half * half).sqrt()
}

/// The way out through the cut: square to the axis of the cylinder; for the cone, whose apex is
/// `RADIUS` up, of the plane through the apex and the chord 0.3 wide to each side.
fn out(cone: bool) -> Vec3 {
    let n = if cone {
        Vec3::new(RADIUS, 0.0, chord(0.3))
    } else {
        Vec3::X
    };
    n * (1.0 / n.length())
}

/// What is left past the plane square to [`out`] through the chord `half`, of a cylinder or of a
/// cone of 45 degrees, `high`.
fn sliver(cone: bool, high: f64, half: f64) -> Brep {
    let back = Frame::new(Point3::ORIGIN, Vec3::Z, -Vec3::X).unwrap();
    let round = with_cx(|cx| {
        if cone {
            scx_make::cone(&back, [mm(RADIUS), mm(RADIUS - high)], mm(high), cx).map(|m| m.body)
        } else {
            scx_make::cylinder(&back, mm(RADIUS), mm(high), cx).map(|m| m.body)
        }
    })
    .unwrap();
    let n = out(cone);
    let up = n.cross(Vec3::Y);
    let corner = Point3::new(chord(half), 0.0, 0.0) - Vec3::Y * 2.0 - up * 8.0;
    let past = with_cx(|cx| {
        let f = Frame::new(corner, n, Vec3::Y).unwrap();
        scx_make::block(&f, [mm(4.0), mm(16.0), mm(8.0)], cx)
    })
    .unwrap()
    .body;
    with_cx(|cx| boolean(&round, &past, BooleanOp::Intersect, cx))
        .unwrap()
        .body
}

/// The chord 0.3 wide to each side goes out to 0.45, and in to 0.2. The section is the same however
/// high the part is: 0.005 is less than it takes a turn of 0.003 to reach the zone over.
#[test]
fn a_chord_moved_parallel_keeps_each_end_on_its_own_side_however_short_its_rulings() {
    for cone in [false, true] {
        for high in [0.005, 5.0] {
            for half in [0.45, 0.2] {
                let what = format!("cone {cone}, {high} high, to {half}");
                let b = sliver(cone, high, 0.3);
                let n = out(cone);
                let (face, frame) = b
                    .faces()
                    .find_map(|f| match f.surface() {
                        Surface::Plane(p) if p.frame().z().as_vec().dot(n).abs() > 0.999 => {
                            Some((f.id(), *p.frame()))
                        }
                        _ => None,
                    })
                    .unwrap();
                let by = (chord(half) - chord(0.3)) * n.x;
                let moved = frame
                    .offset(by * frame.z().as_vec().dot(n).signum())
                    .unwrap();
                let with = [(face, Surface::Plane(Plane::new(moved)))];
                let made = with_cx(|cx| replace_faces(&b, &with, cx))
                    .unwrap_or_else(|e| panic!("{what}: {e:?}"))
                    .body;
                assert_eq!(class(&made), Class::Solid, "{what}");
                let truth = sliver(cone, high, half);
                let (v, want) = (vol(&made), vol(&truth));
                assert!(
                    (v - want).abs() <= 1e-6 * want,
                    "{what}: {v} against {want}"
                );
                // each corner on its own side, at the chord's end
                assert_eq!(b.vertices().count(), 4, "{what}");
                for was in b.vertices() {
                    let (p, q) = (was.point(), made.vertex(was.id()).unwrap().point());
                    let r = if cone { RADIUS - p.z } else { RADIUS };
                    let x = chord(half) - if cone { p.z * chord(0.3) / RADIUS } else { 0.0 };
                    let y = (r * r - x * x).sqrt() * p.y.signum();
                    let off = (q - Point3::new(x, y, p.z)).length();
                    assert!(off < 1e-6, "{what}: {p:?} went to {q:?}, not {x} {y}");
                }
            }
        }
    }
}
