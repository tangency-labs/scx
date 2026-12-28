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

/// A cylinder of radius 5 clipped at y = 3 has two straight edges there, at x = ±4.
/// Its upper surface is the lower of z = 10 and z = 10 + (x - t) / 2.
/// As t falls through 4, a short arc gives way to a straight edge on the chord.
/// Build either side of the event afresh, without using the moving face.
fn clipped(t: f64) -> Brep {
    with_cx(|cx| {
        let f = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::Y).unwrap();
        let cylinder = scx_make::cylinder(&f, mm(5.), mm(10.), cx).unwrap().body;
        let side = Frame::new(Point3::new(-6., -6., -1.), Vec3::Z, Vec3::X).unwrap();
        let block = scx_make::block(&side, [mm(12.), mm(9.), mm(14.)], cx)
            .unwrap()
            .body;
        let bar = boolean(&cylinder, &block, BooleanOp::Intersect, cx)
            .unwrap()
            .body;
        let cut = Frame::new(
            Point3::new(t - 12., -8., 4.),
            Vec3::new(-1., 0., 2.),
            Vec3::new(2., 0., 1.),
        )
        .unwrap();
        let tool = scx_make::block(&cut, [mm(30.), mm(16.), mm(20.)], cx)
            .unwrap()
            .body;
        boolean(&bar, &tool, BooleanOp::Subtract, cx).unwrap().body
    })
}

fn set_cut(body: &Brep, t: f64) -> Brep {
    let (face, frame) = body
        .faces()
        .find_map(|f| match f.surface() {
            Surface::Plane(p) if p.frame().z().as_vec().x.abs() > 0.4 => Some((f.id(), *p.frame())),
            _ => None,
        })
        .unwrap();
    let on = Point3::new(t, 0., 10.);
    let height = (on - frame.origin()).dot(frame.z().as_vec());
    let moved = Surface::Plane(Plane::new(frame.offset(height).unwrap()));
    with_cx(|cx| replace_faces(body, &[(face, moved)], cx))
        .unwrap()
        .body
}

fn same_cut(got: &Brep, want: &Brep) {
    with_cx(|cx| {
        let report = scx_check::check(got, cx, scx_check::Scope::Full).unwrap();
        assert!(
            report.is_clean() && report.class == Class::Solid,
            "{report:?}"
        );
        scx_check::contract(got, cx, scx_check::Contacts::Manifold).unwrap();
    });
    assert_eq!(got.faces().len(), want.faces().len());
    assert_eq!(got.edges().len(), want.edges().len());
    assert_eq!(got.vertices().count(), want.vertices().count());
    for a in want.vertices() {
        assert!(
            got.vertices()
                .any(|b| (a.point() - b.point()).length() < 1e-8)
        );
    }
    assert!((vol(got) - vol(want)).abs() < 1e-7);
}

#[test]
fn a_cap_passes_one_end_of_a_chord_and_returns() {
    let stock = clipped(4.5);
    for t in [4.01, 4., 3.99, 3.5] {
        let moved = set_cut(&stock, t);
        same_cut(&moved, &clipped(t));
        same_cut(&set_cut(&moved, 4.5), &stock);
    }
}

#[test]
fn the_chord_can_be_left_at_contact_and_extended_or_shortened_again() {
    let stock = clipped(3.5);
    let at = set_cut(&stock, 4.);
    same_cut(&at, &clipped(4.));
    for t in [3.5, 4.5] {
        let moved = set_cut(&at, t);
        same_cut(&moved, &clipped(t));
        same_cut(&set_cut(&moved, 4.), &at);
    }
}
