// Written for solidcorex. Apache-2.0.
//! A move that closes a face beside a moved plane on the way, on a body with a curved face
//! (row `PF875`, research 88 "offset port slice 5 as built"; the pin's `first_closing` and
//! `closes_at`): the face closes, is taken out, and the plane moves the rest of the way. Each
//! result is checked against its closed-form volume.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use crate::in_plane::offset_faces;
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_make::Span;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::Join;
use scx_planar::{Region, Segment};
use scx_surface::Surface;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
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

/// A step 20 deep (z) whose profile in xy is (0,0), (30,0), (30,10), (12,10), (12,4+c),
/// (12-c,4), (0,4): a floor at y = 4 and a wall at x = 12, chamfered `c`; a hole of radius 3
/// along y at x = 22, z = 10 through the high part.
fn step(c: f64) -> Brep {
    let doc = Document::default();
    let pts = [
        [0.0, 0.0],
        [30.0, 0.0],
        [30.0, 10.0],
        [12.0, 10.0],
        [12.0, 4.0 + c],
        [12.0 - c, 4.0],
        [0.0, 4.0],
    ];
    let segs: Vec<Segment> = (0..pts.len())
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let frame = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let body = scx_make::extrude(
        &region,
        &frame,
        Span::new(mm(0.0), mm(20.0)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let along_y = Frame::new(
        Point3::new(22.0, -5.0, 10.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let hole = scx_make::cylinder(&along_y, mm(3.0), mm(20.0), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    with_cx(|cx| boolean(&body, &hole, BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

fn floor(b: &Brep) -> FaceId {
    b.faces()
        .find(|f| match f.surface() {
            Surface::Plane(p) => {
                let n = p.frame().z();
                (p.frame().origin().y - 4.0).abs() < 1e-9 && n.as_vec().y.abs() > 0.5
            }
            _ => false,
        })
        .unwrap()
        .id()
}

/// The step's volume with the floor raised by `d`: the profile's area times 20, less the hole.
/// Below the chamfer's height `c` the chamfer's triangle is left, `(c - d)^2 / 2`; past it
/// the floor meets the wall.
fn raised(c: f64, d: f64) -> f64 {
    let left = (c - d).max(0.0);
    (30.0 * 10.0 - 12.0 * (6.0 - d) + 0.5 * left * left) * 20.0 - PI * 9.0 * 10.0
}

fn moved(b: &Brep, d: f64) -> Brep {
    let f = floor(b);
    with_cx(|cx| offset_faces(b, &[(f, mm(d))], Join::Extend, cx))
        .unwrap_or_else(|e| panic!("{d}: {e:?}"))
        .body
}

#[test]
fn a_floor_raised_past_its_chamfer_closes_it_and_meets_the_wall() {
    // The chamfer 2 high closes as the floor rises 2; raised 5, the floor goes on up the wall.
    let b = step(2.0);
    for d in [2.0, 3.5, 5.0] {
        let m = moved(&b, d);
        let want = raised(2.0, d);
        assert!(
            (vol(&m) - want).abs() <= 1e-9 * want,
            "{d}: {} != {want}",
            vol(&m)
        );
        assert_eq!(class(&m), Class::Solid, "{d}");
        assert_eq!(
            m.faces().len(),
            b.faces().len() - 1,
            "{d}: the chamfer is gone"
        );
    }
}

#[test]
fn a_floor_raised_short_of_its_chamfers_height_keeps_the_chamfer() {
    let b = step(2.0);
    let m = moved(&b, 1.0);
    let want = raised(2.0, 1.0);
    assert!(
        (vol(&m) - want).abs() <= 1e-9 * want,
        "{} != {want}",
        vol(&m)
    );
    assert_eq!(m.faces().len(), b.faces().len());
}

#[test]
fn a_floor_lowered_leaves_its_chamfer_to_grow() {
    // Moved down, the chamfer grows: nothing closes, the one-step join builds it.
    let b = step(2.0);
    let m = moved(&b, -1.0);
    let want = (30.0 * 10.0 - 12.0 * 7.0 + 0.5 * 9.0) * 20.0 - PI * 9.0 * 10.0;
    assert!(
        (vol(&m) - want).abs() <= 1e-9 * want,
        "{} != {want}",
        vol(&m)
    );
}

/// The same floor, lowered and raised short of the chamfer's height and past it, as a new feature moves it: the chamfer
/// goes along, 2 by 2 over the width of 20 (row `PF13486`).
#[test]
fn a_floor_takes_its_chamfer_along_at_its_size() {
    let b = step(2.0);
    let floor = floor(&b);
    for d in [-1.0, 1.0, 2.0, 3.5] {
        let m = with_cx(|cx| scx_offset::offset_faces(&b, &[(floor, mm(d))], Join::Extend, cx));
        let m = m.unwrap().body;
        let want = (30.0 * 10.0 - 12.0 * (6.0 - d) + 2.0) * 20.0 - PI * 9.0 * 10.0;
        assert!(
            (vol(&m) - want).abs() <= 1e-9 * want,
            "{d}: {} != {want}",
            vol(&m)
        );
        assert_eq!(m.faces().len(), b.faces().len(), "{d}");
    }
}

/// The faces of `b` on the plane normal to the unit axis `n` at `at` along it.
fn planes_at(b: &Brep, n: Vec3, at: f64) -> usize {
    b.faces()
        .filter(|f| match f.surface() {
            Surface::Plane(p) => {
                let o = p.frame().origin();
                p.frame().z().as_vec().cross(n).length() < 1e-12
                    && (o.x * n.x + o.y * n.y + o.z * n.z - at).abs() < 1e-9
            }
            _ => false,
        })
        .count()
}

#[test]
fn a_floor_raised_to_the_top_closes_the_wall_and_joins_the_top() {
    // The floor raised 6 lands on the top: the chamfer closes at its height, the wall at 6,
    // and the floor and the top are one face on y = 10 (the pin's `join_across_closed_walls`,
    // `on_target`). Before, refused `TopologyChanges`.
    for c in [1.0, 2.0] {
        let b = step(c);
        let m = moved(&b, 6.0);
        let want = raised(c, 6.0);
        assert!(
            (vol(&m) - want).abs() <= 1e-9 * want,
            "{c}: {} != {want}",
            vol(&m)
        );
        assert_eq!(class(&m), Class::Solid, "{c}");
        assert_eq!(planes_at(&m, Vec3::new(0.0, 1.0, 0.0), 10.0), 1, "{c}");
        // The block's six faces and the hole.
        assert_eq!(m.faces().count(), 7, "{c}");
    }
}

/// A block 40 x 30 x 10 with a pocket 10 x 10 x 4 down from its top and a hole of radius 3
/// through it at (30, 15).
fn pocketed() -> Brep {
    let doc = Document::default();
    let mut px = PlainCx::new();
    let block = scx_make::block(
        &Frame::WORLD,
        [mm(40.0), mm(30.0), mm(10.0)],
        &mut px.cx(&doc),
    )
    .unwrap()
    .body;
    let pocket_at = Frame::new(
        Point3::new(5.0, 5.0, 6.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let pocket = scx_make::block(&pocket_at, [mm(10.0), mm(10.0), mm(10.0)], &mut px.cx(&doc))
        .unwrap()
        .body;
    let hole_at = Frame::new(
        Point3::new(30.0, 15.0, -5.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let hole = scx_make::cylinder(&hole_at, mm(3.0), mm(20.0), &mut px.cx(&doc))
        .unwrap()
        .body;
    let b = with_cx(|cx| boolean(&block, &pocket, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    with_cx(|cx| boolean(&b, &hole, BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

#[test]
fn a_pocket_floor_raised_to_the_top_fills_the_pocket() {
    let b = pocketed();
    let floor = b
        .faces()
        .find(|f| match f.surface() {
            Surface::Plane(p) => {
                (p.frame().origin().z - 6.0).abs() < 1e-9 && p.frame().z().as_vec().z.abs() > 0.5
            }
            _ => false,
        })
        .unwrap()
        .id();
    let m = with_cx(|cx| offset_faces(&b, &[(floor, mm(4.0))], Join::Extend, cx))
        .unwrap_or_else(|e| panic!("{e:?}"))
        .body;
    let want = 40.0 * 30.0 * 10.0 - PI * 9.0 * 10.0;
    assert!(
        (vol(&m) - want).abs() <= 1e-9 * want,
        "{} != {want}",
        vol(&m)
    );
    assert_eq!(class(&m), Class::Solid);
    assert_eq!(planes_at(&m, Vec3::new(0.0, 0.0, 1.0), 10.0), 1);
    assert_eq!(m.faces().count(), 7);
}

/// The face of `b` on the plane normal to the unit axis `n` at `at` along it.
fn face_at(b: &Brep, n: Vec3, at: f64) -> FaceId {
    b.faces()
        .find(|f| match f.surface() {
            Surface::Plane(p) => {
                let o = p.frame().origin();
                p.frame().z().as_vec().cross(n).length() < 1e-12
                    && (o.x * n.x + o.y * n.y + o.z * n.z - at).abs() < 1e-9
            }
            _ => false,
        })
        .unwrap()
        .id()
}

#[test]
fn a_floor_landing_on_the_top_while_the_far_side_moves_on() {
    // The floor raised 6 lands on the top, the side x = 30 moves out 6 with it: one face on
    // y = 10, the profile a 36 x 10 rectangle along 20.
    for c in [1.0, 2.0] {
        let b = step(c);
        let end = face_at(&b, Vec3::new(1.0, 0.0, 0.0), 30.0);
        let asks = [(floor(&b), mm(6.0)), (end, mm(6.0))];
        let m = with_cx(|cx| offset_faces(&b, &asks, Join::Extend, cx))
            .unwrap_or_else(|e| panic!("{c}: {e:?}"))
            .body;
        let want = 36.0 * 10.0 * 20.0 - PI * 9.0 * 10.0;
        assert!(
            (vol(&m) - want).abs() <= 1e-9 * want,
            "{c}: {} != {want}",
            vol(&m)
        );
        assert_eq!(class(&m), Class::Solid, "{c}");
        assert_eq!(planes_at(&m, Vec3::new(0.0, 1.0, 0.0), 10.0), 1, "{c}");
        assert_eq!(m.faces().count(), 7, "{c}");
    }
}

#[test]
fn a_pocket_filled_while_the_bottom_moves_down() {
    // The pocket's floor raised 4 lands on the top; the bottom moves down 4 with it.
    let b = pocketed();
    let floor = face_at(&b, Vec3::new(0.0, 0.0, 1.0), 6.0);
    let bottom = face_at(&b, Vec3::new(0.0, 0.0, 1.0), 0.0);
    let asks = [(floor, mm(4.0)), (bottom, mm(4.0))];
    let m = with_cx(|cx| offset_faces(&b, &asks, Join::Extend, cx))
        .unwrap_or_else(|e| panic!("{e:?}"))
        .body;
    let want = 40.0 * 30.0 * 14.0 - PI * 9.0 * 14.0;
    assert!(
        (vol(&m) - want).abs() <= 1e-9 * want,
        "{} != {want}",
        vol(&m)
    );
    assert_eq!(class(&m), Class::Solid);
    assert_eq!(planes_at(&m, Vec3::new(0.0, 0.0, 1.0), 10.0), 1);
    assert_eq!(m.faces().count(), 7);
}
