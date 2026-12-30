// Written for solidcorex. Apache-2.0.
//! #2713: a square of 20 lofted 20 up to a circle, shelled inward. Each wall is ruled from a
//! side of the square to a quarter of the circle, and two walls touch at the circle, where the
//! crease between them ends. Past that end the offset walls still meet for a little way, and
//! the meet slides along them much faster than the crease runs on: the shell was refused from a
//! wall of 1.7 up on a circle of radius 5.

#![allow(clippy::unwrap_used, clippy::panic)]

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_make::loft::{Loft, Section, loft};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, shell};
use scx_planar::Segment;
use scx_surface::Surface;

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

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

fn level(z: f64) -> Frame {
    Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap()
}

/// The square of 20 about the axis on XY, lofted to the circle of radius 5 on the plane 20
/// above, each segment a curve drawn on its own ([`Section::with_joins`]).
fn square_to_circle() -> Brep {
    let p = Point2::new;
    let square = vec![
        Segment::line(p(-10.0, -10.0), p(10.0, -10.0)),
        Segment::line(p(10.0, -10.0), p(10.0, 10.0)),
        Segment::line(p(10.0, 10.0), p(-10.0, 10.0)),
        Segment::line(p(-10.0, 10.0), p(-10.0, -10.0)),
    ];
    let circle = vec![Segment::circle(p(0.0, 0.0), 5.0, Sense::Forward)];
    let sections = [
        Section::new(level(0.0), square).with_joins(vec![false; 4]),
        Section::new(level(20.0), circle).with_joins(vec![false]),
    ];
    with_cx(|cx| loft(&sections, &Loft::new(), cx))
        .unwrap()
        .body
}

/// The loft shelled `t` thick inward, both caps `open` or none, is a solid with no Full-check
/// finding and has the volume `by_hand`.
///
/// `by_hand` is worked out from the two sections alone, with nothing of scx's. A wall is
/// `S(u, v) = (1 - v) (10, 10 u, 0) + v (c(u), 20)` with `c` the quarter circle as the rational
/// quadratic, run on past `u = 1` along its end tangent, and its offset is `S - t n`. The
/// cavity's section at a height is eight times the half wall from `u = 0` to where the offset
/// crosses the plane `x = y`, its area by the shoelace rule (400 and 800 chords, Richardson),
/// integrated over the height by Gauss's rule (40 pieces of 5 points): from 0 to 20 with both
/// caps open, from `t` to `20 - t` with none. The shell is the loft, 4385.090640, less that.
fn shelled(t: f64, open: bool, by_hand: f64) {
    let b = square_to_circle();
    assert!((vol(&b) - 4_385.090_640).abs() < 1e-5, "loft {}", vol(&b));
    let caps: Vec<FaceId> = b
        .faces()
        .filter(|f| open && matches!(f.surface(), Surface::Plane(_)))
        .map(scx_brep::Face::id)
        .collect();
    let made = with_cx(|cx| shell(&b, &caps, Length::from_mm(-t), Join::Extend, cx))
        .unwrap_or_else(|e| panic!("t {t}: {e:?}"))
        .body;
    let found = with_cx(|cx| scx_check::check(&made, cx, Scope::Full)).unwrap();
    assert_eq!(found.class, Class::Solid, "t {t}");
    assert!(found.list.is_empty(), "t {t}: {:?}", found.list);
    let v = vol(&made);
    assert!((v - by_hand).abs() < 1e-3, "t {t}: {v} by hand {by_hand}");
}

#[test]
fn open_at_both_ends_1_thick() {
    shelled(1.0, true, 1_067.000_871);
}

#[test]
fn open_at_both_ends_2_thick() {
    shelled(2.0, true, 1_978.858_330);
}

#[test]
fn closed_1_thick() {
    shelled(1.0, false, 1_431.798_002);
}

#[test]
fn closed_2_thick() {
    shelled(2.0, false, 2_513.876_128);
}
