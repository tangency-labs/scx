// Written for solidcorex. Apache-2.0.
//! A round cut into a plate a hair past the round of the plate's hole (PF6453): the cutter is the
//! waste over a bar's rounded end, thinning to a knife edge where its round leaves the top.
//!
//! Between the two points where the rounds' edges cross, the rounds meet in a sharp line. It is half a
//! millimetre long and all of it lies within the resolution of the plate's top, though 1e-3 to 3e-3 from
//! both edges. Read as run along the knife edge, the line went missing and the faces did not close.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use core::f64::consts::{FRAC_PI_4, PI};

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_check::Scope;
use scx_make::{Span, Turn, extrude, revolve};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;

/// The radius the hole's round starts at.
const R: f64 = 10.0;

fn volume(b: &Brep) -> f64 {
    let acc = RelAccuracy::new(1e-13).unwrap();
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    scx_mass::volume(b, acc, &mut Scratch::new(), &mut budget, &stop)
        .unwrap()
        .value
}

/// The cutter, `|y|` to 2: under the plane `z = 0`, over the round of radius 1 that leaves it at `x` 0,
/// out to `x` 1.
fn waste(doc: Document) -> Brep {
    let [knife, corner, foot] =
        [[0.0, 0.0], [1.0, 0.0], [1.0, -1.0]].map(|[x, y]| Point2::new(x, y));
    let ring = vec![
        Segment::arc(Point2::new(0.0, -1.0), knife, foot, Sense::Reversed),
        Segment::line(foot, corner),
        Segment::line(corner, knife),
    ];
    let region = Region::new(ring, vec![], doc.resolution()).unwrap();
    let frame = Frame::new(Point3::ORIGIN, -Vec3::Y, Vec3::X).unwrap();
    let span = Span::new(Length::from_mm(-2.0), Length::from_mm(2.0));
    extrude(&region, &frame, span, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// The plate, 3 deep, out to 15 about the line `x = over - R`, its hole of radius 9 opened by a round of
/// 1 to `R` at the top: the two rounds' edges stand `over` past each other.
fn plate(over: f64, doc: Document) -> Brep {
    // Drawn towards -x, so that the outline runs counter-clockwise.
    let [a, b, c, d, e] = [
        [-15.0, -3.0],
        [-9.0, -3.0],
        [-9.0, -1.0],
        [-R, 0.0],
        [-15.0, 0.0],
    ]
    .map(|[x, y]| Point2::new(x, y));
    let ring = vec![
        Segment::line(a, b),
        Segment::line(b, c),
        Segment::arc(Point2::new(-R, -1.0), c, d, Sense::Forward),
        Segment::line(d, e),
        Segment::line(e, a),
    ];
    let region = Region::new(ring, vec![], doc.resolution()).unwrap();
    let foot = Point3::new(over - R, 0.0, 0.0);
    let frame = Frame::new(foot, -Vec3::Y, Vec3::X).unwrap();
    revolve(&region, &frame, Turn::Full, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// `over`, and the volume cut: over `y` and `x`, from the bar's round up to the hole's, or to the top past
/// it, by Gauss's rule (20, 40 and 60 points alike to 1e-13), no kernel code.
const CUT: [(f64, f64); 4] = [
    (0.002, 0.858_407_346_349_3),
    (0.004, 0.858_407_345_720_7),
    (0.006, 0.858_407_343_560_1),
    // 5e-5 under the top: past the resolution
    (0.02, 0.858_407_153_734_5),
];

#[test]
fn a_round_cut_a_hair_past_another_leaves_their_sharp_line() {
    let doc = Document::default();
    let b = waste(doc);
    let want = 4.0 * (1.0 - FRAC_PI_4);
    assert!((volume(&b) - want).abs() < 1e-11);
    for (over, cut) in CUT {
        let a = plate(over, doc);
        let whole = PI * (225.0 - 81.0) * 3.0 - 2.0 * PI * (R * (1.0 - FRAC_PI_4) - 1.0 / 6.0);
        assert!((volume(&a) - whole).abs() < 1e-10 * whole);
        let got = boolean(&a, &b, BooleanOp::Subtract, &mut PlainCx::new().cx(&doc))
            .unwrap_or_else(|e| panic!("{over}: {e}"))
            .body;
        let (v, want) = (volume(&got), whole - cut);
        assert!((v - want).abs() < 1e-8, "{over}: {v}, not {want}");
        let found = scx_check::check(&got, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
        assert!(found.list.is_empty(), "{over}: {:?}", found.list);
        // The sharp line, from edge to edge: the hole's own wall is a cylinder too, of radius 9.
        let kind = |f| match got.face(f).unwrap().surface() {
            Surface::Cylinder(c) if c.radius().mm() < 2.0 => 1,
            Surface::Torus(_) => 2,
            _ => 0,
        };
        let mut lines = Vec::new();
        for e in got.edges() {
            let on: u32 = e.fins().map(|fin| kind(fin.face)).sum();
            if on == 3 {
                lines.push(e.start().point().distance(e.end().point()));
            }
        }
        let c = over - R;
        let long = 2.0 * (R * R - c * c).sqrt();
        assert_eq!(lines.len(), 1, "{over}: {lines:?}");
        assert!(
            (lines[0] - long).abs() < 0.02 * long,
            "{over}: {lines:?}, not {long}"
        );
    }
}
