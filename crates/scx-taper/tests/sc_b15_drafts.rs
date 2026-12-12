// Written for solidcorex. Apache-2.0.
//! SolidCraft's `crates/kernel-solidcore/src/smlib_sweeps_tests.rs` (3ca17ff6e4) drafted
//! extrusions on a straight foot, restated on [`extrude_footed`]. SolidCraft's positive taper
//! slopes out; scx's slopes in, so these take its negative.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use std::collections::BTreeSet;

use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Scope, check};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Corner, Region, Segment};
use scx_taper::{Span, Taper, extrude_footed};

fn doc() -> Document {
    Document::default()
}

fn polygon(p: &[[f64; 2]]) -> Vec<Segment> {
    (0..p.len())
        .map(|i| {
            let (s, e) = (p[i], p[(i + 1) % p.len()]);
            Segment::line(Point2::new(s[0], s[1]), Point2::new(e[0], e[1]))
        })
        .collect()
}

fn volume(b: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-12).unwrap()).with_about(Point3::ORIGIN);
    mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .volume
}

fn clean(b: &Brep) {
    let r = check(b, &mut PlainCx::new().cx(&doc()), Scope::Full).unwrap();
    assert!(r.list.is_empty() && r.undecided.is_empty(), "{r:?}");
}

/// Builds `region` up 10 from the base with a straight `foot`, then sloping out `degrees`
/// (taken from the base), and checks each side has a foot wall and a distinct sloping wall.
fn footed(region: &Region, degrees: f64, foot: f64, sides: usize) -> Brep {
    let made = extrude_footed(
        region,
        &Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap(),
        Span::new(Length::from_mm(0.0), Length::from_mm(10.0)),
        Taper::new(-degrees.to_radians(), Corner::Extend),
        Length::from_mm(foot),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    clean(&made.body);
    assert_eq!(made.faces.ends.len(), 1);
    let walls: Vec<[FaceId; 2]> = made.faces.walls.iter().flatten().copied().collect();
    assert_eq!(walls.len(), sides);
    let all: BTreeSet<FaceId> = walls.iter().flatten().copied().collect();
    assert_eq!(all.len(), 2 * sides, "a foot and a slope per side");
    assert!(!all.contains(&made.faces.start) && !all.contains(&made.faces.ends[0]));
    made.body
}

/// `a_drafted_extrusion_stands_on_a_straight_foot`: a 10 x 10 square, 1 straight, then
/// sloping out 5 degrees up to 10: the prism 100 and the frustum from 10 to
/// `10 + 2 x 10 tan 5` over 9.
#[test]
fn a_drafted_extrusion_stands_on_a_straight_foot() {
    let sq = polygon(&[[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]]);
    let r = Region::new(sq, Vec::new(), doc().resolution()).unwrap();
    let b = footed(&r, 5.0, 1.0, 4);
    let s2 = 10.0 + 20.0 * fmath::tan(5.0_f64.to_radians());
    let (a1, a2) = (100.0, s2 * s2);
    let want = 100.0 + 3.0 * (a1 + a2 + 10.0 * s2);
    let got = volume(&b);
    assert!((got - want).abs() <= 1e-9 * want, "{got} vs {want}");
}

/// `a_drafted_extrusion_with_a_hole_names_each_side_on_its_foot_and_its_slope`: a 20 x 20
/// square round a 6 x 6 hole, 2 straight, then sloping out 3 degrees up to 10: the outer side
/// grows to `20 + 2 x 10 tan 3`, the hole's narrows to `6 - 2 x 10 tan 3`, and each of the
/// eight sides gives a foot and a sloping wall.
#[test]
fn a_drafted_extrusion_with_a_hole_names_each_side_on_its_foot_and_its_slope() {
    let outer = polygon(&[[0.0, 0.0], [20.0, 0.0], [20.0, 20.0], [0.0, 20.0]]);
    let hole = polygon(&[[7.0, 7.0], [7.0, 13.0], [13.0, 13.0], [13.0, 7.0]]);
    let r = Region::new(outer, vec![hole], doc().resolution()).unwrap();
    let b = footed(&r, 3.0, 2.0, 8);
    let frustum = |s1: f64, s2: f64| 8.0 / 3.0 * (s1 * s1 + s2 * s2 + s1 * s2);
    let grow = 20.0 * fmath::tan(3.0_f64.to_radians());
    let want = (400.0 - 36.0) * 2.0 + frustum(20.0, 20.0 + grow) - frustum(6.0, 6.0 - grow);
    let got = volume(&b);
    assert!((got - want).abs() <= 1e-9 * want, "{got} vs {want}");
}

/// `an_extrusion_names_its_caps_and_walls_and_keeps_their_sources`, its drafted disc: radius 5
/// up 4 drafted 5 degrees in is the frustum to `5 - 4 tan 5`, its one wall from the circle.
#[test]
fn a_drafted_disc_is_a_frustum() {
    let disc = Region::new(
        vec![Segment::circle(
            Point2::new(0.0, 0.0),
            5.0,
            scx_num::frame::Sense::Forward,
        )],
        Vec::new(),
        doc().resolution(),
    )
    .unwrap();
    let angle = 5.0_f64.to_radians();
    let made = scx_taper::extrude(
        &disc,
        &Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap(),
        Span::new(Length::from_mm(0.0), Length::from_mm(4.0)),
        Taper::new(angle, Corner::Extend),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    clean(&made.body);
    let r2 = 5.0 - 4.0 * fmath::tan(angle);
    let want = core::f64::consts::PI * 4.0 / 3.0 * (25.0 + r2 * r2 + 5.0 * r2);
    let got = volume(&made.body);
    assert!((got - want).abs() <= 1e-9 * want, "{got} vs {want}");
    assert!(!made.faces.walls[0].is_empty());
    assert_eq!(made.body.faces().count(), 2 + made.faces.walls[0].len());
}
