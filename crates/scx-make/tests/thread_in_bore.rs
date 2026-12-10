// Written for solidcorex. Apache-2.0.
//! Row `PF2614` case 3: a modelled thread in a hole whose wall is already at the thread's
//! crest (SolidCraft's thread in a hole that runs into a bore, past the bore).
//!
//! `a` is a tube about the z axis, bore radius 4 and outside radius 6, 18.125 high. `b` is a
//! trapezoid thread (root `3.1984...`, crest 4, pitch 1.25), cut to `z` 6.25 to 15.625. It
//! stands in the bore and touches its wall only along its crest, so `a` less `b` is `a`.
//!
//! The Boolean cuts the bore's wall into pieces along the crest's edges and merges them back
//! as one face. Each piece's helix is charted in its own period, so two pieces meet along a
//! crest edge a period apart in uv. The merge kept every such edge as a seam, although the
//! crest edges are not on the wall's seam, and an edge kept that way was used twice by the one
//! face (`VertexNotManifold`, where it met the wall's rim).
#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::TAU;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_check::Scope;
use scx_make::{Screw, ScrewAxis, Turn, cylinder, revolve, screw};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};

/// The thread's root radius.
const ROOT: f64 = 3.198_417_653_293_407_4;
/// The tube's height.
const HIGH: f64 = 18.125;
/// The height of the cross bore's axis (along x, radius 5): the bore's wall meets it on a
/// saddle from `z = 7` to `9`, which the thread crosses.
const CROSS: f64 = 4.0;

/// The plane the profiles are drawn in: x the radius, y the height (the z axis).
fn meridian() -> Frame {
    Frame::new(Point3::ORIGIN, Vec3::new(0.0, -1.0, 0.0), Vec3::X).unwrap()
}

fn closed(points: &[(f64, f64)]) -> Region {
    let p: Vec<Point2> = points.iter().map(|&(x, y)| Point2::new(x, y)).collect();
    let segs = p
        .iter()
        .zip(p.iter().cycle().skip(1))
        .map(|(&a, &b)| Segment::line(a, b))
        .collect();
    Region::new(segs, vec![], Document::default().resolution()).unwrap()
}

/// The tube of bore radius `bore`, outside radius 6, less the cross bore.
fn tube_of(bore: f64) -> Brep {
    let region = closed(&[(bore, 0.0), (6.0, 0.0), (6.0, HIGH), (bore, HIGH)]);
    let doc = Document::default();
    let tube = revolve(
        &region,
        &meridian(),
        Turn::Full,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let f = Frame::new(Point3::new(-8.0, 0.0, CROSS), Vec3::X, Vec3::Y).unwrap();
    let bore = cylinder(
        &f,
        Length::from_mm(5.0),
        Length::from_mm(16.0),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    run(&tube, &bore, BooleanOp::Subtract)
}

fn tube() -> Brep {
    tube_of(4.0)
}

fn thread() -> Brep {
    let region = closed(&[
        (ROOT, 4.459_081_216_351_297),
        (4.0, 4.921_875),
        (4.0, 5.078_125),
        (ROOT, 5.540_918_783_648_703),
    ]);
    let rise = 0.198_943_678_864_869_2;
    let motion = Screw {
        pitch: rise * TAU,
        turns: 59.690_260_418_206_07 / TAU,
        law: vec![],
    };
    let doc = Document::default();
    let plane = meridian();
    let made = screw(
        &region,
        &plane,
        ScrewAxis::of(&plane),
        &motion,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let f = Frame::new(Point3::new(0.0, 0.0, 6.25), Vec3::Z, Vec3::X).unwrap();
    let can = cylinder(
        &f,
        Length::from_mm(5.0),
        Length::from_mm(9.375),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    run(&made, &can, BooleanOp::Intersect)
}

fn run(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    let doc = Document::default();
    boolean(a, b, op, &mut PlainCx::new().cx(&doc))
        .unwrap_or_else(|e| panic!("{op:?}: {e:?}"))
        .body
}

fn volume(body: &Brep) -> f64 {
    scx_mass::volume(
        body,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap_or_else(|e| panic!("{e:?}"))
    .value
}

/// The tube less the thread is the tube, one manifold solid.
#[test]
fn a_thread_touching_a_bore_only_at_its_crest_leaves_the_bore_whole() {
    let a = tube();
    let doc = Document::default();
    let base = scx_check::check(&a, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    assert!(
        base.list.is_empty() && base.undecided.is_empty(),
        "{base:?}"
    );
    let less = run(&a, &thread(), BooleanOp::Subtract);
    let found = scx_check::check(&less, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    assert!(
        found.list.is_empty() && found.undecided.is_empty(),
        "{found:?}"
    );
    let want = volume(&a);
    let got = volume(&less);
    assert!((got - want).abs() <= 1e-9 * want, "{got} against {want}");
}

/// Row `PF2651`: a bore of radius 3.6, between the thread's root and crest, so the thread cuts
/// the wall and its flanks run into the cross bore, which crosses the thread's axis. Every
/// flank and bore pair is decided (it was `SsiRefused { Procedural }`, no closed form taking a
/// screw wall against a cylinder off its axis), and the cut and the common part add up to the
/// tube.
#[test]
fn a_thread_cut_into_a_wall_meets_a_cross_bore_decided() {
    let a = tube_of(3.6);
    let t = thread();
    let doc = Document::default();
    let less = run(&a, &t, BooleanOp::Subtract);
    let found = scx_check::check(&less, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    assert!(
        found.list.is_empty() && found.undecided.is_empty(),
        "{found:?}"
    );
    let common = run(&a, &t, BooleanOp::Intersect);
    let (want, got) = (volume(&a), volume(&less) + volume(&common));
    assert!((got - want).abs() <= 1e-9 * want, "{got} against {want}");
}
