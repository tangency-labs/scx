// Written for solidcorex. Apache-2.0.
//! Rounds and chamfers deleted by a user's picks (row PF7810, SolidCraft's
//! `crates/kernel-solidcore/src/delete_face.rs`, #31714): every chamfer of a tube, and two of
//! three rounds that run into each other. Every expected value is a closed form or an integral
//! worked out here.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Size, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_local::{DeleteRefusal, LocalError, LocalRefusal, delete_faces};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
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

#[track_caller]
fn sound(b: &Brep, want: f64, what: &str) {
    let r = with_cx(|cx| scx_check::check(b, cx, Scope::Full)).unwrap();
    assert!(r.is_clean() && r.class == Class::Solid, "{what}: {r:?}");
    let v = vol(b);
    assert!((v - want).abs() < 1e-9 * want, "{what}: {v} for {want}");
}

/// The edge of `b` through `at`.
fn edge(b: &Brep, at: [f64; 3]) -> EdgeId {
    let at = Point3::from(at);
    let off = |e: &scx_brep::Edge<'_>| match e.shape() {
        EdgeShape::Curve { curve, interval } => (0..=256)
            .map(|k| {
                let t = interval.min() + interval.length() * f64::from(k) / 256.0;
                curve.point(t).distance(at)
            })
            .fold(f64::INFINITY, f64::min),
        EdgeShape::Collapsed => f64::INFINITY,
    };
    b.edges()
        .min_by(|x, y| off(x).total_cmp(&off(y)))
        .unwrap()
        .id()
}

fn blended(b: &Brep, at: &[[f64; 3]], size: Size, section: Section) -> Brep {
    let edges = at.iter().map(|&q| edge(b, q)).collect();
    let ask = BlendAsk {
        edges,
        size,
        section,
    };
    with_cx(|cx| blend(b, &[ask], cx)).unwrap().done.body
}

fn on(b: &Brep, f: impl Fn(&Surface) -> bool) -> Vec<FaceId> {
    b.faces()
        .filter(|x| f(x.surface()))
        .map(scx_brep::Face::id)
        .collect()
}

/// SolidCraft's `deleting_every_chamfer_of_a_tube_does_not_ask_for_more_round_faces`: a tube of
/// radii 14 and 20, 60 high, both edges of its top chamfered 2. Both chamfers picked, every
/// blend there is, there is nothing more to pick: they come off and the plain tube is back.
/// (solidcore refuses: docs/12 `tube-chamfers-both-off-refused`.)
#[test]
fn every_chamfer_of_a_tube_comes_off() {
    let f = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let can = |r: f64| {
        with_cx(|cx| scx_make::cylinder(&f, mm(r), mm(60.0), cx))
            .unwrap()
            .body
    };
    let cut = scx_boolean::BooleanOp::Subtract;
    let tube = with_cx(|cx| scx_boolean::boolean(&can(20.0), &can(14.0), cut, cx))
        .unwrap()
        .body;
    let plain = PI * (400.0 - 196.0) * 60.0;
    sound(&tube, plain, "tube");
    let top = [[0.0, 14.0, 60.0], [0.0, 20.0, 60.0]];
    let chamfered = blended(&tube, &top, Size::Radius(mm(2.0)), Section::Chord);
    // each chamfer takes a triangle of legs 2 at its centroid's radius
    let taken = 2.0 * PI * 2.0 * ((20.0 - 2.0 / 3.0) + (14.0 + 2.0 / 3.0));
    sound(&chamfered, plain - taken, "chamfered tube");
    let cones = on(&chamfered, |s| matches!(s, Surface::Cone(_)));
    assert_eq!(cones.len(), 2);
    let back = with_cx(|cx| delete_faces(&chamfered, &cones, cx)).unwrap();
    sound(&back.body, plain, "chamfers deleted");
    assert_eq!(back.body.faces().count(), 4);
}

/// SolidCraft's `deleting_two_of_three_tangent_rounds_names_the_third`: a 40 x 30 x 10 plate with
/// the upright at (40, 0) rounded 8, then its top edge round that corner rounded 2: two straight
/// rounds and a corner one between them. The corner one left, with both straight ones picked,
/// the refusal names it. A straight one left, the other two come off and it runs on to the
/// rounded upright.
#[test]
fn two_of_three_tangent_rounds_come_off_or_name_the_third() {
    let f = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let plate = with_cx(|cx| scx_make::block(&f, [40.0, 30.0, 10.0].map(mm), cx))
        .unwrap()
        .body;
    let cornered = blended(
        &plate,
        &[[40.0, 0.0, 5.0]],
        Size::Radius(mm(8.0)),
        Section::Circle,
    );
    let sharp = 12_000.0 - 640.0 * (1.0 - PI / 4.0);
    sound(&cornered, sharp, "cornered");
    let d = 8.0 / 2.0_f64.sqrt();
    let top = [
        [20.0, 0.0, 10.0],
        [32.0 + d, 8.0 - d, 10.0],
        [40.0, 20.0, 10.0],
    ];
    let rounded = blended(&cornered, &top, Size::Radius(mm(2.0)), Section::Circle);
    let corner = on(&rounded, |s| matches!(s, Surface::Torus(_)));
    let straight = on(
        &rounded,
        |s| matches!(s, Surface::Cylinder(c) if (c.radius().mm() - 2.0).abs() < 1e-9),
    );
    assert_eq!((corner.len(), straight.len()), (1, 2));
    match with_cx(|cx| delete_faces(&rounded, &straight, cx)) {
        Err(LocalError::Refused(LocalRefusal::Delete(DeleteRefusal::IncompleteChain { face }))) => {
            assert_eq!(face, corner[0]);
        }
        Err(e) => panic!("the straight ones: {e:?}"),
        Ok(b) => panic!("the straight ones: built, volume {}", vol(&b.body)),
    }
    // what a round of radius 2 along y = 0 takes where the plate is `far(y)` long: the depth
    // 2 - sqrt(4 - (2 - y)^2) of its section at y, by Simpson's rule in y = 2 (1 - cos t)
    let takes = |past: f64, side: f64| {
        let n = 4096_u32;
        let at = |k: u32| {
            let t = PI / 2.0 * f64::from(k) / f64::from(n);
            let (s, c) = (scx_num::fmath::sin(t), scx_num::fmath::cos(t));
            let y = 2.0 * (1.0 - c);
            let long = side + (64.0 - (8.0 - y) * (8.0 - y)).sqrt();
            (2.0 - 2.0 * s) * (long - past) * 2.0 * s
        };
        let sum: f64 = (1..n)
            .map(|k| if k % 2 == 1 { 4.0 * at(k) } else { 2.0 * at(k) })
            .sum();
        (at(0) + sum + at(n)) * (PI / 2.0) / (3.0 * f64::from(n))
    };
    for &left in &straight {
        let picked: Vec<FaceId> = straight
            .iter()
            .chain(&corner)
            .copied()
            .filter(|&g| g != left)
            .collect();
        let along_x = matches!(rounded.face(left).unwrap().surface(),
            Surface::Cylinder(c) if c.frame().z().as_vec().x.abs() > 0.5);
        let side = if along_x { 32.0 } else { 22.0 };
        let what = format!("the round {side} long left");
        let made = with_cx(|cx| delete_faces(&rounded, &picked, cx))
            .unwrap_or_else(|e| panic!("{what}: {e:?}"));
        sound(&made.body, sharp - takes(0.0, side), &what);
    }
}
