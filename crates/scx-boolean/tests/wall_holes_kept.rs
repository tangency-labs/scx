// Written for solidcorex. Apache-2.0.
//! Holes of a curved wall that a cut does not reach (#2478): the imprint keeps the record of each as
//! it is, moved by whole periods to lie beside its piece's outline. Two rings of five holes in the
//! wall of a cylinder, a cone (cut off and to its point), a sphere (whole and drilled through its
//! poles) and a torus, then cut so that the rings go to two pieces, the wall goes round no more, and a
//! hole is crossed. And walls of each kind cut through their rim, which moves the outline the holes are
//! drawn beside, and a plate's side (walls along a spline: scx-make, `rim_cut_spline_walls`). Each result is a Full clean solid with the holes it should have, and what a cut
//! takes away is what the tool and the body have in common.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{cos, sin};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_testkit::bodies::made;

const PROOFS: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];

fn mm(size: f64) -> Length {
    Length::from_mm(size)
}

fn rod(foot: Point3, along: Vec3, r: f64, h: f64, doc: Document) -> Brep {
    // the rod's seam off the planes the tests cut in
    let side = along.cross(Vec3::new(0.3, -0.5, 0.8));
    let f = Frame::new(foot, along, side).unwrap();
    made::cylinder(&f, mm(r), mm(h), &doc).unwrap().body
}

fn made_of(a: &Brep, b: &Brep, op: BooleanOp, proofs: Proofs, doc: Document) -> Brep {
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, op, &mut cx).unwrap().body
}

fn volume(body: &Brep) -> f64 {
    scx_mass::volume(
        body,
        scx_mass::RelAccuracy::new(1e-7).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// `a` less `b`: a Full clean solid, and smaller by the volume the two have in common.
fn less(name: &str, a: &Brep, b: &Brep, proofs: Proofs, doc: Document) -> Brep {
    let left = made_of(a, b, BooleanOp::Subtract, proofs, doc);
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(&left, &mut cx, Scope::Full).unwrap();
    assert_eq!(report.class, Class::Solid, "{name}: {report:?}");
    assert!(
        report.list.is_empty() && report.undecided.is_empty(),
        "{name}: {report:?}"
    );
    let both = made_of(a, b, BooleanOp::Intersect, proofs, doc);
    let (was, now) = (volume(a), volume(&left) + volume(&both));
    assert!((now - was).abs() <= 1e-6 * was, "{name}: {now} for {was}");
    left
}

/// How many holes each face on the wall's kind of surface has, of those that have any, ascending.
fn holes(body: &Brep, wall: fn(&Surface) -> bool) -> Vec<usize> {
    let mut out: Vec<usize> = body
        .faces()
        .filter(|f| wall(f.surface()) && f.loops().len() > 1)
        .map(|f| f.loops().len() - 1)
        .collect();
    out.sort_unstable();
    out
}

/// A body about the z axis: where the two rings' holes start inside it at an angle about the axis,
/// and which way they run out; the height between the rings; the kind of its wall.
struct Turned {
    name: &'static str,
    body: Brep,
    hole: fn(f64, bool) -> (Point3, Vec3),
    between: f64,
    wall: fn(&Surface) -> bool,
}

fn bodies(doc: Document) -> Vec<Turned> {
    let at = |z: f64| Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
    let cone = |top: f64| {
        made::cone(&at(0.0), [mm(24.0), mm(top)], mm(40.0), &doc)
            .unwrap()
            .body
    };
    let ball = || made::sphere(&at(0.0), mm(20.0), &doc).unwrap().body;
    let level = |a: f64, up: bool| {
        let out = Vec3::new(cos(a), sin(a), 0.0);
        let foot = Point3::new(0.0, 0.0, if up { 22.0 } else { 10.0 });
        (foot + out * 8.0, out)
    };
    let from_middle = |a: f64, up: bool| {
        let b = if up { 0.5 } else { -0.5 };
        let out = Vec3::new(cos(a) * cos(b), sin(a) * cos(b), sin(b));
        (Point3::ORIGIN + out * 15.0, out)
    };
    let from_ring = |a: f64, up: bool| {
        let b = if up { 0.7 } else { -0.7 };
        let round = Vec3::new(cos(a), sin(a), 0.0);
        let out = round * cos(b) + Vec3::Z * sin(b);
        (Point3::ORIGIN + round * 24.0 + out * 4.0, out)
    };
    let on_cylinder: fn(&Surface) -> bool =
        |s| matches!(s, Surface::Cylinder(c) if c.radius().mm() > 10.0);
    let on_cone: fn(&Surface) -> bool = |s| matches!(s, Surface::Cone(_));
    let on_ball: fn(&Surface) -> bool = |s| matches!(s, Surface::Sphere(_));
    let turned = |name, body, hole, between, wall| Turned {
        name,
        body,
        hole,
        between,
        wall,
    };
    let post = made::cylinder(&at(0.0), mm(20.0), mm(40.0), &doc).unwrap();
    let ring = made::torus(&at(0.0), mm(24.0), mm(8.0), &doc).unwrap();
    let axis = rod(Point3::new(0.0, 0.0, -30.0), Vec3::Z, 3.0, 60.0, doc);
    let drilled = made_of(&ball(), &axis, BooleanOp::Subtract, Proofs::Prove, doc);
    vec![
        turned("cylinder", post.body, level, 16.0, on_cylinder),
        turned("cone", cone(12.0), level, 16.0, on_cone),
        turned("pointed cone", cone(0.0), level, 16.0, on_cone),
        turned("ball", ball(), from_middle, 0.0, on_ball),
        turned("drilled ball", drilled, from_middle, 0.0, on_ball),
        turned("ring", ring.body, from_ring, 0.0, |s| {
            matches!(s, Surface::Torus(_))
        }),
    ]
}

/// The rings cut in the body, and each cut after.
fn rings_stay(name: &str) {
    let doc = Document::default();
    let block = |lo: [f64; 3], size: [f64; 3]| {
        let [x, y, z] = lo;
        let f = Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap();
        made::block(&f, size.map(mm), &doc).unwrap().body
    };
    let t = bodies(doc).into_iter().find(|t| t.name == name).unwrap();
    for proofs in PROOFS {
        let name = format!("{name} {proofs:?}");
        let hole = |degrees: f64, up: bool| {
            let (foot, out) = (t.hole)(degrees.to_radians(), up);
            rod(foot, out, 1.2, 30.0, doc)
        };
        let mut body = t.body.clone();
        for k in 0..10_u32 {
            let tool = hole(30.0 + 72.0 * f64::from(k % 5), k >= 5);
            body = made_of(&body, &tool, BooleanOp::Subtract, proofs, doc);
        }
        assert_eq!(holes(&body, t.wall), [10], "{name}");
        // a slab between the rings: each goes to its own part of the wall
        let slab = block([-50.0, -50.0, t.between - 0.5], [100.0, 100.0, 1.0]);
        let cut = less(&name, &body, &slab, proofs, doc);
        assert_eq!(holes(&cut, t.wall), [5, 5], "{name}");
        // the half with the wall's seam, and the other: what is left goes round no more
        for (lo, left) in [(-50.0, 4), (0.0, 6)] {
            let half = block([lo, -50.0, -50.0], [50.0, 100.0, 150.0]);
            let cut = less(&name, &body, &half, proofs, doc);
            assert_eq!(holes(&cut, t.wall), [left], "{name} from {lo}");
        }
        // a hole that crosses the first: the two are one loop, the others are as they were
        let cut = less(&name, &body, &hole(33.0, false), proofs, doc);
        assert_eq!(holes(&cut, t.wall), [10], "{name}");
    }
}

#[test]
fn the_holes_of_a_cylinder_stay_through_the_cuts_beside_them() {
    rings_stay("cylinder");
}

#[test]
fn the_holes_of_a_cone_stay_through_the_cuts_beside_them() {
    rings_stay("cone");
}

#[test]
fn the_holes_of_a_pointed_cone_stay_through_the_cuts_beside_them() {
    rings_stay("pointed cone");
}

#[test]
fn the_holes_of_a_ball_stay_through_the_cuts_beside_them() {
    rings_stay("ball");
}

#[test]
fn the_holes_of_a_drilled_ball_stay_through_the_cuts_beside_them() {
    rings_stay("drilled ball");
}

#[test]
fn the_holes_of_a_ring_stay_through_the_cuts_beside_them() {
    rings_stay("ring");
}

/// A body with holes in the wall whose rim is cut.
struct Rimmed {
    name: &'static str,
    body: Brep,
    holes: Vec<(Point3, Vec3)>,
    /// A cut in the rim, another round the rim from it, and a hole clear of both, as `[lo, size]`.
    notches: [[[f64; 3]; 2]; 2],
    wall: fn(&Surface) -> bool,
}

/// The turned bodies with a rim made where they have none; and a plate.
fn rimmed(doc: Document) -> Vec<Rimmed> {
    let block = |[lo, size]: [[f64; 3]; 2]| {
        let [x, y, z] = lo;
        let f = Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap();
        made::block(&f, size.map(mm), &doc).unwrap().body
    };
    let mut out: Vec<Rimmed> = bodies(doc)
        .into_iter()
        .map(|t| {
            // where the wall is cut off, and the rim's radius and height
            let (off, r, z) = match t.name {
                "cylinder" => (None, 20.0, 0.0),
                "cone" | "pointed cone" => (None, 24.0, 0.0),
                "ball" | "drilled ball" => (Some(16.0), 12.0, 16.0),
                _ => (Some(7.0), 27.9, 7.0),
            };
            let mut body = t.body;
            if let Some(z) = off {
                let end = block([[-50.0, -50.0, z], [100.0, 100.0, 50.0]]);
                body = made_of(&body, &end, BooleanOp::Subtract, Proofs::Prove, doc);
            }
            let hole = |k: u32| (t.hole)((30.0 + 72.0 * f64::from(k % 5)).to_radians(), k >= 5);
            Rimmed {
                name: t.name,
                body,
                holes: (0..11)
                    .map(|k| {
                        if k < 10 {
                            hole(k)
                        } else {
                            (t.hole)(2.2, false)
                        }
                    })
                    .collect(),
                notches: [
                    [[r - 2.0, -1.0, z - 1.0], [4.0, 2.0, 2.0]],
                    [[-1.0, r - 2.0, z - 1.0], [2.0, 4.0, 2.0]],
                ],
                wall: t.wall,
            }
        })
        .collect();
    out.push(Rimmed {
        name: "plate",
        body: block([[0.0; 3], [40.0, 40.0, 10.0]]),
        holes: (0..11_u32)
            .map(|k| (6.0 + 7.0 * f64::from(k % 5), 10.0 + 9.0 * f64::from(k / 5)))
            .map(|(x, y)| (Point3::new(x, y, 5.0), Vec3::Z))
            .collect(),
        notches: [
            [[18.0, -1.0, 7.0], [2.0, 2.0, 5.0]],
            [[39.0, 18.0, 7.0], [2.0, 2.0, 5.0]],
        ],
        wall: |s| matches!(s, Surface::Plane(_)),
    });
    out
}

/// Ten holes in the wall, its rim cut twice, then one more hole: the holes stay through each.
fn holes_stay_as_the_rim_is_cut(names: &[&str]) {
    let doc = Document::default();
    for t in rimmed(doc).into_iter().filter(|t| names.contains(&t.name)) {
        for proofs in PROOFS {
            let name = format!("{} {proofs:?}", t.name);
            let tools: Vec<Brep> = t
                .holes
                .iter()
                .map(|&(foot, out)| rod(foot, out, 1.2, 30.0, doc))
                .collect();
            let (last, first) = tools.split_last().unwrap();
            let mut body = t.body.clone();
            for tool in first {
                body = made_of(&body, tool, BooleanOp::Subtract, proofs, doc);
            }
            assert_eq!(holes(&body, t.wall), [10], "{name}");
            for [lo, size] in t.notches {
                let [x, y, z] = lo;
                let f = Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap();
                let notch = made::block(&f, size.map(mm), &doc).unwrap().body;
                let faces = body.faces().count();
                body = less(&name, &body, &notch, proofs, doc);
                assert_eq!(holes(&body, t.wall), [10], "{name}");
                assert!(body.faces().count() > faces, "{name}");
            }
            let cut = less(&name, &body, last, proofs, doc);
            assert_eq!(holes(&cut, t.wall), [11], "{name}");
        }
    }
}

#[test]
fn the_holes_of_a_cylinder_and_a_cone_stay_as_the_rim_is_cut() {
    holes_stay_as_the_rim_is_cut(&["cylinder", "cone"]);
}

#[test]
fn the_holes_of_a_pointed_cone_and_a_ring_stay_as_the_rim_is_cut() {
    holes_stay_as_the_rim_is_cut(&["pointed cone", "ring"]);
}

#[test]
fn the_holes_of_a_ball_stay_as_the_rim_is_cut() {
    holes_stay_as_the_rim_is_cut(&["ball", "drilled ball"]);
}

#[test]
fn the_holes_of_a_plate_stay_as_its_rim_is_cut() {
    holes_stay_as_the_rim_is_cut(&["plate"]);
}
