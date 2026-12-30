// Written for solidcorex. Apache-2.0.
//! A side drafted, turned or moved until it touches a hole's rim or a boss's foot (row PF10293,
//! issue #795). Within the resolution the walls touch at one point and the face there is pinched,
//! as when the hole is drilled after the draft. A wall exactly the resolution thick is a wall, and
//! a cut that deep a cut. The place of the hole's seam does not decide.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::Scope;
use scx_local::Motion;
use scx_make::{block, cylinder};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{atan, cos, sin};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_offset::Join;
use scx_surface::{Plane, Surface};

/// The side leans in by 1 in 5.
const LEAN: f64 = 0.2;
/// A seam at the touch, away from it, square to it, and 8e-6 and 5e-5 beside it on a radius of 5.
const SEAMS: [f64; 5] = [0.0, 0.6131, FRAC_PI_2, 1.6e-6, 1e-5];

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// A block 60 x 40 x `h` with cylinders of radius 5 about vertical axes: holes, or bosses 8 high
/// on its top. Each is given by its axis's x and y and the angle of its seam from +x.
fn made(h: f64, boss: bool, at: &[(f64, f64, f64)]) -> Brep {
    with_cx(|cx| {
        let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let mut body = block(&frame, [60.0, 40.0, h].map(mm), cx).unwrap().body;
        for &(x, y, seam) in at {
            let (z, high, op) = if boss {
                (h, 8.0, BooleanOp::Union)
            } else {
                (-1.0, h + 2.0, BooleanOp::Subtract)
            };
            let along = Vec3::new(cos(seam), sin(seam), 0.0);
            let frame = Frame::new(Point3::new(x, y, z), Vec3::Z, along).unwrap();
            let tool = cylinder(&frame, mm(5.0), mm(high), cx).unwrap().body;
            body = boolean(&body, &tool, op, cx).unwrap().body;
        }
        body
    })
}

/// The side at x = 60.
fn side(b: &Brep) -> FaceId {
    b.faces()
        .find(|f| match f.surface() {
            Surface::Plane(p) => {
                (p.frame().origin().x - 60.0).abs() < 1e-9 && p.frame().z().as_vec().x.abs() > 0.999
            }
            _ => false,
        })
        .unwrap()
        .id()
}

type Built = Result<Brep, String>;

fn drafted(b: &Brep) -> Built {
    let floor = Plane::new(Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap());
    with_cx(|cx| {
        scx_offset::draft_faces(
            b,
            &[side(b)],
            &floor,
            UnitVec3::Z,
            scx_local::DraftAngle::FromPull(atan(LEAN)),
            cx,
        )
        .map(|d| d.body)
        .map_err(|e| e.to_string())
    })
}

fn turned(b: &Brep) -> Built {
    let by = Motion::Rotate {
        point: Point3::new(60.0, 0.0, 0.0),
        axis: Vec3::Y.normalized().unwrap(),
        angle: -atan(LEAN),
    };
    with_cx(|cx| {
        scx_offset::direct::move_faces(b, &[side(b)], by, cx)
            .map(|d| d.body)
            .map_err(|e| e.to_string())
    })
}

fn moved(b: &Brep, by: f64) -> Built {
    with_cx(|cx| {
        scx_offset::offset_faces(b, &[(side(b), mm(-by))], Join::Extend, cx)
            .map(|d| d.body)
            .map_err(|e| e.to_string())
    })
}

/// `built` has these counts of faces, edges and vertices and this volume, the full check finds
/// nothing on it, and at each of `touches` (and nowhere else) four edges of a face end.
fn is(what: &str, built: Built, counts: [usize; 3], vol: f64, touches: &[Point3]) {
    let b = built.unwrap_or_else(|e| panic!("{what}: {e}"));
    let got = [b.faces().count(), b.edges().count(), b.vertices().count()];
    assert_eq!(got, counts, "{what}");
    let v = volume(
        &b,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    assert!((v - vol).abs() < 1e-9 * vol, "{what}: {v} for {vol}");
    let full = with_cx(|cx| scx_check::check(&b, cx, Scope::Full).unwrap());
    assert!(
        full.undecided.is_empty() && full.list.is_empty(),
        "{what}: {:?} {:?}",
        full.list,
        full.undecided
    );
    let shared: Vec<Point3> = b
        .vertices()
        .filter(|v| {
            let ends = |e: scx_brep::Edge<'_>| e.ends().iter().filter(|&&w| w == v.id()).count();
            b.edges().map(ends).sum::<usize>() > 3
        })
        .map(scx_brep::Vertex::point)
        .collect();
    assert_eq!(shared.len(), touches.len(), "{what}: {shared:?}");
    for p in touches {
        assert!(
            shared.iter().any(|q| q.distance(*p) < 1e-5),
            "{what}: {shared:?}"
        );
    }
}

/// The hole's top rim comes `g` short of the side's top edge, at x = 55.
#[test]
fn a_side_drafted_or_turned_onto_a_hole_s_rim_touches_it() {
    let vol = 57500.0 - 625.0 * PI;
    let touch = [Point3::new(55.0, 20.0, 25.0)];
    for seam in SEAMS {
        for (op, name) in [
            (drafted as fn(&Brep) -> Built, "drafted"),
            (turned, "turned"),
        ] {
            // A seam within the resolution of the touch is the shared vertex.
            let there = if (5.0 * seam).abs() < 1e-5 {
                [7, 16, 10]
            } else {
                [7, 17, 11]
            };
            for (g, counts, touches) in [
                (-1e-5, [7, 18, 12], &[][..]),
                // At this lean the walls cut each other 2.5e-5 deep.
                (-5e-6, [7, 18, 12], &[]),
                (-1e-6, there, &touch),
                (0.0, there, &touch),
                (1e-6, there, &touch),
                (1e-5, [7, 15, 10], &[]),
            ] {
                let body = made(25.0, false, &[(50.0 - g, 20.0, seam)]);
                let what = format!("{name}, seam {seam}, short by {g}");
                is(&what, op(&body), counts, vol, touches);
            }
        }
    }
}

/// Two holes touched at once, and a boss touched from outside.
#[test]
fn a_side_drafted_onto_two_rims_or_a_boss_s_foot_touches_each() {
    for seam in SEAMS {
        let near = (5.0 * seam).abs() < 1e-5;
        let two = made(25.0, false, &[(50.0, 10.0, seam), (50.0, 30.0, seam)]);
        let counts = if near { [8, 20, 12] } else { [8, 22, 14] };
        let at = [10.0, 30.0].map(|y| Point3::new(55.0, y, 25.0));
        is(
            "two holes",
            drafted(&two),
            counts,
            57500.0 - 1250.0 * PI,
            &at,
        );

        let boss = made(10.0, true, &[(53.0, 20.0, seam)]);
        let counts = if near { [8, 16, 10] } else { [8, 17, 11] };
        let at = [Point3::new(58.0, 20.0, 10.0)];
        is("a boss", drafted(&boss), counts, 23600.0 + 200.0 * PI, &at);
    }
}

/// A side moved straight in leaves a wall exactly the resolution thick standing, with the hole's
/// seam square to it or at the thinnest place; a boss it comes under by the same is cut.
#[test]
fn a_side_moved_to_the_resolution_leaves_the_wall() {
    for seam in [0.0, FRAC_PI_2] {
        let body = made(25.0, false, &[(50.0 - 1e-5, 20.0, seam)]);
        is(
            "moved",
            moved(&body, 5.0),
            [7, 15, 10],
            55000.0 - 625.0 * PI,
            &[],
        );
    }
}

/// A side drafted well into a hole still opens it.
#[test]
fn a_side_drafted_past_a_hole_s_rim_opens_it() {
    let body = made(25.0, false, &[(50.5, 20.0, 0.0)]);
    let b = drafted(&body).unwrap();
    let got = [b.faces().count(), b.edges().count(), b.vertices().count()];
    assert_eq!(got, [7, 18, 12]);
}
