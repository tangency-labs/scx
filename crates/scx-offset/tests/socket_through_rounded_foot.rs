// Written for solidcorex. Apache-2.0.
//! Row `PF8722`: a block rounded down its uprights and round its foot, with a square socket up
//! through the foot whose walls stand on the lines where the foot's rounds turn level, so that
//! no flat is left under it and each corner of the socket stands on a corner ball's lowest
//! point. Hollowed, the socket's grown walls cut the balls short of that point.
#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Size};
use scx_boolean::BooleanOp;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, Edge};
use scx_check::{Class, Scope};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::Join;
use scx_surface::blend::Section;

/// The block's side and height, the rounds' radius, and how far up the socket goes.
const SIDE: f64 = 20.0;
const HIGH: f64 = 16.0;
const R: f64 = 4.0;
const DEEP: f64 = 10.0;

fn block(at: [f64; 3], size: [f64; 3], cx: &mut Cx<'_>) -> Brep {
    let frame = Frame::new(Point3::new(at[0], at[1], at[2]), Vec3::Z, Vec3::X).unwrap();
    scx_make::block(&frame, size.map(Length::from_mm), cx)
        .unwrap()
        .body
}

fn socketed(cx: &mut Cx<'_>) -> Brep {
    let blank = block([0.0; 3], [SIDE, SIDE, HIGH], cx);
    let on_top = |p: Point3| p.z > 0.5 * HIGH;
    let edges = blank
        .edges()
        .filter(|e| !(on_top(e.start().point()) && on_top(e.end().point())))
        .map(Edge::id)
        .collect();
    let ask = BlendAsk {
        edges,
        size: Size::Radius(Length::from_mm(R)),
        section: Section::Circle,
    };
    let rounded = scx_blend::blend(&blank, &[ask], cx).unwrap().done.body;
    let across = SIDE - 2.0 * R;
    let tool = block([R, R, -1.0], [across, across, DEEP + 1.0], cx);
    scx_boolean::boolean(&rounded, &tool, BooleanOp::Subtract, cx)
        .unwrap()
        .body
}

/// The rounded block about the core square of side `b`, with rounds `r`, `h` high.
fn rounded(b: f64, r: f64, h: f64) -> f64 {
    // The foot's cut at height z is the core square grown by s, r^2 = s^2 + (r - z)^2.
    let foot = b * b * r + b * PI * r * r + PI * 2.0 / 3.0 * r * r * r;
    foot + (h - r) * (b * b + 4.0 * b * r + PI * r * r)
}

/// The cavity's volume at wall `t`, worked out without the kernel: the inner rounded block less
/// the socket grown by `t`, which reaches down to the rounds beyond the core square.
fn cavity(t: f64) -> f64 {
    let (b, r) = (SIDE - 2.0 * R, R - t);
    let level = (r * r - t * t).sqrt();
    let strip = r * t - 0.5 * (t * level + r * r * fmath::asin(t / r));
    let n = 200_u32;
    let step = t / f64::from(n);
    let mid = |i: u32| (f64::from(i) + 0.5) * step;
    let corner: f64 = (0..n)
        .flat_map(|i| (0..n).map(move |j| (i, j)))
        .map(|(i, j)| r - (r * r - mid(i) * mid(i) - mid(j) * mid(j)).sqrt())
        .sum::<f64>()
        * step
        * step;
    let grown = b + 2.0 * t;
    rounded(b, r, HIGH - 2.0 * t) - (grown * grown * DEEP - 4.0 * b * strip - 4.0 * corner)
}

fn sound(b: &Brep, what: &str, cx: &mut Cx<'_>) -> f64 {
    let found = scx_check::check(b, cx, Scope::Full).unwrap();
    assert!(
        found.list.is_empty() && found.undecided.is_empty(),
        "{what}: {:?} {:?}",
        found.list,
        found.undecided
    );
    assert_eq!(found.class, Class::Solid, "{what}");
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

#[test]
fn a_socket_standing_on_the_corner_balls_lowest_points_is_hollowed() {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let doc = Document::default();
        let settings = Settings::new().with_proofs(proofs);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let b = socketed(&mut cx);
        let core = SIDE - 2.0 * R;
        let whole = rounded(core, R, HIGH) - core * core * DEEP;
        let v = sound(&b, "the block", &mut cx);
        assert!((v - whole).abs() < 1e-5, "{v} {whole}");
        for t in [0.1, 0.5] {
            let what = format!("{proofs:?} wall {t}");
            let made = scx_offset::shell(&b, &[], Length::from_mm(-t), Join::Extend, &mut cx)
                .unwrap_or_else(|e| panic!("{what}: {e:?}"))
                .body;
            let (v, truth) = (sound(&made, &what, &mut cx), whole - cavity(t));
            // the inner balls' nets stand within 1e-6 of them, on some 40 square millimetres
            assert!((v - truth).abs() < 1e-4, "{what}: {v} {truth}");
            assert_eq!(made.faces().count(), 2 * b.faces().count(), "{what}");
        }
    }
}

/// The block taken in by half all round, its rounds and balls about their centres, with the
/// socket's walls across y moved out by 0.6 and those across x leaning 30 degrees in over the
/// air, their planes `below` off the balls' lowest points. Where the first walls meet the rounds'
/// edges, 0.0518 up from there, the leaning walls stand 0.0259 nearer: at 0.05 those corners are
/// still in the socket and the balls end on both walls; at 0.02 the leaning walls cut them off,
/// another shape, which is refused.
#[test]
fn a_leaning_wall_that_cuts_off_the_other_walls_corner_is_refused() {
    use scx_surface::{Cylinder, Plane, Sphere, Surface};
    let doc = Document::default();
    let settings = Settings::new();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let b = socketed(&mut cx);
    let (sin, cos) = (0.5, 0.75_f64.sqrt());
    let small = Length::from_mm(R - 0.5);
    let toward = |c: f64| if c < 0.5 * SIDE { 1.0 } else { -1.0 };
    for (below, builds) in [(0.05, true), (0.02, false)] {
        let mut asks: Vec<(scx_brep::FaceId, Surface)> = Vec::new();
        let mut walls = 0;
        for f in b.faces() {
            let new = match f.surface() {
                Surface::Cylinder(c) => Cylinder::new(*c.frame(), small, c.sense()).unwrap().into(),
                Surface::Sphere(s) => Sphere::new(*s.frame(), small, s.sense()).unwrap().into(),
                Surface::Plane(pl) => {
                    let (o, n) = (pl.frame().origin(), pl.frame().z().as_vec());
                    let along = pl.frame().x().as_vec();
                    let across = if n.y.abs() > 0.9 { o.y } else { o.x };
                    if n.z.abs() > 0.9 {
                        continue;
                    }
                    let outside = across.min(SIDE - across) < 0.5 * R;
                    walls += usize::from(!outside);
                    let into = Vec3::new(n.x.abs(), n.y.abs(), 0.0) * toward(across);
                    let frame = if outside {
                        Frame::new(o + into * 0.5, n, along)
                    } else if n.y.abs() > 0.9 {
                        Frame::new(o - into * 0.6, n, along)
                    } else {
                        let air = Vec3::new(into.x * cos, 0.0, -sin);
                        let foot = Point3::new(o.x, o.y, 0.5) - air * below;
                        let n = if n.dot(into) > 0.0 { air } else { -air };
                        Frame::new(foot, n, Vec3::Y)
                    };
                    Plane::new(frame.unwrap()).into()
                }
                other => panic!("{other:?}"),
            };
            asks.push((f.id(), new));
        }
        assert_eq!(walls, 4);
        match scx_local::replace_faces(&b, &asks, &mut cx) {
            Ok(made) if builds => {
                sound(&made.body, "leaning", &mut cx);
            }
            Err(e) if !builds => println!("refused: {e:?}"),
            other => panic!("{below}: {:?}", other.map(|_| "built")),
        }
    }
}
