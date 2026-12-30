// Written for solidcorex. Apache-2.0.
//! Walls along a spline, swept straight and turned, with ten holes and then cut through their rim
//! (#2478): the cut moves the outline the holes are drawn beside, and what is kept of each hole goes on
//! standing for it. Each result is a Full clean solid with the holes it should have, and what a cut
//! takes away is what the tool and the body have in common. The other kinds of wall: scx-boolean's
//! `wall_holes_kept`.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_make::{Span, Turn, block, cylinder, extrude, revolve};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{cos, sin};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;

fn mm(size: f64) -> Length {
    Length::from_mm(size)
}

/// `f` asked with `proofs`.
fn with<T>(proofs: Proofs, doc: Document, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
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
    let made = |op| with(proofs, doc, |cx| boolean(a, b, op, cx)).unwrap().body;
    let (left, both) = (made(BooleanOp::Subtract), made(BooleanOp::Intersect));
    let report = with(proofs, doc, |cx| scx_check::check(&left, cx, Scope::Full)).unwrap();
    assert_eq!(report.class, Class::Solid, "{name}: {report:?}");
    assert!(
        report.list.is_empty() && report.undecided.is_empty(),
        "{name}: {report:?}"
    );
    let (was, now) = (volume(a), volume(&left) + volume(&both));
    assert!((now - was).abs() <= 1e-6 * was, "{name}: {now} for {was}");
    left
}

/// The most holes a face has: the wall's.
fn holes(body: &Brep) -> usize {
    let most = body.faces().map(|f| f.loops().len()).max();
    most.unwrap() - 1
}

/// Ten holes in the wall of `body`, `hole` telling where each starts inside it and which way it runs
/// out; its rim cut by each of `notches` (`[lo, size]`); then one more hole.
fn holes_stay(
    name: &str,
    body: &Brep,
    hole: impl Fn(u32) -> (Point3, Vec3),
    notches: [[[f64; 3]; 2]; 2],
    doc: Document,
) {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let name = format!("{name} {proofs:?}");
        let tool = |k: u32| {
            let (foot, out) = hole(k);
            let side = out.cross(Vec3::new(0.3, -0.5, 0.8));
            let f = Frame::new(foot, out, side).unwrap();
            let rod = with(proofs, doc, |cx| cylinder(&f, mm(1.2), mm(30.0), cx));
            rod.unwrap().body
        };
        let mut body = body.clone();
        for k in 0..10 {
            let cut = with(proofs, doc, |cx| {
                boolean(&body, &tool(k), BooleanOp::Subtract, cx)
            });
            body = cut.unwrap().body;
        }
        assert_eq!(holes(&body), 10, "{name}");
        for [[x, y, z], size] in notches {
            let f = Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap();
            let notch = with(proofs, doc, |cx| block(&f, size.map(mm), cx)).unwrap();
            let faces = body.faces().count();
            body = less(&name, &body, &notch.body, proofs, doc);
            assert_eq!(holes(&body), 10, "{name}");
            assert!(body.faces().count() > faces, "{name}");
        }
        let cut = less(&name, &body, &tool(10), proofs, doc);
        assert_eq!(holes(&cut), 11, "{name}");
    }
}

/// A region from `x = back` to a spline that bows from 20 to 21 as `y` goes from 0 to 40.
fn bowed(back: f64, doc: Document) -> Region {
    let p = Point2::new;
    let spline = Segment::Cubic {
        start: p(20.0, 0.0),
        c1: p(24.0, 13.0),
        c2: p(16.0, 26.0),
        end: p(21.0, 40.0),
    };
    let sides = vec![
        spline,
        Segment::line(p(21.0, 40.0), p(back, 40.0)),
        Segment::line(p(back, 40.0), p(back, 0.0)),
        Segment::line(p(back, 0.0), p(20.0, 0.0)),
    ];
    Region::new(sides, vec![], doc.resolution()).unwrap()
}

#[test]
fn the_holes_of_a_wall_swept_along_a_spline_stay_as_its_rim_is_cut() {
    let doc = Document::default();
    let up = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let span = Span::new(mm(0.0), mm(40.0));
    let body = with(Proofs::Prove, doc, |cx| {
        extrude(&bowed(0.0, doc), &up, span, cx)
    });
    let body = body.unwrap().body;
    let wall = |s: &Surface| matches!(s, Surface::Nurbs(_));
    assert!(body.faces().any(|f| wall(f.surface())));
    let hole = |k: u32| {
        let (y, z) = (6.0 + 7.0 * f64::from(k % 5), 10.0 + 9.0 * f64::from(k / 5));
        (Point3::new(14.0, y, z), Vec3::X)
    };
    let notches = [
        [[15.0, 19.0, -1.0], [10.0, 2.0, 2.0]],
        [[15.0, 19.0, 39.0], [10.0, 2.0, 2.0]],
    ];
    holes_stay("swept", &body, hole, notches, doc);
}

#[test]
fn the_holes_of_a_wall_turned_from_a_spline_stay_as_its_rim_is_cut() {
    let doc = Document::default();
    let up = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    // turned about the sketch's y axis
    let body = with(Proofs::Prove, doc, |cx| {
        revolve(&bowed(8.0, doc), &up, Turn::Full, cx)
    });
    let body = body.unwrap().body;
    let wall = |s: &Surface| matches!(s, Surface::Procedural(_));
    assert!(body.faces().any(|f| wall(f.surface())));
    let hole = |k: u32| {
        let turn = (30.0 + 72.0 * f64::from(k)).to_radians() + if k == 10 { 0.6 } else { 0.0 };
        let out = Vec3::new(cos(turn), 0.0, sin(turn));
        let along = if k < 5 { 12.0 } else { 24.0 };
        (Point3::new(0.0, along, 0.0) + out * 12.0, out)
    };
    let notches = [
        [[17.0, -1.0, -1.0], [6.0, 2.0, 2.0]],
        [[-1.0, -1.0, 17.0], [2.0, 2.0, 6.0]],
    ];
    holes_stay("turned", &body, hole, notches, doc);
}
