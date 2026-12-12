// Written for solidcorex. Apache-2.0.
//! SolidCraft's `a_cut_cylinders_rims_are_drawn_on_their_own_arc` (`crates/kernel-solidcore/
//! tests/hidden_lines.rs`, PF3018 batch B10), restated over scx's boolean and hidden-line
//! drawing and held to closed forms: the rims' and chords' seen and hidden lengths, and where
//! the rims' drawn points lie.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::{FRAC_PI_3, TAU};

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape};
use scx_curve::Curve;
use scx_hlr::{Drawing, DrawnLine, Source, View, Visibility, prepare};
use scx_num::budget::Stop;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{block, cylinder};

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn draw(body: &Brep, d: Vec3, up: Vec3) -> Drawing {
    let view = View::new(d, up).unwrap();
    with_cx(|cx| {
        let scene = prepare(&[(body, Frame::WORLD)], cx).unwrap();
        scene.hidden_lines(&view, cx).unwrap()
    })
}

/// A drawn edge's curve.
fn curve<'a>(body: &'a Brep, line: &DrawnLine) -> Option<&'a Curve> {
    let Source::Edge(e) = line.source else {
        return None;
    };
    match body.edge(e).unwrap().shape() {
        EdgeShape::Curve { curve, .. } => Some(curve),
        EdgeShape::Collapsed => None,
    }
}

/// The length of a drawn edge's spans that are seen (`seen`) or hidden (`!seen`).
fn length(body: &Brep, line: &DrawnLine, seen: bool) -> f64 {
    let c = curve(body, line).unwrap();
    line.spans
        .iter()
        .filter(|s| matches!(s.visibility, Visibility::Visible) == seen)
        .map(|s| arc(c, s.t.min(), s.t.max()))
        .sum()
}

/// The length of `c` from `t0` to `t1` (a circle's parameter is its angle; a line's length
/// is its chord).
fn arc(c: &Curve, t0: f64, t1: f64) -> f64 {
    match c {
        Curve::Circle(k) => k.radius().mm() * (t1 - t0),
        _ => (c.point(t1) - c.point(t0)).length(),
    }
}

/// The drawn edges of `body` that are rims (circles) or chords (lines on the flat at x = 5
/// at the top or bottom).
fn edges<'a>(body: &'a Brep, d: &'a Drawing, rims: bool) -> impl Iterator<Item = &'a DrawnLine> {
    d.lines.iter().filter(move |l| match curve(body, l) {
        Some(Curve::Circle(_)) => rims,
        Some(Curve::Line(_)) => {
            let c = curve(body, l).unwrap();
            let (a, b) = (c.point(l.spans[0].t.min()), c.point(l.spans[0].t.max()));
            !rims && (a.z - b.z).abs() < 1e-9 && (a.x - 5.0).abs() < 1e-9
        }
        _ => false,
    })
}

/// SolidCraft's `a_cut_cylinders_rims_are_drawn_on_their_own_arc`: a cylinder of radius 10
/// and height 20 cut by the plane x = 5 (kept the side x >= 5): each rim runs from -60 to 60
/// degrees. Seen down z, the near rim is seen and the far one hidden, each a third of a turn of
/// radius 10, every point of them at the radius and on the side x >= 5; the chords closing
/// them on the flat, `2 10 sin 60` each, likewise. Seen along x, the rims reach no further
/// from the axis than half the chord. Every span is decided.
#[test]
fn a_cut_cylinders_rims_are_drawn_on_their_own_arc() {
    let doc = Document::default();
    let mm = Length::from_mm;
    let round = cylinder(&Frame::WORLD, mm(10.0), mm(20.0), &doc)
        .unwrap()
        .body;
    let keep_at = Frame::new(
        Point3::new(5.0, -20.0, -5.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let keep = block(&keep_at, [mm(20.0), mm(40.0), mm(30.0)], &doc)
        .unwrap()
        .body;
    let body = with_cx(|cx| boolean(&round, &keep, BooleanOp::Intersect, cx))
        .unwrap()
        .body;
    let d = draw(&body, Vec3::new(0.0, 0.0, -1.0), Vec3::new(0.0, 1.0, 0.0));
    assert_eq!(d.exhausted, None);
    for l in &d.lines {
        for s in &l.spans {
            assert!(
                matches!(
                    s.visibility,
                    Visibility::Visible | Visibility::Hidden { .. }
                ),
                "{l:?}"
            );
        }
    }
    let rim = 10.0 * 2.0 * FRAC_PI_3;
    let total = |rims: bool, seen: bool| -> f64 {
        edges(&body, &d, rims).map(|l| length(&body, l, seen)).sum()
    };
    let near = |a: f64, b: f64, what: &str| assert!((a - b).abs() < 1e-6, "{what}: {a} vs {b}");
    near(total(true, true), rim, "near rim");
    near(total(true, false), rim, "far rim");
    let chord = 20.0 * fmath::sin(FRAC_PI_3);
    near(total(false, true), chord, "near chord");
    near(total(false, false), chord, "far chord");
    let mut drawn = 0;
    for l in edges(&body, &d, true) {
        let c = curve(&body, l).unwrap();
        for s in &l.spans {
            assert!(s.t.length() <= TAU);
            for k in 0..=8 {
                let p = c.point(s.t.min() + s.t.length() * f64::from(k) / 8.0);
                assert!(
                    (fmath::hypot(p.x, p.y) - 10.0).abs() < 1e-9 && p.x >= 5.0 - 1e-9,
                    "{p:?} on {l:?}"
                );
                drawn += 1;
            }
        }
    }
    assert!(drawn > 8);
    // From the flat side, along x: the rims' drawn points reach half the chord across.
    let d = draw(&body, Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
    let mut reach = 0.0f64;
    for l in edges(&body, &d, true) {
        let c = curve(&body, l).unwrap();
        for s in &l.spans {
            for k in 0..=64 {
                let p = c.point(s.t.min() + s.t.length() * f64::from(k) / 64.0);
                reach = reach.max(p.y.abs());
            }
        }
    }
    near(reach, chord / 2.0, "rims from the flat side");
}
