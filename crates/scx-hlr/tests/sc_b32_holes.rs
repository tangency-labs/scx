// Written for solidcorex. Apache-2.0.
//! PF3018 batch B32: SolidCraft's hole drawings (`crates/kernel-solidcore/tests/hidden_lines.rs`
//! at 3ca17ff6e4: `a_holes_rims_and_outline_are_drawn_where_they_are`,
//! `a_blind_holes_flat_bottom_is_drawn_once_as_a_hidden_line` and
//! `a_holes_far_rim_shows_only_through_its_near_rim`), restated over scx's boolean and
//! hidden-line drawing on a 40 x 40 x 10 plate with a hole of radius 5, held to closed forms:
//! lengths on the screen of the rims and outlines seen, hidden and drawn, and, at a slant,
//! which points of the far rim show (exactly those inside the near rim's ellipse).
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::disallowed_methods
)]

use core::f64::consts::{PI, TAU};

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape};
use scx_curve::Curve;
use scx_hlr::{Cover, Drawing, DrawnLine, Source, Span, View, Visibility, prepare};
use scx_num::budget::Stop;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{block, cylinder};

/// Samples along a span for its length on the screen.
const STEPS: u32 = 1024;

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// The 40 x 40 x 10 plate less a bore of radius 5 about z from `z0`, 20 long.
fn plate(z0: f64) -> Brep {
    let doc = Document::default();
    let mm = Length::from_mm;
    let at = Frame::new(
        Point3::new(-20.0, -20.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let slab = block(&at, [mm(40.0), mm(40.0), mm(10.0)], &doc)
        .unwrap()
        .body;
    let axis = Frame::new(
        Point3::new(0.0, 0.0, z0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let bore = cylinder(&axis, mm(5.0), mm(20.0), &doc).unwrap().body;
    with_cx(|cx| boolean(&slab, &bore, BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

fn draw(body: &Brep, view: &View) -> Drawing {
    let d = with_cx(|cx| {
        let scene = prepare(&[(body, Frame::WORLD)], cx).unwrap();
        scene.hidden_lines(view, cx).unwrap()
    });
    assert_eq!(d.exhausted, None);
    d
}

/// The drawn line's point at `t`, if it is an edge or a silhouette with a curve.
fn point(body: &Brep, line: &DrawnLine, t: f64) -> Point3 {
    match &line.source {
        Source::Edge(e) => match body.edge(*e).unwrap().shape() {
            EdgeShape::Curve { curve, .. } => curve.point(t),
            EdgeShape::Collapsed => panic!("a collapsed edge drawn"),
        },
        Source::Silhouette { curve, .. } => curve.point(t),
    }
}

/// Whether the line is an edge on a circle.
fn is_rim(body: &Brep, line: &DrawnLine) -> bool {
    let Source::Edge(e) = line.source else {
        return false;
    };
    matches!(
        body.edge(e).unwrap().shape(),
        EdgeShape::Curve {
            curve: Curve::Circle(_),
            ..
        }
    )
}

/// The span's points on the screen, `STEPS + 1` of them.
fn on_screen(body: &Brep, view: &View, line: &DrawnLine, s: &Span) -> Vec<Point2> {
    (0..=STEPS)
        .map(|k| {
            let t = s.t.min() + s.t.length() * f64::from(k) / f64::from(STEPS);
            view.screen(point(body, line, t), Point3::ORIGIN)
        })
        .collect()
}

fn screen_length(q: &[Point2]) -> f64 {
    q.windows(2).map(|w| (w[1] - w[0]).length()).sum()
}

fn seen(s: &Span) -> bool {
    matches!(s.visibility, Visibility::Visible)
}

fn hidden(s: &Span) -> bool {
    matches!(s.visibility, Visibility::Hidden { .. })
}

fn drawn(s: &Span) -> bool {
    matches!(s.cover, Cover::Drawn)
}

fn near(a: f64, b: f64, tol: f64, what: &str) {
    assert!((a - b).abs() <= tol, "{what}: {a} vs {b}");
}

/// `a_holes_rims_and_outline_are_drawn_where_they_are`: down the bore, the near rim is a whole
/// circle in sight, `2 pi 5` long, and the far one under it (not drawn); from the side, the
/// bore's outline is two hidden lines the plate's thickness long, 5 either side of the axis,
/// with nothing of it in sight. Every span is decided.
#[test]
fn a_holes_rims_and_outline_are_drawn_where_they_are() {
    let body = plate(-5.0);
    let view = View::new(Vec3::new(0.0, 0.0, -1.0), Vec3::new(0.0, 1.0, 0.0)).unwrap();
    let d = draw(&body, &view);
    let (mut near_rim, mut far_rim) = (0.0, 0.0);
    for l in d.lines.iter().filter(|l| is_rim(&body, l)) {
        for s in &l.spans {
            assert!(seen(s) || hidden(s), "{l:?}");
            let z = point(&body, l, s.t.min()).z;
            let len = 5.0 * s.t.length();
            if (z - 10.0).abs() < 1e-9 {
                assert!(seen(s) && drawn(s), "the near rim: {s:?}");
                near_rim += len;
            } else {
                assert!(z.abs() < 1e-9 && !drawn(s), "the far rim: {s:?}");
                far_rim += len;
            }
        }
    }
    near(near_rim, TAU * 5.0, 1e-9, "the near rim");
    near(far_rim, TAU * 5.0, 1e-9, "the far rim, under it");

    let view = View::new(Vec3::new(0.0, 1.0, 0.0), Vec3::new(0.0, 0.0, 1.0)).unwrap();
    let d = draw(&body, &view);
    let (mut shown, mut behind, mut outlines) = (0.0, 0.0, 0);
    for l in d
        .lines
        .iter()
        .filter(|l| matches!(l.source, Source::Silhouette { .. }))
    {
        outlines += 1;
        for s in l.spans.iter().filter(|s| drawn(s)) {
            assert!(seen(s) || hidden(s), "{l:?}");
            let q = on_screen(&body, &view, l, s);
            for p in &q {
                assert!((p.x.abs() - 5.0).abs() <= 1e-9, "{p:?}");
            }
            if seen(s) {
                shown += screen_length(&q);
            } else {
                behind += screen_length(&q);
            }
        }
    }
    assert_eq!(outlines, 2, "{:?}", d.lines);
    near(behind, 2.0 * 10.0, 1e-9, "the outline's hidden length");
    near(shown, 0.0, 0.0, "the outline in sight");
}

/// `a_blind_holes_flat_bottom_is_drawn_once_as_a_hidden_line`: a hole of radius 5 drilled 6
/// deep into the plate; from the front and from the side its flat bottom's rim, seen edge on,
/// is drawn as one hidden line 10 long and 10 wide on the screen (the way back lies under
/// it), none of it in sight.
#[test]
fn a_blind_holes_flat_bottom_is_drawn_once_as_a_hidden_line() {
    let body = plate(4.0);
    for d in [Vec3::new(0.0, 1.0, 0.0), Vec3::new(1.0, 0.0, 0.0)] {
        let view = View::new(d, Vec3::new(0.0, 0.0, 1.0)).unwrap();
        let drawing = draw(&body, &view);
        let (mut hidden_len, mut seen_len) = (0.0, 0.0);
        let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
        for l in drawing.lines.iter().filter(|l| is_rim(&body, l)) {
            for s in l.spans.iter().filter(|s| drawn(s)) {
                let q = on_screen(&body, &view, l, s);
                if !q.iter().all(|p| (p.y - 4.0).abs() <= 1e-9) {
                    continue;
                }
                assert!(seen(s) || hidden(s), "{s:?}");
                for p in &q {
                    lo = lo.min(p.x);
                    hi = hi.max(p.x);
                }
                if seen(s) {
                    seen_len += screen_length(&q);
                } else {
                    hidden_len += screen_length(&q);
                }
            }
        }
        near(hidden_len, 2.0 * 5.0, 1e-9, "the bottom's hidden length");
        near(hi - lo, 2.0 * 5.0, 1e-9, "the bottom's width");
        near(seen_len, 0.0, 0.0, "the bottom in sight");
    }
}

/// `a_holes_far_rim_shows_only_through_its_near_rim`: the through hole seen at a slant
/// (along `(0, 0.25, -1)`, y up): the near rim, an ellipse on the screen, is all in sight and
/// as long as that ellipse (summed over 4096 chords); the far rim, the same ellipse moved, is
/// in sight exactly where it lies inside the near rim's ellipse and hidden where outside (to
/// 1e-3 of the radius), and as long as the ellipse in all, more than 1 of it each way.
#[test]
fn a_holes_far_rim_shows_only_through_its_near_rim() {
    let body = plate(-5.0);
    let view = View::new(Vec3::new(0.0, 0.25, -1.0), Vec3::new(0.0, 1.0, 0.0)).unwrap();
    let d = draw(&body, &view);
    let screen = |p: Point3| view.screen(p, Point3::ORIGIN);
    let o = screen(Point3::ORIGIN);
    let (ax, by) = (
        screen(Point3::new(5.0, 0.0, 0.0)) - o,
        screen(Point3::new(0.0, 5.0, 0.0)) - o,
    );
    // The radius, in the rim's own circle, of a screen point against the rim at height `z`.
    let radial = |q: Point2, z: f64| {
        let c = screen(Point3::new(0.0, 0.0, z));
        let (x, y) = (q.x - c.x, q.y - c.y);
        let det = ax.x * by.y - ax.y * by.x;
        ((x * by.y - y * by.x) / det).hypot((ax.x * y - ax.y * x) / det)
    };
    let (mut near_rim, mut far_shown, mut far_hidden) = (0.0, 0.0, 0.0);
    for l in d.lines.iter().filter(|l| is_rim(&body, l)) {
        for s in l.spans.iter().filter(|s| drawn(s)) {
            let q = on_screen(&body, &view, l, s);
            let len = screen_length(&q);
            if q.iter().all(|p| (radial(*p, 10.0) - 1.0).abs() <= 1e-3) {
                assert!(seen(s), "{s:?}");
                near_rim += len;
                continue;
            }
            assert!(
                q.iter().all(|p| (radial(*p, 0.0) - 1.0).abs() <= 1e-3),
                "not on a rim: {s:?}"
            );
            for p in &q {
                let inside = radial(*p, 10.0);
                if seen(s) {
                    assert!(
                        inside <= 1.0 + 1e-3,
                        "{p:?} shows, {inside} out of the near rim"
                    );
                } else {
                    assert!(hidden(s), "{s:?}");
                    assert!(
                        inside >= 1.0 - 1e-3,
                        "{p:?} hidden, {inside} in the near rim"
                    );
                }
            }
            if seen(s) {
                far_shown += len;
            } else {
                far_hidden += len;
            }
        }
    }
    let at = |k: f64| {
        let t = k * TAU / 4096.0;
        Point2::new(
            ax.x * t.cos() + by.x * t.sin(),
            ax.y * t.cos() + by.y * t.sin(),
        )
    };
    let ellipse: f64 = (0..4096)
        .map(|i| (at(f64::from(i) + 1.0) - at(f64::from(i))).length())
        .sum();
    assert!(ellipse < TAU * 5.0 && ellipse > PI * 5.0, "{ellipse}");
    near(near_rim, ellipse, 0.01, "the near rim");
    near(far_shown + far_hidden, ellipse, 0.01, "the far rim");
    assert!(
        far_shown > 1.0 && far_hidden > 1.0,
        "{far_shown} {far_hidden}"
    );
}
