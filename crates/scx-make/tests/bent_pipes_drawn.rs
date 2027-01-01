// Written for solidcorex. Apache-2.0.
//! Two bent pipes, one the mirror image of the other, joined where their bends begin, and drawn
//! from the front, the top and the side (#4059). The seam lies in the mirror plane `x = 0` and
//! is stored as splines of thousands of pieces, about 150,000 chords on the sheet.
//!
//! - From the front all of them lie on one upright line, which the search for crossings sorted
//!   by `x` looked at pair by pair.
//! - From the top and the side a contour of each bend (the top and bottom circle of its torus)
//!   touches the seam where the bend begins, square to it: whether it crosses there is not a
//!   question of signs, and the contours stayed undecided.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::{FRAC_PI_2, FRAC_PI_4};

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape};
use scx_hlr::{Cover, Drawing, HlrError, Source, View, Visibility};
use scx_make::{PathFrame, Piece, Shape, sweep, sweep_path};
use scx_num::Proofs;
use scx_num::budget::Stop;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_planar::{Region, Segment};

/// The pipe's radius, its upright's height and its bend's radius.
const R: f64 = 12.0;
const H: f64 = 30.0;
const BEND: f64 = 36.0;

/// What SolidCraft gives one drawing.
const BUDGET: u64 = 1 << 30;

/// What the front view takes at any turn of the sheet, with room: about 60 units a chord. Every
/// pair of the seam's chords would be ten thousand million.
const FRONT: u64 = 12_000_000;

fn moved(body: &Brep, by: &Affine, doc: Document) -> Brep {
    let mut d = body.edit();
    d.transform(by, &doc).unwrap();
    d.finish(&doc).map(|(b, _)| b).unwrap()
}

/// A pipe of radius `r` up [`H`], then a quarter bend of radius [`BEND`] towards `-x`, joined
/// with its mirror image in `x = 0`.
fn pipes(r: f64, doc: Document) -> Brep {
    let profile = Region::new(
        vec![Segment::circle(Point2::new(0.0, 0.0), r, Sense::Forward)],
        Vec::new(),
        doc.resolution(),
    )
    .unwrap();
    let top = Point3::new(0.0, 0.0, H);
    let pieces = [
        Piece::Line {
            from: Point3::ORIGIN,
            to: top,
        },
        Piece::Arc {
            centre: Point3::new(-BEND, 0.0, H),
            axis: UnitVec3::checked(-Vec3::Y).unwrap(),
            start: top,
            angle: FRAC_PI_2,
        },
    ];
    let path = sweep_path(&pieces, &profile, doc.resolution()).unwrap();
    let frame = PathFrame::Shaped(Shape::PLAIN);
    let one = sweep(
        &profile,
        &Frame::WORLD,
        &path,
        &frame,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let mirror = Affine::reflection(Point3::ORIGIN, Vec3::X).unwrap();
    let two = moved(&one, &mirror, doc);
    boolean(&one, &two, BooleanOp::Union, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

fn draw(body: &Brep, view: &View, settings: &Settings, stop: &Stop) -> Result<Drawing, HlrError> {
    let (doc, mut scratch) = (Document::default(), Scratch::new());
    let mut cx = Cx::new(&doc, settings, &mut scratch, stop, &NoTrace);
    scx_hlr::prepare(&[(body, Frame::WORLD)], &mut cx)?.hidden_lines(view, &mut cx)
}

/// The front, top and side views: a name, the sight, and up and right on the sheet.
fn views() -> [(&'static str, Vec3, Vec3, Vec3); 3] {
    [
        ("front", Vec3::Y, Vec3::Z, Vec3::X),
        ("top", -Vec3::Z, Vec3::Y, Vec3::X),
        ("side", -Vec3::X, Vec3::Z, -Vec3::Y),
    ]
}

/// The drawing whole: nothing waits, nothing is uncertain and the budget held.
fn whole(d: &Drawing, what: &str) {
    assert!(d.exhausted.is_none(), "{what}: {:?}", d.exhausted);
    assert!(d.unsupported.is_empty(), "{what}");
    for (n, l) in d.lines.iter().enumerate() {
        for s in &l.spans {
            assert!(
                matches!(
                    s.visibility,
                    Visibility::Visible | Visibility::Hidden { .. }
                ),
                "{what}: line {n} {s:?}"
            );
        }
    }
}

/// The world point of a drawn line at `t`.
fn point(body: &Brep, source: &Source, t: f64) -> Point3 {
    match source {
        Source::Edge(e) => match body.edge(*e).unwrap().shape() {
            EdgeShape::Curve { curve, .. } => curve.point(t),
            EdgeShape::Collapsed => panic!("a drawn edge has a curve"),
        },
        Source::Silhouette { curve, .. } => curve.point(t),
    }
}

/// The least and the greatest `at` over the drawn seen spans, each sampled along it.
fn seen(body: &Brep, d: &Drawing, at: impl Fn(Point3) -> f64) -> [f64; 2] {
    let mut out = [f64::INFINITY, f64::NEG_INFINITY];
    for l in &d.lines {
        for s in &l.spans {
            if s.visibility != Visibility::Visible || s.cover != Cover::Drawn {
                continue;
            }
            for k in 0..=64 {
                let v = at(point(
                    body,
                    &l.source,
                    s.t.min() + (s.t.max() - s.t.min()) * f64::from(k) / 64.0,
                ));
                out = [out[0].min(v), out[1].max(v)];
            }
        }
    }
    out
}

/// Every view comes out whole within SolidCraft's budget, under both proof modes, and its
/// seen lines reach as far as the pipes do: `|x| <= 36`, `|y| <= 12`, `0 <= z <= 78`.
#[test]
fn the_front_top_and_side_views_come_out_whole() {
    let doc = Document::default();
    let body = pipes(R, doc);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let settings = Settings::new().with_budget(BUDGET).with_proofs(proofs);
        for (name, sight, up, right) in views() {
            let what = format!("{name} {proofs:?}");
            let view = View::new(sight, up).unwrap();
            let d = draw(&body, &view, &settings, &Stop::new()).unwrap();
            whole(&d, &what);
            let reach = |v: Vec3| {
                let far = |x: f64, y: f64| {
                    [
                        -x * v.x.abs() - y * v.y.abs(),
                        x * v.x.abs() + y * v.y.abs(),
                    ]
                };
                if v == Vec3::Z {
                    [0.0, H + BEND + R]
                } else {
                    far(BEND, R)
                }
            };
            for axis in [up, right] {
                let got = seen(&body, &d, |p| (p - Point3::ORIGIN).dot(axis));
                let want = reach(axis);
                for (g, w) in got.iter().zip(want) {
                    assert!((g - w).abs() < 1e-6, "{what} {axis:?}: {got:?} {want:?}");
                }
            }
        }
    }
}

/// The seam starts on the outline `y = +-12` of the side view, at `z = 30`, and leaves it by
/// `u^4 / (24 * 72^2)` at `u` above. A stretch of it told as seen there, shorter than anything a
/// sheet shows, puts nothing new on the sheet: all of it lies on another line that is seen and
/// drawn, and nowhere near the seam's other half, which starts on the other side.
#[test]
fn a_seen_stretch_too_short_to_show_lies_on_the_side_views_outline() {
    let doc = Document::default();
    let body = pipes(R, doc);
    let (_, sight, up, _) = views()[2];
    let view = View::new(sight, up).unwrap();
    let settings = Settings::new().with_budget(BUDGET);
    let d = draw(&body, &view, &settings, &Stop::new()).unwrap();
    let ink: Vec<(usize, Vec<Point3>)> = d
        .lines
        .iter()
        .enumerate()
        .flat_map(|(n, l)| {
            let drawn = l
                .spans
                .iter()
                .filter(|s| s.visibility == Visibility::Visible && s.cover == Cover::Drawn);
            drawn.map(move |s| (n, &l.source, s.t))
        })
        .map(|(n, source, t)| {
            let at = |k: i32| t.min() + (t.max() - t.min()) * f64::from(k) / 16.0;
            (n, (0..=16).map(|k| point(&body, source, at(k))).collect())
        })
        .collect();
    let long = |p: &[Point3]| p.windows(2).map(|w| w[0].distance(w[1])).sum::<f64>();
    for (n, short) in ink.iter().filter(|(_, p)| long(p) < 1e-3) {
        let side = R.copysign(short[0].y);
        for p in short {
            assert!((p.y - side).abs() < 1e-12, "line {n}: {p:?}");
            let under = ink.iter().any(|(m, q)| {
                let z = q.iter().map(|q| q.z);
                m != n
                    && q.iter().all(|q| (q.y - side).abs() < 1e-9)
                    && z.clone().fold(f64::INFINITY, f64::min) <= p.z + 1e-9
                    && z.fold(f64::NEG_INFINITY, f64::max) >= p.z - 1e-9
            });
            assert!(under, "line {n}: {p:?} is on no other line");
        }
    }
}

/// The front view's work does not depend on how the part is turned on the sheet: the seam's
/// chords share one `x`, one `y` or lie along a slope, and one budget holds for all.
#[test]
fn the_front_view_costs_no_more_on_a_turned_sheet() {
    let doc = Document::default();
    let body = pipes(R, doc);
    let settings = Settings::new().with_budget(FRONT);
    for turn in [0.0, 0.3, FRAC_PI_4, FRAC_PI_2] {
        let up = Vec3::Z * fmath::cos(turn) + Vec3::X * fmath::sin(turn);
        let view = View::new(Vec3::Y, up).unwrap();
        let d = draw(&body, &view, &settings, &Stop::new()).unwrap();
        whole(&d, &format!("turned by {turn}"));
    }
}

/// A stop ends the drawing as a stop.
#[test]
fn a_stop_ends_the_drawing() {
    let doc = Document::default();
    let body = pipes(3.0, doc);
    let stop = Stop::new();
    stop.set();
    let view = View::new(Vec3::Y, Vec3::Z).unwrap();
    assert_eq!(
        draw(&body, &view, &Settings::new(), &stop).unwrap_err(),
        HlrError::Stopped
    );
}
