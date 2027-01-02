// Written for solidcorex. Apache-2.0.
//! A region that leans to its path, swept round a bend whose axis it reaches past (#4937) or
//! almost reaches.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::{FRAC_1_SQRT_2, PI, TAU};

use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_make::{LawFault, MakeError, Path, PathFrame, Piece, Refusal, Shape, sweep};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_planar::{Region, Segment};

/// An arc of radius 10 in the XY plane about `centre`, to the left where `angle` is positive.
fn arc(centre: [f64; 2], start: [f64; 2], angle: f64) -> Piece {
    Piece::Arc {
        centre: Point3::new(centre[0], centre[1], 0.0),
        axis: if angle < 0.0 {
            -UnitVec3::Z
        } else {
            UnitVec3::Z
        },
        start: Point3::new(start[0], start[1], 0.0),
        angle: angle.abs(),
    }
}

fn line(a: [f64; 2], b: [f64; 2]) -> Piece {
    Piece::Line {
        from: Point3::new(a[0], a[1], 0.0),
        to: Point3::new(b[0], b[1], 0.0),
    }
}

/// The plane at (10, 0, 0) leaning by `lean` about X, which is the way to the axis.
fn plane(lean: f64) -> Frame {
    let n = Vec3::new(0.0, fmath::cos(lean), fmath::sin(lean));
    Frame::new(Point3::new(10.0, 0.0, 0.0), n, Vec3::X).unwrap()
}

/// Sections of half width 2 whose middle is `off` from the axis, on the path's side of it:
/// `side` is 1 for an axis at (0, 0), -1 for one at (20, 0).
fn sections(off: f64, side: f64) -> Vec<(String, Vec<Segment>)> {
    let c = Point2::new(side * (off - 10.0), 0.0);
    let at = |x: f64, y: f64| Point2::new(c.x + 2.0 * x, c.y + 2.0 * y);
    let round = |a: f64| at(fmath::cos(a), fmath::sin(a));
    let mut out = Vec::new();
    for (seam, sense) in [
        (0.0, Sense::Forward),
        (PI, Sense::Reversed),
        (0.6131, Sense::Forward),
    ] {
        let seam_way = Vec2::new(fmath::cos(seam), fmath::sin(seam));
        out.push((
            format!("circle seamed at {seam}"),
            vec![Segment::Circle {
                centre: c,
                radius: 2.0,
                seam: seam_way.normalized().unwrap(),
                sense,
            }],
        ));
    }
    for n in 2..=5_u32 {
        let p = |k: u32| round(0.3 + TAU * f64::from(k % n) / f64::from(n));
        let arcs = (0..n).map(|k| Segment::arc(c, p(k), p(k + 1), Sense::Forward));
        out.push((format!("circle of {n} arcs"), arcs.collect()));
    }
    let corners = [at(-1.0, -1.0), at(1.0, -1.0), at(1.0, 1.0), at(-1.0, 1.0)];
    let sides = |spline: bool| -> Vec<Segment> {
        (0..4)
            .map(|i| {
                let (a, b) = (corners[i], corners[(i + 1) % 4]);
                if spline {
                    Segment::bezier(&[0.0, 0.25, 0.5, 0.75, 1.0].map(|t| a + (b - a) * t)).unwrap()
                } else {
                    Segment::line(a, b)
                }
            })
            .collect()
    };
    out.push(("square".into(), sides(false)));
    out.push(("spline square".into(), sides(true)));
    let half = |a: f64, b: f64| Segment::Ellipse {
        centre: c,
        major: Vec2::new(2.0, 0.0),
        ratio: 0.5,
        start: at(0.0, a),
        end: at(0.0, b),
        sense: Sense::Forward,
    };
    out.push(("ellipse".into(), vec![half(-0.5, 0.5), half(0.5, -0.5)]));
    out
}

/// A circle's four quarters as rational curves, its nearest place to the axis inside one.
fn quarters(off: f64) -> Vec<Segment> {
    let c = Point2::new(off - 10.0, 0.0);
    let at = |x: f64, y: f64| {
        let (s, k) = (fmath::sin(0.3), fmath::cos(0.3));
        Point2::new(c.x + 2.0 * (x * k - y * s), c.y + 2.0 * (x * s + y * k))
    };
    [(1.0, 0.0), (0.0, 1.0), (-1.0, 0.0), (0.0, -1.0)]
        .map(|(x, y)| Segment::Conic {
            start: at(x, y),
            apex: at(x - y, y + x),
            end: at(-y, x),
            weight: FRAC_1_SQRT_2,
        })
        .to_vec()
}

fn swept(segments: Vec<Segment>, lean: f64, pieces: &[Piece]) -> Result<Brep, MakeError> {
    let doc = Document::default();
    let region = Region::new(segments, Vec::new(), doc.resolution()).unwrap();
    let path = Path::new(pieces, doc.resolution()).unwrap();
    let plain = PathFrame::Shaped(Shape::PLAIN);
    let mut cx = PlainCx::new();
    sweep(&region, &plane(lean), &path, &plain, &mut cx.cx(&doc)).map(|m| m.body)
}

fn assert_volume(body: &Brep, want: f64, what: &str) {
    let got = volume(
        body,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    assert!((got - want).abs() <= 1e-7 * want, "{what}: {got} vs {want}");
}

/// #4937: cut along the axis and each side revolved as if it stood upright, a leaning section gave
/// the upright one's body at every lean; its boundary as four arcs, what was left between the near
/// side and the far. Both are refused, and the refusal says what to do.
#[test]
fn a_leaning_region_past_a_bends_axis_is_refused_round_closed_paths() {
    let track = [
        arc([0.0, 0.0], [10.0, 0.0], PI),
        line([-10.0, 0.0], [-10.0, -30.0]),
        arc([0.0, -30.0], [-10.0, -30.0], PI),
        line([10.0, -30.0], [10.0, 0.0]),
    ];
    let paths: [(&str, f64, &[Piece]); 4] = [
        ("ring", 1.0, &[arc([0.0, 0.0], [10.0, 0.0], TAU)]),
        (
            "ring to the right",
            -1.0,
            &[arc([20.0, 0.0], [10.0, 0.0], -TAU)],
        ),
        (
            "ring of two arcs",
            1.0,
            &[
                arc([0.0, 0.0], [10.0, 0.0], PI),
                arc([0.0, 0.0], [-10.0, 0.0], PI),
            ],
        ),
        ("track", 1.0, &track),
    ];
    for (name, side, pieces) in paths {
        for lean in [0.1, 0.5, 1.2] {
            for past in [2e-5, 0.01, 1.0] {
                let mut all = sections(2.0 - past, side);
                if side > 0.0 {
                    all.push(("quarters".into(), quarters(2.0 - past)));
                }
                for (section, segments) in all {
                    let what = format!("{name}, lean {lean}, {past} past, {section}");
                    let refused = swept(segments, lean, pieces).err();
                    let Some(MakeError::Refused(Refusal::Law(fault @ LawFault::Crossing { .. }))) =
                        refused
                    else {
                        panic!("{what}: {refused:?}");
                    };
                    let said = fault.to_string();
                    assert!(said.contains("one side of the bend's axis"), "{said}");
                }
            }
        }
    }
}

/// Short of the axis the ring is built whatever the seam and the pieces of the circle, its volume
/// the upright one's by the cosine of the lean (Pappus: the section is as much lower). Upright, past
/// the axis, it is the near side's.
#[test]
fn a_ring_short_of_its_axis_builds_from_any_drawing_of_the_section() {
    let ring = [arc([0.0, 0.0], [10.0, 0.0], TAU)];
    for lean in [0.1, 1.2] {
        for off in [2.0 + 2e-5, 5.0] {
            let mut all = sections(off, 1.0);
            all.push(("quarters".into(), quarters(off)));
            for (section, segments) in all {
                let area = match section.as_str() {
                    "square" | "spline square" => 16.0,
                    "ellipse" => TAU,
                    _ => 4.0 * PI,
                };
                let what = format!("lean {lean}, {off} off, {section}");
                let body = swept(segments, lean, &ring).unwrap_or_else(|e| panic!("{what}: {e:?}"));
                assert_volume(&body, TAU * off * area * fmath::cos(lean), &what);
            }
        }
    }
    // a 4 x 4 square reaching 1 past: a cylinder of radius 3
    let (_, square) = sections(1.0, 1.0).swap_remove(7);
    assert_volume(&swept(square, 0.0, &ring).unwrap(), 36.0 * PI, "upright");
}

/// Along an open bend, either way, a leaning section nearer the axis than the resolution would leave
/// a hollow there thinner than that: refused, whatever curve is nearest. A little farther it builds.
#[test]
fn a_leaning_region_almost_at_an_open_bends_axis_is_refused() {
    for (side, piece) in [
        (1.0, arc([0.0, 0.0], [10.0, 0.0], 0.8)),
        (-1.0, arc([20.0, 0.0], [10.0, 0.0], -0.8)),
    ] {
        for lean in [0.1, 1.2] {
            for (gap, builds) in [(1e-12, false), (5e-6, false), (2e-5, true)] {
                for (section, segments) in sections(2.0 + gap, side) {
                    let what = format!("side {side}, lean {lean}, {gap:e} off, {section}");
                    let made = swept(segments, lean, &[piece]);
                    if builds {
                        made.unwrap_or_else(|e| panic!("{what}: {e:?}"));
                    } else {
                        let refused = made.err();
                        assert!(
                            matches!(
                                refused,
                                Some(MakeError::Refused(Refusal::ShortPiece { piece: 0, .. }))
                            ),
                            "{what}: {refused:?}"
                        );
                    }
                }
            }
        }
    }
}
