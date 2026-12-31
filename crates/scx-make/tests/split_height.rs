// Written for solidcorex. Apache-2.0.
//! A face split along a closed curve in space on one side of the body only
//! (`scx_boolean::curve_sweep::sweep_between`): the curve is swept along a direction and every
//! strip ends at a given height below and above it, so the sheet cuts the face the curve lies on
//! and leaves the far side whole, where a sweep through the whole body cuts that too.
//!
//! The rod: radius 12 about the z axis, z from 0 to 24, and on it the closed curve where the
//! block x 0..20, y -7.5..7.5, z 6..18 cuts its surface: two arcs in the planes z = 6 and
//! z = 18 (which hold the sweep along x, so their strips are flat, with curved sides) and two
//! lines along z. By hand the patch is `12 (2 asin(7.5 / 12)) 12 = 194.437881`, the rest of the
//! round face `2 pi 12 24 - 194.437881 = 1615.119487`.
#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use std::f64::consts::PI;
use std::sync::Arc;

use scx_boolean::curve_sweep::{HeightStrip, Heights, Piece, sweep, sweep_between};
use scx_boolean::{BooleanError, Tool, split_faces};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, Face, FaceId};
use scx_check::{Class, Scope};
use scx_curve::{Circle, Curve, Ellipse, Line};
use scx_make::{Bound, Made, Span, cylinder, extrude, face};
use scx_mass::{RelAccuracy, face_area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_planar::{Region, Segment};
use scx_surface::Surface;

const R: f64 = 12.0;
/// Half the curve's width, and the lines' height over the axis plane y = 0.
const HALF: f64 = 7.5;

fn with_cx<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn near(got: f64, want: f64, what: &str) {
    assert!(
        (got - want).abs() <= 1e-9 * want.abs().max(1.0),
        "{what}: {got}, by hand {want}"
    );
}

fn area(f: Face<'_>) -> f64 {
    face_area(
        f,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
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

fn line(a: Point3, b: Point3) -> Piece {
    Piece {
        curve: Curve::Line(Line::through(a, b).unwrap()),
        span: Extent1d::new(0.0, 1.0).unwrap(),
    }
}

/// The arc of radius `r` about the z axis at height `z`, from the angle `a` to `b` (either way).
fn arc(r: f64, z: f64, a: f64, b: f64) -> Piece {
    let up = if b > a { Vec3::Z } else { -Vec3::Z };
    let start = Vec3::new(fmath::cos(a), fmath::sin(a), 0.0);
    let frame = Frame::new(Point3::new(0.0, 0.0, z), up, start).unwrap();
    Piece {
        curve: Curve::Circle(Circle::new(frame, mm(r), Sense::Forward).unwrap()),
        span: Extent1d::new(0.0, (b - a).abs()).unwrap(),
    }
}

/// The curve on the rod where the block cuts it.
fn curve_on_rod() -> Vec<Piece> {
    let a = fmath::asin(HALF / R);
    let x = (R * R - HALF * HALF).sqrt();
    let p = |y: f64, z: f64| Point3::new(x, y, z);
    vec![
        arc(R, 6.0, -a, a),
        line(p(HALF, 6.0), p(HALF, 18.0)),
        arc(R, 18.0, a, -a),
        line(p(-HALF, 18.0), p(-HALF, 6.0)),
    ]
}

/// The rod with its seam at the angle `seam`; its round face.
fn rod(seam: f64, cx: &mut Cx<'_>) -> (Brep, FaceId) {
    let x = Vec3::new(fmath::cos(seam), fmath::sin(seam), 0.0);
    let frame = Frame::new(Point3::ORIGIN, Vec3::Z, x).unwrap();
    let made = cylinder(&frame, mm(R), mm(24.0), cx).unwrap();
    let round = round_faces(&made.body);
    assert_eq!(round.len(), 1);
    (made.body, round[0])
}

fn round_faces(b: &Brep) -> Vec<FaceId> {
    b.faces()
        .filter(|f| !matches!(f.surface(), Surface::Plane(_)))
        .map(Face::id)
        .collect()
}

/// A strip as the sheet of its face.
fn sheet(s: &HeightStrip, cx: &mut Cx<'_>) -> Made<FaceId> {
    let (u, v) = (s.swept.u.unwrap(), s.swept.v.unwrap());
    let bound = s.region.clone().map_or_else(
        || Bound::Box(Extent2d::from_bounds(u.min(), v.min(), u.max(), v.max()).unwrap()),
        Bound::Region,
    );
    face(&s.swept.surface, &bound, cx).unwrap()
}

/// `faces` of `body` split by `pieces` swept along `dir` between `below` and `above`; the sheets
/// and the result pass the full check, and the volume stays.
fn split(
    body: &Brep,
    faces: &[FaceId],
    pieces: &[Piece],
    dir: Vec3,
    [below, above]: [f64; 2],
    cx: &mut Cx<'_>,
) -> Result<Brep, BooleanError> {
    let heights = Heights {
        below: mm(below),
        above: mm(above),
    };
    let dir = UnitVec3::checked(dir).unwrap();
    let res = body.resolution();
    let mut budget = Budget::unlimited();
    let strips = sweep_between(pieces, dir, heights, res, &mut budget, &Stop::new()).unwrap();
    let sheets: Vec<Made<FaceId>> = strips.iter().map(|s| sheet(s, cx)).collect();
    for (i, s) in sheets.iter().enumerate() {
        clean(&s.body, Class::Sheet, cx, &format!("strip {i}"));
    }
    let tools: Vec<Tool<'_>> = sheets
        .iter()
        .map(|m| Tool::Sheet {
            sheet: &m.body,
            facing: m.faces,
        })
        .collect();
    let done = split_faces(body, faces, &tools, cx)?.body;
    clean(&done, Class::Solid, cx, "the split body");
    near(vol(&done), vol(body), "the volume");
    Ok(done)
}

fn clean(b: &Brep, class: Class, cx: &mut Cx<'_>, what: &str) {
    let found = scx_check::check(b, cx, Scope::Full).unwrap();
    assert!(
        found.list.is_empty() && found.undecided.is_empty(),
        "{what}: {found:?}"
    );
    assert_eq!(found.class, class, "{what}");
}

/// The areas of the faces of `b` off a plane, ascending.
fn round_areas(b: &Brep) -> Vec<f64> {
    let mut a: Vec<f64> = round_faces(b)
        .into_iter()
        .map(|f| area(b.face(f).unwrap()))
        .collect();
    a.sort_by(f64::total_cmp);
    a
}

/// The round face is the patch of `want` and the rest in one face, nothing cut on the far side. A
/// seam that crosses the patch parts it in two faces, as the seam parts any piece of a split
/// face; it adds nothing else.
fn patch_and_rest(b: &Brep, want: f64, across: bool, what: &str) {
    let got = round_areas(b);
    let n = if across { 2 } else { 1 };
    assert_eq!(got.len(), n + 1, "{what}: {got:?}");
    near(got[..n].iter().sum(), want, what);
    near(got[n], 2.0 * PI * R * 24.0 - want, what);
    assert_eq!(b.faces().len(), n + 3, "{what}: the caps stay whole");
}

/// The patch by hand.
fn patch() -> f64 {
    let patch = R * 2.0 * fmath::asin(HALF / R) * 12.0;
    assert!((patch - 194.437_881).abs() < 1e-6, "{patch}");
    patch
}

/// Whether a seam at `seam` runs inside the patch, off its two lines.
fn inside(seam: f64) -> bool {
    seam.abs() < fmath::asin(HALF / R)
}

/// Seam angles about the rod's axis: in the curve's middle, inside it off the middle, on its two
/// lines, just past one, and away from it, the far side's middle included.
fn seams() -> Vec<f64> {
    let a = fmath::asin(HALF / R);
    vec![
        0.0,
        0.3,
        0.6131,
        a,
        -a,
        a + 0.01,
        1.226,
        PI / 2.0,
        1.9,
        PI,
        -PI / 2.0,
    ]
}

#[test]
fn a_rod_is_split_on_the_near_side_only_wherever_its_seam_is() {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for seam in seams() {
            with_cx(proofs, |cx| {
                let (body, round) = rod(seam, cx);
                // The far side is `2 sqrt(144 - 56.25) = 18.735` behind the lines.
                for heights in [[5.0, 5.0], [2.0, 9.0], [18.7, 0.5]] {
                    let what = format!("{proofs:?}, seam {seam}, {heights:?}");
                    let got = split(&body, &[round], &curve_on_rod(), Vec3::X, heights, cx)
                        .unwrap_or_else(|e| panic!("{what}: {e:?}"));
                    patch_and_rest(&got, patch(), inside(seam), &what);
                }
            });
        }
    }
}

/// The same curve run the other way round, and swept the other way: `below` is then outside.
#[test]
fn either_way_round_and_either_way_along_split_the_same() {
    let back: Vec<Piece> = {
        let a = fmath::asin(HALF / R);
        let x = (R * R - HALF * HALF).sqrt();
        let p = |y: f64, z: f64| Point3::new(x, y, z);
        vec![
            line(p(-HALF, 6.0), p(-HALF, 18.0)),
            arc(R, 18.0, -a, a),
            line(p(HALF, 18.0), p(HALF, 6.0)),
            arc(R, 6.0, a, -a),
        ]
    };
    with_cx(Proofs::Prove, |cx| {
        let (body, round) = rod(0.6131, cx);
        for (pieces, dir) in [
            (&back, Vec3::X),
            (&back, -Vec3::X),
            (&curve_on_rod(), -Vec3::X),
        ] {
            let got = split(&body, &[round], pieces, dir, [4.0, 7.0], cx).unwrap();
            patch_and_rest(&got, patch(), true, "turned");
        }
    });
}

/// What the heights are for: swept through the whole rod the same curve cuts the far side too.
#[test]
fn a_sweep_through_the_whole_rod_cuts_the_far_side_too() {
    with_cx(Proofs::Prove, |cx| {
        let (body, round) = rod(PI / 2.0, cx);
        let past = 60.0;
        let reach = Extent3d::from_bounds(-past, -past, -past, past, past, past).unwrap();
        let strips = sweep(
            &curve_on_rod(),
            UnitVec3::checked(Vec3::X).unwrap(),
            &reach,
            body.resolution(),
        )
        .unwrap();
        let far = Extent1d::new(-past, past).unwrap();
        let sheets: Vec<Made<FaceId>> = strips
            .into_iter()
            .map(|mut s| {
                (s.u, s.v) = (s.u.or(Some(far)), s.v.or(Some(far)));
                sheet(
                    &HeightStrip {
                        swept: s,
                        region: None,
                    },
                    cx,
                )
            })
            .collect();
        let tools: Vec<Tool<'_>> = sheets
            .iter()
            .map(|m| Tool::Sheet {
                sheet: &m.body,
                facing: m.faces,
            })
            .collect();
        let done = split_faces(&body, &[round], &tools, cx).unwrap().body;
        let got = round_areas(&done);
        assert_eq!(got.len(), 3, "a patch on either side");
        near(got[0], patch(), "near");
        near(got[1], patch(), "far");
    });
}

/// Two tilted sections in place of the level ones: the planes `z = 18 + y / 5` and
/// `z = 6 - y / 10` hold the sweep, so the ellipse arcs' strips are flat. Over the angle the
/// height is `12 + 0.3 y`, whose odd part cancels: the patch keeps its area.
#[test]
fn ellipse_arcs_in_planes_along_the_sweep_split_the_near_side() {
    let a = fmath::asin(HALF / R);
    let x = (R * R - HALF * HALF).sqrt();
    let tilted = |z: f64, k: f64, back: bool| {
        // o + (12, 0, 0) cos t + 12 (0, 1, k) sin t
        let f = Frame::new(Point3::new(0.0, 0.0, z), Vec3::new(0.0, -k, 1.0), Vec3::X).unwrap();
        let (f, span) = if back {
            let down = Frame::new(f.origin(), -f.z().as_vec(), Vec3::X).unwrap();
            (down, Extent1d::new(-a, a).unwrap())
        } else {
            (f, Extent1d::new(-a, a).unwrap())
        };
        let long = R * (1.0 + k * k).sqrt();
        Piece {
            curve: Curve::Ellipse(Ellipse::new(f, mm(R), mm(long), Sense::Forward).unwrap()),
            span,
        }
    };
    let top = |y: f64| 18.0 + y / 5.0;
    let bottom = |y: f64| 6.0 - y / 10.0;
    let p = |y: f64, z: f64| Point3::new(x, y, z);
    let pieces = vec![
        tilted(6.0, -0.1, false),
        line(p(HALF, bottom(HALF)), p(HALF, top(HALF))),
        tilted(18.0, 0.2, true),
        line(p(-HALF, top(-HALF)), p(-HALF, bottom(-HALF))),
    ];
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for seam in [0.0, 0.6131, PI] {
            with_cx(proofs, |cx| {
                let (body, round) = rod(seam, cx);
                let got = split(&body, &[round], &pieces, Vec3::X, [6.0, 3.0], cx)
                    .unwrap_or_else(|e| panic!("{proofs:?}, seam {seam}: {e:?}"));
                patch_and_rest(&got, patch(), inside(seam), "tilted");
            });
        }
    }
}

/// A wall whose section is one cubic, split by a chain with two cubic pieces lying in planes
/// along the sweep: x = 20 + 18 s (1 - s), y = -15 + 30 s, so along it dx/dy = -y / 25 and the
/// patch between y = -7.5 and 7.5 is 12 high and `integral sqrt(1 + (y / 25)^2) dy` long.
#[test]
fn spline_pieces_split_a_spline_wall_and_leave_the_far_wall() {
    let cubic = [[20.0, -15.0], [26.0, -5.0], [26.0, 5.0], [20.0, 15.0]];
    let q = |i: usize| Point2::new(cubic[i][0], cubic[i][1]);
    let c = |x: f64, y: f64| Point2::new(x, y);
    let piece = |z: f64, back: bool| {
        let mut points: Vec<[f64; 3]> = cubic.iter().map(|p| [p[0], p[1], z]).collect();
        if back {
            points.reverse();
        }
        let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
        Piece {
            curve: Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap())),
            span: Extent1d::new(0.25, 0.75).unwrap(),
        }
    };
    let x = 20.0 + 18.0 * 0.25 * 0.75;
    let p = |y: f64, z: f64| Point3::new(x, y, z);
    let pieces = vec![
        piece(6.0, false),
        line(p(HALF, 6.0), p(HALF, 18.0)),
        piece(18.0, true),
        line(p(-HALF, 18.0), p(-HALF, 6.0)),
    ];
    let length = |y: f64| {
        let t = y / 25.0;
        12.5 * (t * (1.0 + t * t).sqrt() + fmath::asinh(t))
    };
    let patch = 12.0 * 2.0 * length(HALF);
    let wall = 24.0 * 2.0 * length(15.0);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        with_cx(proofs, |cx| {
            let region = Region::new(
                vec![
                    Segment::line(c(0.0, 15.0), c(0.0, -15.0)),
                    Segment::line(c(0.0, -15.0), q(0)),
                    Segment::cubic(q(0), q(1), q(2), q(3)),
                    Segment::line(q(3), c(0.0, 15.0)),
                ],
                vec![],
                cx.doc.resolution(),
            )
            .unwrap();
            let body = extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(24.0)), cx)
                .unwrap()
                .body;
            let round = round_faces(&body);
            assert_eq!(round.len(), 1);
            let got = split(&body, &round, &pieces, Vec3::X, [8.0, 2.0], cx)
                .unwrap_or_else(|e| panic!("{proofs:?}: {e:?}"));
            let areas = round_areas(&got);
            assert_eq!(areas.len(), 2, "{areas:?}");
            assert!(
                (areas[0] - patch).abs() < 1e-5,
                "{areas:?}, by hand {patch}"
            );
            assert!(
                (areas[1] - (wall - patch)).abs() < 1e-5,
                "{areas:?}, by hand {}",
                wall - patch
            );
            assert_eq!(got.faces().len(), 7, "the flat walls stay whole");
        });
    }
}

/// Lines alone, on a sloping roof, swept straight down: each strip leans with its line. The
/// block is 40 x 30, its roof `z = 20 + x / 4`; the curve is over the rectangle x 10..30,
/// y 8..20, so the patch is `240 sqrt(1 + 1/16)`, and the floor, asked for too, stays whole.
#[test]
fn a_chain_of_lines_splits_a_roof_and_not_the_floor() {
    let roof = |x: f64, y: f64| Point3::new(x, y, 20.0 + x / 4.0);
    let c = [
        roof(10.0, 8.0),
        roof(30.0, 8.0),
        roof(30.0, 20.0),
        roof(10.0, 20.0),
    ];
    let pieces: Vec<Piece> = (0..4).map(|i| line(c[i], c[(i + 1) % 4])).collect();
    for proofs in [Proofs::Prove, Proofs::Sample] {
        with_cx(proofs, |cx| {
            // The side view, x across and z up, run along -y from y = 30.
            let q = |x: f64, z: f64| Point2::new(x, z);
            let region = Region::new(
                vec![
                    Segment::line(q(0.0, 0.0), q(40.0, 0.0)),
                    Segment::line(q(40.0, 0.0), q(40.0, 30.0)),
                    Segment::line(q(40.0, 30.0), q(0.0, 20.0)),
                    Segment::line(q(0.0, 20.0), q(0.0, 0.0)),
                ],
                vec![],
                cx.doc.resolution(),
            )
            .unwrap();
            let frame = Frame::new(Point3::new(0.0, 30.0, 0.0), -Vec3::Y, Vec3::X).unwrap();
            let body = extrude(&region, &frame, Span::new(mm(0.0), mm(30.0)), cx)
                .unwrap()
                .body;
            let level: Vec<FaceId> = body
                .faces()
                .filter(|f| match f.surface() {
                    Surface::Plane(p) => p.frame().z().z.abs() > 0.5,
                    _ => false,
                })
                .map(Face::id)
                .collect();
            assert_eq!(level.len(), 2, "the roof and the floor");
            let got = split(&body, &level, &pieces, -Vec3::Z, [3.0, 7.0], cx)
                .unwrap_or_else(|e| panic!("{proofs:?}: {e:?}"));
            assert_eq!(got.faces().len(), 7, "one patch more");
            let lean = (17.0_f64 / 16.0).sqrt();
            for want in [240.0 * lean, 960.0 * lean, 1200.0] {
                let hits = got
                    .faces()
                    .filter(|f| (area(*f) - want).abs() < 1e-8 * want)
                    .count();
                assert_eq!(hits, 1, "one face of {want}");
            }
        });
    }
}

/// A whole circle about the sweep, on the rod's top: a cylinder's strip. The floor stays whole.
#[test]
fn a_circle_on_the_top_leaves_the_floor_whole() {
    let circle = [arc(5.0, 24.0, 0.0, 2.0 * PI)];
    with_cx(Proofs::Prove, |cx| {
        let (body, _) = rod(0.0, cx);
        let caps: Vec<FaceId> = body
            .faces()
            .filter(|f| matches!(f.surface(), Surface::Plane(_)))
            .map(Face::id)
            .collect();
        // Up through the top it may run as far as it likes; down it stops short of the floor.
        for (dir, heights) in [(Vec3::Z, [3.0, 40.0]), (-Vec3::Z, [40.0, 3.0])] {
            let got = split(&body, &caps, &circle, dir, heights, cx).unwrap();
            assert_eq!(got.faces().len(), 4);
            for want in [25.0 * PI, 119.0 * PI, 144.0 * PI] {
                assert_eq!(
                    got.faces()
                        .filter(|f| (area(*f) - want).abs() < 1e-8 * want)
                        .count(),
                    1,
                    "one face of {want}"
                );
            }
        }
    });
}

/// The curve reaches round past the rod's sides, to 100 degrees either way: its arcs turn back
/// across the sweep there. With the heights short of the next meeting (the lines stand 4.17
/// behind the sides' other flank) the patch is `12 (200 degrees) 12`.
#[test]
fn a_curve_round_past_the_sides_splits_its_own_patch() {
    let a = 100.0_f64.to_radians();
    let (x, y) = (R * fmath::cos(a), R * fmath::sin(a));
    let p = |y: f64, z: f64| Point3::new(x, y, z);
    let pieces = vec![
        arc(R, 6.0, -a, a),
        line(p(y, 6.0), p(y, 18.0)),
        arc(R, 18.0, a, -a),
        line(p(-y, 18.0), p(-y, 6.0)),
    ];
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for (seam, across) in [(PI, false), (0.6131, true), (PI / 2.0, true)] {
            with_cx(proofs, |cx| {
                let (body, round) = rod(seam, cx);
                let got = split(&body, &[round], &pieces, Vec3::X, [2.0, 2.0], cx)
                    .unwrap_or_else(|e| panic!("{proofs:?}, seam {seam}: {e:?}"));
                patch_and_rest(&got, 2.0 * a * R * 12.0, across, "round the sides");
            });
        }
    }
}
