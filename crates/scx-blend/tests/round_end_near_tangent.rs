// Written for solidcorex. Apache-2.0.
//! A round ending where its arc misses tangency with a cylinder by a small angle (PF2147,
//! SolidCraft #24512 obstacle N, the pin's kernel case
//! `24512-round-end-misses-tangency-by-1e-4-rad`).
//!
//! The cylinder `x^2 + y^2 < 42^2` (z 0 to 5) and the arm 2 tall to `x = 60` on concave arcs
//! of radius 10: with `A = (sqrt 1104, 40)`, `T = (42 / 52) A` (where the arc about `A` would
//! touch the cylinder), each arc is turned by `theta` about `T`, so it still passes through `T`
//! and misses tangency there by `theta` (outwards). The arm's top edge chain on `+y` (the arc
//! and the straight wall) is rounded 0.6. The round ends at `T`, trimmed along its crease with
//! the cylinder's wall, which carries on downwards.
//!
//! At `T` the round's torus and the cylinder cross `theta` from tangent, so their crossing turns
//! in a knee of radius `0.6 sin(theta)` there (`scx_surface::meet_curvature`). At `theta = 1e-4`
//! that is 6e-5 mm, below the pin's shape tolerance (tests 13 and 14), and the check passes it
//! over as the definition's own knee (`scx_check::Knee`); at `3e-3` the knee is wide enough to
//! pass by itself. The pin refuses `1e-4` (its 10-degree tangency tolerance takes the end as a
//! tangent end); the truth is the body built here, by the closed form in the case file.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::sync::Arc;

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Finding, Findings, Scope, TrimFault};
use scx_curve::{Curve, ShapeTest};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Claim};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_planar::Segment;
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Span};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn full(b: &Brep) -> Findings {
    with_cx(|cx| scx_check::check(b, cx, Scope::Full).unwrap())
}

/// The findings of the tests a knee touches: test 13's sharp trims and test 14's radii.
fn radius_findings(f: &Findings) -> Vec<&Finding> {
    f.list
        .iter()
        .filter(|x| {
            matches!(
                x,
                Finding::CurveShape {
                    test: ShapeTest::Radius,
                    ..
                } | Finding::TrimShape {
                    fault: TrimFault::Sharp,
                    ..
                }
            )
        })
        .collect()
}

/// Every finding but those is the crossing's polyline's corners (`ShapeTest::Kink`): the
/// crossing built here is a degree-1 fit whose corners pass 1 degree near the end, a separate
/// defect from the knee (reported with PF2147; the recorded case's crossing is a cubic and
/// clean).
fn only_polyline_kinks(b: &Brep, f: &Findings) {
    for x in &f.list {
        let Finding::CurveShape {
            edge,
            test: ShapeTest::Kink,
            ..
        } = x
        else {
            panic!("{x:?}");
        };
        let EdgeShape::Curve {
            curve: Curve::Nurbs(n),
            ..
        } = b.edge(*edge).unwrap().shape()
        else {
            panic!("{x:?}");
        };
        assert_eq!(n.degree(), 1, "{x:?}");
    }
}

/// The edge whose curve passes nearest `p` at its middle.
fn edge_at(b: &Brep, p: Point2, z: f64) -> EdgeId {
    let q = Point3::new(p.x, p.y, z);
    let mut best = (f64::INFINITY, None);
    for e in b.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            let d = (curve.point(interval.mid()) - q).length();
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    assert!(best.0 < 1e-6, "no edge at {q:?}: {}", best.0);
    best.1.unwrap()
}

/// The arm's arc centre `A1` and the touch point `T` for `theta`.
fn centre(theta: f64) -> (Point2, Point2) {
    let a = Point2::new(1104.0_f64.sqrt(), 40.0);
    let t = Point2::new(a.x * 42.0 / 52.0, a.y * 42.0 / 52.0);
    let (s, c) = fmath::sin_cos(theta);
    let (dx, dy) = (a.x - t.x, a.y - t.y);
    (Point2::new(t.x + c * dx - s * dy, t.y + s * dx + c * dy), t)
}

/// The cylinder and the arm for `theta`, joined; with the round's two edges (the arc's and the
/// wall's top edges on `+y`).
fn body(theta: f64) -> (Brep, Vec<EdgeId>) {
    let doc = Document::default();
    let (a1, t) = centre(theta);
    let j = Point2::new(a1.x, a1.y - 10.0);
    let flip = |p: Point2| Point2::new(p.x, -p.y);
    let segs = vec![
        Segment::arc(a1, j, t, Sense::Reversed),
        Segment::arc(Point2::new(0.0, 0.0), t, flip(t), Sense::Forward),
        Segment::arc(flip(a1), flip(t), flip(j), Sense::Reversed),
        Segment::line(flip(j), Point2::new(60.0, -j.y)),
        Segment::line(Point2::new(60.0, -j.y), Point2::new(60.0, j.y)),
        Segment::line(Point2::new(60.0, j.y), j),
    ];
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let arm = made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(2.0)), &doc)
        .unwrap()
        .body;
    let disc = with_cx(|cx| scx_make::cylinder(&Frame::WORLD, mm(42.0), mm(5.0), cx))
        .unwrap()
        .body;
    let b = with_cx(|cx| boolean(&arm, &disc, BooleanOp::Union, cx))
        .unwrap()
        .body;
    // the arc's middle and the wall's
    let (ja, ta) = (
        fmath::atan2(j.y - a1.y, j.x - a1.x),
        fmath::atan2(t.y - a1.y, t.x - a1.x),
    );
    let (s, c) = fmath::sin_cos(0.5 * (ja + ta));
    let on_arc = Point2::new(a1.x + 10.0 * c, a1.y + 10.0 * s);
    let edges = vec![
        edge_at(&b, on_arc, 2.0),
        edge_at(&b, Point2::new(0.5 * (j.x + 60.0), j.y), 2.0),
    ];
    (b, edges)
}

fn round(theta: f64) -> Brep {
    let (b, edges) = body(theta);
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(0.6)),
        section: Section::Circle,
    };
    with_cx(|cx| blend(&b, &[ask], cx))
        .unwrap_or_else(|e| panic!("theta {theta}: {e:?}"))
        .done
        .body
}

/// The certified crossing of the round and the cylinder: its edge, its parameter at `T` (the
/// end nearer the knee) and its middle.
fn crossing(b: &Brep) -> (EdgeId, f64, f64) {
    let (_, t) = centre(1e-4);
    b.edges()
        .find_map(|e| {
            let r = e.accuracy()?;
            let Basis::Certified(c) = &r.basis else {
                return None;
            };
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return None;
            };
            (c.claim == Claim::CurveToIntersection).then(|| {
                let near = |s: f64| {
                    let p = curve.point(s);
                    fmath::hypot(p.x - t.x, p.y - t.y)
                };
                let end = if near(interval.min()) < near(interval.max()) {
                    interval.min()
                } else {
                    interval.max()
                };
                (e.id(), end, interval.mid())
            })
        })
        .expect("a certified crossing edge")
}

/// The case file's closed form at `theta = 1e-4` (`expected.volume_mm3`, rel 1e-7).
const AT_1E_4: f64 = 30_342.424_125_792;

#[test]
fn a_round_missing_tangency_by_1e_4_rad_passes_its_knee_proved() {
    let got = round(1e-4);
    let v = vol(&got);
    assert!(
        (v - AT_1E_4).abs() < 1e-7 * AT_1E_4,
        "the volume {v}, not {AT_1E_4}"
    );
    let f = full(&got);
    assert!(radius_findings(&f).is_empty(), "{:?}", f.list);
    only_polyline_kinks(&got, &f);
    // the crossing built here is a polyline, so its readings never come near the knee; the
    // knee itself is proved at the crossing's end on `T` (the recorded case's cubic crossing
    // reads it, and the rig passes it over there): a reading of the knee's own radius agrees
    let (edge, end, _) = crossing(&got);
    let r = scx_check::true_knee(got.edge(edge).unwrap(), end, 0.6e-4).expect("a true knee");
    assert!((r - 0.6e-4).abs() < 1e-3 * 0.6e-4, "{r}");
    for k in &f.knees {
        assert!((k.radius - 0.6e-4).abs() < 0.6e-4 * 0.25, "{k:?}");
    }
}

#[test]
fn a_round_missing_tangency_by_3e_3_rad_has_no_knee_to_pass_over() {
    let got = round(3e-3);
    let f = full(&got);
    assert!(radius_findings(&f).is_empty(), "{:?}", f.list);
    only_polyline_kinks(&got, &f);
    assert!(f.knees.is_empty(), "{:?}", f.knees);
}

#[test]
fn a_round_ending_at_exact_tangency_has_no_knee_to_pass_over() {
    let f = full(&round(0.0));
    assert!(f.list.is_empty(), "{:?}", f.list);
    assert!(f.knees.is_empty(), "{:?}", f.knees);
}

/// The negative: on the same certified crossing at `1e-4`, the knee's own reading taken where
/// the true crossing is wide (the edge's middle) is no knee; and a fit's kink pressed into the
/// middle within the edge's certified accuracy still fails there, with no knee recorded.
#[test]
fn a_knee_sized_reading_where_the_crossing_is_wide_still_fails() {
    let got = round(1e-4);
    let (id, end, _) = crossing(&got);
    let (_, curve, mid, acc) = got
        .edges()
        .find_map(|e| {
            let r = e.accuracy()?;
            let Basis::Certified(c) = &r.basis else {
                return None;
            };
            let EdgeShape::Curve {
                curve: Curve::Nurbs(n),
                interval,
            } = e.shape()
            else {
                return None;
            };
            (c.claim == Claim::CurveToIntersection).then(|| {
                (
                    e.id(),
                    Arc::clone(n),
                    interval.mid(),
                    r.acc.reveal_length().mm(),
                )
            })
        })
        .expect("a certified crossing edge");
    let edge = got.edge(id).unwrap();
    assert!(scx_check::true_knee(edge, end, 0.6e-4).is_some());
    assert_eq!(scx_check::true_knee(edge, mid, 0.6e-4), None);
    // a short span about the middle: knots at mid -+ d, each held to the degree
    let d = 1.0e-5;
    let p = curve.degree();
    let mut k = (*curve).clone();
    for u in [mid - d, mid, mid + d] {
        k = k.insert_knot(u, p).unwrap();
    }
    // the control point at `mid`, pushed square to the curve by half the accuracy
    let [_, d1] = k.derivs::<2>(mid, scx_nurbs::Approach::Above).unwrap();
    let tangent = Vec3::new(d1[0], d1[1], d1[2]);
    let side = tangent.cross(Vec3::Z);
    let side = side / side.length() * (0.5 * acc);
    let at = k.point(mid, scx_nurbs::Approach::Above).unwrap();
    let mut pts = k.points().to_vec();
    let i = pts
        .iter()
        .enumerate()
        .min_by(|a, b| {
            let da = (0..3)
                .map(|j| {
                    let x = a.1[j] - at[j];
                    x * x
                })
                .sum::<f64>();
            let db = (0..3)
                .map(|j| {
                    let x = b.1[j] - at[j];
                    x * x
                })
                .sum::<f64>();
            da.total_cmp(&db)
        })
        .unwrap()
        .0;
    pts[i] = [pts[i][0] + side.x, pts[i][1] + side.y, pts[i][2] + side.z];
    let kinked = NurbsCurve::new(
        KnotVector::new(p, k.knots().to_vec()).unwrap(),
        pts,
        k.weights().map(<[f64]>::to_vec),
    )
    .unwrap();
    let mut draft = got.edit();
    let g = draft.edge_mut(id).unwrap();
    let EdgeShape::Curve { curve: c, .. } = &mut g.shape else {
        panic!("a curve edge");
    };
    *c = Curve::Nurbs(Arc::new(kinked));
    let doc = Document::with_resolution(got.resolution());
    let bent = draft.finish(&doc).map_err(|u| u.cause).unwrap().0;
    let f = full(&bent);
    assert!(
        f.list.iter().any(|x| matches!(
            x,
            Finding::CurveShape { edge, at, .. } if *edge == id && (at - mid).abs() <= 2.0 * d
        )),
        "{:?}",
        f.list
    );
    assert!(
        f.knees
            .iter()
            .all(|k| k.edge != id || (k.at - mid).abs() > 2.0 * d),
        "{:?}",
        f.knees
    );
}
