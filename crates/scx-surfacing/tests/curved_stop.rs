// Written for solidcorex. Apache-2.0.
//! Two open cylinders at right angles, with a 10 mm gap at the middle (#2701).
#![allow(clippy::unwrap_used, clippy::panic)]

use scx_boolean::stop::{Reach, Start, Stop as Cut, stop_at_bodies};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope, check};
use scx_local::{Continuation, Measure, extend_sheet_to_cut};
use scx_make::{Span, extrude_sheet};
use scx_mass::{RelAccuracy, area};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Polycurve, Segment};
use scx_surfacing::law::{LawError, LawRefusal, law_up_to_body};

const R: f64 = 40.0;

fn wall(frame: Frame, half_angle: f64, lo: f64, hi: f64) -> Brep {
    let doc = Document::default();
    let x = R * fmath::cos(half_angle);
    let y = R * fmath::sin(half_angle);
    let arc = Segment::Arc {
        centre: Point2::new(0.0, 0.0),
        start: Point2::new(x, -y),
        end: Point2::new(x, y),
        sense: Sense::Forward,
    };
    let profile = Polycurve::new(vec![arc], doc.resolution()).unwrap();
    let span = Span::new(Length::from_mm(lo), Length::from_mm(hi));
    extrude_sheet(&profile, &frame, span, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

fn target(start: f64, y: f64) -> Brep {
    let frame = Frame::new(
        Point3::new(0.0, y, 50.0),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, -1.0),
    )
    .unwrap();
    wall(frame, 1.0, start, 55.0)
}

fn source(lean: f64) -> (Frame, Brep) {
    let frame = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, lean, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    (frame, wall(frame, 0.5, -20.0, 0.0))
}

fn rim(body: &Brep, middle: Point3) -> EdgeId {
    body.edges()
        .map(scx_brep::Edge::id)
        .find(|&e| scx_bodyq::edge_middle(body, e).is_some_and(|p| p.distance(middle) < 1e-9))
        .unwrap()
}

/// For a natural extension, in source coordinates (x,y,h) the target axis is at
/// y = -50 sin(a), h = 50 cos(a), where tan(a) is the lean. At y = R sin(t)
/// take the first root
/// h(t) = 50 cos(a) - sqrt(R² - (R sin(t) + 50 sin(a))²).
/// The area including the old sheet is R times the integral of 20 + h(t) from -0.5 to 0.5.
/// Upright this gives 2800 - 3200 sin(0.5). For 1 in 20, independent quadrature of
/// that scalar integral gives 1266.9173426449684 mm².
fn check_stop(body: &Brep, frame: Frame, slope: f64, expected: f64) {
    let doc = Document::default();
    let report = check(body, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    assert_eq!(report.class, Class::Sheet);
    assert!(
        report.list.is_empty() && report.undecided.is_empty(),
        "{report:?}"
    );
    let got = area(
        body,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    assert!(
        (got - expected).abs() < 1e-9 * expected,
        "{got} vs {expected}"
    );

    // Check the whole angular span from the vertices and sample the curves
    // against both surface equations. A narrower target extends to the same
    // intersection as the full patch (25 <= x <= 55, angle within one radian).
    let mut low = f64::INFINITY;
    let mut high = f64::NEG_INFINITY;
    let mut sweep = 0.0;
    let tol = doc.resolution().zone().mm();
    for edge in body.edges().filter(|e| {
        e.fins().len() == 1
            && e.ends()
                .into_iter()
                .all(|v| frame.to_local(body.vertex(v).unwrap().point()).z > tol)
    }) {
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            panic!("collapsed rim")
        };
        let [a, b] = edge.ends().map(|v| {
            let q = frame.to_local(body.vertex(v).unwrap().point());
            fmath::atan2(q.y, q.x)
        });
        low = low.min(a).min(b);
        high = high.max(a).max(b);
        sweep += (a - b).abs();
        for i in 0..=32 {
            let t = interval.min() + (interval.max() - interval.min()) * f64::from(i) / 32.0;
            let p = curve.point(t);
            let q = frame.to_local(p);
            assert!(
                (fmath::hypot(q.x, q.y) - (R + slope * q.z)).abs() < tol,
                "{q:?}"
            );
            assert!((fmath::hypot(p.y, p.z - 50.0) - R).abs() < tol, "{p:?}");
            assert!(
                p.z < 50.0 && p.y.abs() <= R * fmath::sin(1.0) && (25.0..=55.0).contains(&p.x),
                "{p:?}"
            );
        }
    }
    assert!(R * (sweep - 1.0).abs() < tol, "sweep {sweep}");
    let end = 0.5;
    assert!(
        R * (low + end).abs() < tol && R * (high - end).abs() < tol,
        "{low}..{high}"
    );
}

#[test]
fn the_natural_rim_stops_on_the_near_side_of_the_crossing_cylinder() {
    let doc = Document::default();
    for (lean, expected) in [
        (0.0, 2800.0 - 3200.0 * fmath::sin(0.5)),
        (1.0 / 20.0, 1_266.917_342_644_968_4),
    ] {
        let (frame, sheet) = source(lean);
        let edge = rim(&sheet, Point3::new(R, 0.0, 0.0));
        let other = target(25.0, 0.0);
        let grown = extend_sheet_to_cut(
            &sheet,
            &[edge],
            Length::from_mm(25.0),
            Continuation::Natural,
            Measure::AtMiddle,
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body;
        let bottom = rim(&grown, frame.to_world(Point3::new(R, 0.0, -20.0)));
        let stopped = stop_at_bodies(
            &grown,
            Start {
                edges: &[bottom],
                along: frame.z().as_vec(),
            },
            Reach::Extension { original: &sheet },
            &[&other],
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap();
        let Cut::Stopped(cut) = stopped else {
            panic!("missed the other cylinder")
        };
        check_stop(&cut.body, frame, 0.0, expected);

        // At x >= 38 the face only covers the middle. The stop must then use
        // its supporting cylinder across the width, the path that can report RunsPast.
        for stop in [&other, &target(38.0, 0.0)] {
            let out =
                law_up_to_body(&sheet, &[edge], 0.0, stop, &mut PlainCx::new().cx(&doc)).unwrap();
            check_stop(&out.body, frame, 0.0, expected);
        }
    }
}

/// Lean the rulings instead of the axis. At height h their radius is R + h/20.
/// For each t take the smaller root of (R + h/20)² sin²(t) + (h - 50)² = R².
/// The new area is the integral of sqrt(1 + 1/400) (R h + h²/40) over the
/// same radian, 472.1707063314912 mm², added to the original 800 mm².
#[test]
fn the_strip_itself_can_lean_one_in_twenty() {
    let (frame, sheet) = source(0.0);
    let edge = rim(&sheet, Point3::new(R, 0.0, 0.0));
    let slope = 1.0 / 20.0;
    let out = law_up_to_body(
        &sheet,
        &[edge],
        fmath::atan(slope),
        &target(25.0, 0.0),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap();
    check_stop(&out.body, frame, slope, 800.0 + 472.170_706_331_491_2);
}

#[test]
fn the_supporting_cylinder_must_reach_the_whole_rim() {
    // At the right end y > 19 and increases along the ruling. Even the whole
    // target cylinder only reaches y = -25 + 40 = 15.
    let (_, sheet) = source(1.0 / 20.0);
    let edge = rim(&sheet, Point3::new(R, 0.0, 0.0));
    let out = law_up_to_body(
        &sheet,
        &[edge],
        0.0,
        &target(25.0, -25.0),
        &mut PlainCx::new().cx(&Document::default()),
    );
    assert!(
        matches!(out, Err(LawError::Refused(LawRefusal::RunsPast))),
        "{:?}",
        out.err()
    );
}
