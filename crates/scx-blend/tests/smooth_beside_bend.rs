// Written for solidcorex. Apache-2.0.
//! Smooth rounds ([`Section::Smooth`]) beside a face that bends across them (issue #3382): their
//! sections stay between the two faces, or the size is refused by name.
//!
//! The part is a round bar of radius 12 cut flat along it, 6 from its axis, and the round runs along a
//! long edge of the flat. Every section is the same plane curve, so what a round takes off is its
//! height times the area between the flat, the circle and the section.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_blend::{
    BlendAsk, Blended, Chain, InsertError, PlanError, Size, SizeError, TraceError, blend, trace,
};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::hypot;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::blend::{Fullness, Section, SectionMemo, SmoothOrder, StationCache};
use scx_testkit::bodies::made;

const TALL: f64 = 14.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn smooth(order: SmoothOrder, fullness: Fullness) -> Section {
    Section::Smooth { order, fullness }
}

/// The bar cut flat at x = 6: the larger part of it, whose edges are 120 degrees, or the smaller, of
/// 60.
fn bar(larger: bool) -> Brep {
    let doc = Document::default();
    let bar = made::cylinder(&Frame::WORLD, mm(12.0), mm(TALL), &doc)
        .unwrap()
        .body;
    let from = if larger { -20.0 } else { 6.0 };
    let corner = Frame::new(Point3::new(from, -20.0, -1.0), Vec3::Z, Vec3::X).unwrap();
    let keep = made::block(&corner, [26.0, 40.0, 20.0].map(mm), &doc)
        .unwrap()
        .body;
    boolean(
        &bar,
        &keep,
        BooleanOp::Intersect,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

/// The long edge of the flat at y > 0.
fn long_edge(body: &Brep) -> EdgeId {
    let q = Point3::new(6.0, 108.0_f64.sqrt(), 0.5 * TALL);
    let mut on = body.edges().filter(|e| match e.shape() {
        EdgeShape::Curve { curve, interval } => (curve.point(interval.mid()) - q).length() < 1e-6,
        EdgeShape::Collapsed => false,
    });
    let e = on.next().expect("the edge");
    assert!(on.next().is_none());
    e.id()
}

fn round(body: &Brep, radius: f64, section: Section) -> Result<Blended, InsertError> {
    let ask = BlendAsk {
        edges: vec![long_edge(body)],
        size: Size::Radius(mm(radius)),
        section,
    };
    blend(body, &[ask], &mut PlainCx::new().cx(&Document::default()))
}

/// What the round is refused with, from the blend and from a trace on its own.
fn refusals(body: &Brep, radius: f64, section: Section) -> [SizeError; 2] {
    let blended = match round(body, radius, section).map(|b| volume_of(&b.done.body)) {
        Err(InsertError::Plan(PlanError::Read {
            cause: TraceError::Size { cause, .. },
            ..
        })) => cause,
        other => panic!("{radius} {section}: {other:?}"),
    };
    let chain = Chain::new(body, &[long_edge(body)]).unwrap();
    let (tol, mut budget) = (body.resolution().approx(), Budget::unlimited());
    let size = Size::Radius(mm(radius));
    let traced = match trace(body, &chain, &size, section, tol, &mut budget, &Stop::new()) {
        Err(TraceError::Size { cause, .. }) => cause,
        other => panic!("{radius} {section}: {:?}", other.map(|t| t.runs().len())),
    };
    [blended, traced]
}

fn volume_of(body: &Brep) -> f64 {
    let share = RelAccuracy::new(1e-9).unwrap();
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    volume(body, share, &mut scratch, &mut budget, &Stop::new())
        .unwrap()
        .value
}
/// A size whose section would pass out through a face is refused by name, with how far it would, by a
/// blend and by a trace on its own. How far is the most the plane curve worked out apart from this
/// code stands past the circle; the places read on a section miss at most a tenth of it.
#[test]
fn a_section_that_leaves_the_part_is_refused_by_name() {
    let body = bar(true);
    for (order, fullness, radius, want) in [
        (SmoothOrder::G3, Fullness::Unimodal, 1.5, 1.31e-4),
        (SmoothOrder::G3, Fullness::Unimodal, 3.0, 6.64e-3),
    ] {
        for got in refusals(&body, radius, smooth(order, fullness)) {
            let SizeError::SectionLeavesFace { by, .. } = got else {
                panic!("{got:?}");
            };
            assert_eq!(got.name(), "size_section_leaves_face");
            assert!((by / want - 1.0).abs() < 0.1, "{radius}: {by} for {want}");
        }
    }
}

/// The second-order sections stay inside, on the wall bent towards the ball and with the
/// flat's edge open or sharp. The areas they take off were worked out apart from this code: the feet's
/// jets by differences of the ball's place in the plane, the area by summing the curve's points.
#[test]
fn second_order_sections_stay_between_the_faces() {
    let on = |f| smooth(SmoothOrder::G2, f);
    for (larger, radius, [equal_area, unimodal]) in [
        (true, 1.5, [0.139_432, 0.040_105]),
        (true, 3.0, [0.673_625, 0.249_867]),
        (true, 4.5, [2.018_903, 1.190_420]),
        (false, 1.0, [0.874_461, 0.628_021]),
        (false, 1.5, [2.311_572, 1.758_934]),
        (false, 2.0, [5.071_827, 4.150_463]),
    ] {
        let body = bar(larger);
        let before = volume_of(&body);
        for (fullness, area) in [
            (Fullness::EqualArea, equal_area),
            (Fullness::Unimodal, unimodal),
        ] {
            let made = round(&body, radius, on(fullness))
                .unwrap_or_else(|e| panic!("{larger} {radius} {fullness:?}: {e}"));
            let off = before - volume_of(&made.done.body);
            let want = TALL * area;
            assert!(
                (off - want).abs() < 2e-3 + 1e-4 * want,
                "{larger} {radius} {fullness:?}: {off} for {want}"
            );
        }
    }
}

/// At both feet the section has the face's own curvature: how far it stands off the face goes with the
/// cube of the way from the foot, so half the way is an eighth of it (a quarter if only the tangents
/// met).
#[test]
fn a_section_meets_both_faces_with_their_curvature() {
    let body = bar(true);
    let chain = Chain::new(&body, &[long_edge(&body)]).unwrap();
    let (tol, stop) = (body.resolution().approx(), Stop::new());
    for fullness in [Fullness::EqualArea, Fullness::Unimodal] {
        for radius in [1.5, 3.0, 4.5] {
            let (on, size) = (smooth(SmoothOrder::G2, fullness), Size::Radius(mm(radius)));
            let mut budget = Budget::unlimited();
            let traced = trace(&body, &chain, &size, on, tol, &mut budget, &stop).unwrap();
            let run = &traced.runs()[0];
            let [[a, b], _] = run.rails();
            let station = run
                .blend()
                .station_in(0.5 * (a + b), &mut StationCache::new())
                .unwrap();
            let section = run
                .blend()
                .section_at(&station, &mut SectionMemo::new())
                .unwrap();
            // off the flat and off the circle, whichever the end is on
            let off = |u: f64| {
                let [x, y, _] = section.curve().point(u, Approach::Above).unwrap();
                (6.0 - x).abs().min((12.0 - hypot(x, y)).abs())
            };
            for at in [|h: f64| h, |h: f64| 1.0 - h] {
                assert!(off(at(0.0)) < 1e-12);
                let ratio = off(at(1.0 / 128.0)) / off(at(1.0 / 64.0));
                assert!(
                    (0.08..0.17).contains(&ratio),
                    "{fullness:?} {radius}: {ratio}"
                );
            }
        }
    }
}

/// A round of equal area more than 5 % off the circle's area is refused by name, where a wall bends
/// towards the ball: how far off was worked out apart from this code, in the plane. The unimodal round
/// of the same size promises no area and builds, and so does one beside a wall that bends away, off by
/// more (10 % at 5 there).
#[test]
fn an_area_far_off_the_circles_is_refused_by_name() {
    let equal_area = smooth(SmoothOrder::G2, Fullness::EqualArea);
    for (larger, radius, want) in [
        (true, 5.0, 0.0943),
        (true, 6.0, 0.2916),
        (false, 2.4, 0.0776),
    ] {
        for got in refusals(&bar(larger), radius, equal_area) {
            let SizeError::AreaNotEqual { more, .. } = got else {
                panic!("{got:?}");
            };
            assert_eq!(got.name(), "size_area_not_equal");
            assert!((more - want).abs() < 2e-3, "{radius}: {more} for {want}");
        }
    }
    let unimodal = smooth(SmoothOrder::G2, Fullness::Unimodal);
    let body = bar(true);
    let off = volume_of(&body) - volume_of(&round(&body, 6.0, unimodal).unwrap().done.body);
    let want = TALL * 6.135_157;
    assert!((off - want).abs() < 1e-4 * want, "{off} for {want}");
    // the bar standing on a flat wall
    let doc = Document::default();
    let whole = made::cylinder(&Frame::WORLD, mm(12.0), mm(TALL), &doc)
        .unwrap()
        .body;
    let corner = Frame::new(Point3::new(6.0, -20.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let wall = made::block(&corner, [10.0, 40.0, TALL].map(mm), &doc)
        .unwrap()
        .body;
    let foot = boolean(
        &wall,
        &whole,
        BooleanOp::Union,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    round(&foot, 5.0, equal_area).unwrap();
}
