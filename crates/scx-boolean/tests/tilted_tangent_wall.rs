// Written for solidcorex. Apache-2.0.
//! A block less a cylinder leaning a hair along its side (PF7222, the pin's #34291): the wall
//! left between the two thins to nothing, or to less than the resolution, along a strip.
//!
//! The block is `[0, 31] x [0, 29] x [0, 10]`, the cylinder's radius 25 and its axis through
//! (18.5, 4, -1), leaning `t` toward the side y = 29: it touches that side's plane at z = -1
//! and passes it by up to `11 t` at the block's top. What is left is a horn either side. From
//! `t = 1e-10` to `5e-7` the wall between the horns is under the resolution where it is there
//! at all: it is gone, and the build says so. The volume is the slices' closed form, summed
//! over the height; nothing is read from the pin.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
// The operands' geometry and the closed forms the test checks against, not code under test.
#![allow(clippy::disallowed_methods)]

use scx_boolean::{BooleanError, BooleanOp, NoItems, boolean};
use scx_brep::Document;
use scx_brep::op::{Done, PlainCx, WarningKind};
use scx_check::{Scope, check};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{Region, Segment, Span, cylinder, extrude};

const R: f64 = 25.0;

/// The resolution.
const ZONE: f64 = 1e-5;
/// Far from the origin.
const AWAY: Point3 = Point3::new(1000.0, -2000.0, 500.0);

/// The area left at the height `z`: under y = 29 and past the cylinder's ellipse there, the
/// cylinder standing `gap` short of the side at z = -1.
fn slice(z: f64, t: f64, gap: f64) -> f64 {
    let (sin, cos) = t.sin_cos();
    let (b, h) = (R / cos, 25.0 + gap - (z + 1.0) * (sin / cos));
    let under = |u: f64| 0.5 * (u * (R * R - u * u).sqrt() + R * R * (u / R).asin());
    let post = |u0: f64, u1: f64| h * (u1 - u0) - (b / R) * (under(u1) - under(u0));
    if h >= b {
        return post(-18.5, 12.5);
    }
    let gone = R * (1.0 - (h / b) * (h / b)).sqrt();
    post(-18.5, -gone) + post(gone, 12.5)
}

/// The volume left, Simpson over 200 steps of the height.
fn left(t: f64, gap: f64) -> f64 {
    let sum: f64 = (0..=200)
        .map(|i| {
            let w = match i {
                0 | 200 => 1.0,
                _ if i % 2 == 1 => 4.0,
                _ => 2.0,
            };
            w * slice(f64::from(i) / 20.0, t, gap)
        })
        .sum();
    sum / 60.0
}

/// The block less the cylinder leaning `t`, `gap` short of the side at z = -1, the block's
/// corner at `at`.
fn cut(t: f64, gap: f64, at: Point3) -> Result<Done<NoItems>, BooleanError> {
    cut_by(R, t, gap, at)
}

/// [`cut`] by a cylinder of radius `r`.
fn cut_by(r: f64, t: f64, gap: f64, at: Point3) -> Result<Done<NoItems>, BooleanError> {
    let doc = Document::default();
    let corner = |x: f64, y: f64| Point2::new(x, y);
    let sides = vec![
        Segment::line(corner(0.0, 0.0), corner(31.0, 0.0)),
        Segment::line(corner(31.0, 0.0), corner(31.0, 29.0)),
        Segment::line(corner(31.0, 29.0), corner(0.0, 29.0)),
        Segment::line(corner(0.0, 29.0), corner(0.0, 0.0)),
    ];
    let block = extrude(
        &Region::new(sides, vec![], doc.resolution()).unwrap(),
        &Frame::new(at, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap(),
        Span::new(Length::from_mm(0.0), Length::from_mm(10.0)),
        &doc,
    )
    .unwrap()
    .body;
    let axis = Vec3::new(0.0, t.sin(), t.cos());
    let across = Vec3::new(1.0, 0.0, 0.0);
    let tool = cylinder(
        &Frame::new(at + Vec3::new(18.5, 29.0 - r - gap, -1.0), axis, across).unwrap(),
        Length::from_mm(r),
        Length::from_mm(12.0),
        &doc,
    )
    .unwrap()
    .body;
    boolean(
        &block,
        &tool,
        BooleanOp::Subtract,
        &mut PlainCx::new().cx(&doc),
    )
}

/// What is wrong with the cut at the lean `t`, the block's corner at `at`, if anything is.
fn fault(t: f64, at: Point3) -> Option<String> {
    let doc = Document::default();
    let made = match cut(t, 0.0, at) {
        Ok(made) => made,
        Err(e) => {
            return Some(format!("{t:e} at {at:?}: {e:?}"));
        }
    };
    let volume = scx_mass::volume(
        &made.body,
        RelAccuracy::new(1e-10).unwrap(),
        &mut scx_brep::op::Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    let gone = made
        .report
        .warnings
        .iter()
        .filter(|w| matches!(w.kind, WarningKind::FeatureRemoved { .. }))
        .count();
    let report = check(&made.body, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    let solids = made.body.regions().filter(|r| r.is_solid()).count();
    let named = t == 0.0 || t.abs() > 5e-7 || gone > 0;
    let right = (volume - left(t, 0.0)).abs() <= 1e-3
        && report.is_clean()
        && (t == 0.0 || solids == 2)
        && named;
    (!right).then(|| {
        format!(
            "{t:e} at {at:?}: volume {volume} for {}, clean {}, {solids} solids, {gone} named gone",
            left(t, 0.0),
            report.is_clean()
        )
    })
}

#[test]
fn a_block_less_a_cylinder_leaning_a_hair_along_its_side() {
    let wrong: Vec<String> = [
        0.0_f64, -1e-7, 1e-10, 1e-9, 1e-8, 3e-8, 4e-8, 5e-8, 7e-8, 1e-7, 2e-7, 5e-7, 1e-6, 2e-6,
        5e-6, 1e-5,
    ]
    .into_iter()
    .filter_map(|t| fault(t, Point3::ORIGIN))
    .collect();
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// 1000 mm out the strip's distance from the wall is under the zone by less than the
/// coordinates' rounding: read from the axis, it is still proved under it. The record is the
/// strip's: its area on the side, and that times the resolution, with the coordinates' rounding
/// the pair is read as one place within (PF7598): 7e-7 of it here.
#[test]
fn a_block_less_a_cylinder_leaning_a_hair_away_from_the_origin() {
    let wrong: Vec<String> = [1e-10_f64, 1e-8, 1e-7, 5e-7]
        .into_iter()
        .filter_map(|t| fault(t, AWAY))
        .collect();
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
    for t in [1e-10_f64, 1e-8, 1e-7, 5e-7] {
        let made = cut(t, 0.0, AWAY).unwrap();
        let [gone] = made.body.removed() else {
            panic!("{t:e}: {:?}", made.body.removed());
        };
        // the strip ends where the wall stands the zone off the side at its least lean, at the
        // block's bottom or, at most, at the hole's own
        let strip = |lean: f64| 20.0 * ((ZONE + lean) * (50.0 - ZONE - lean)).sqrt();
        assert!(
            gone.area >= strip(0.0) * (1.0 - 1e-6) && gone.area <= strip(t) * (1.0 + 1e-6),
            "{t:e}: area {} for {} to {}",
            gone.area,
            strip(0.0),
            strip(t)
        );
        assert!(
            gone.bound >= gone.area * ZONE && gone.bound <= gone.area * ZONE * (1.0 + 1e-6),
            "{t:e}: bound {:e} on {}",
            gone.bound,
            gone.area
        );
    }
}

/// A wall over the resolution stays, by a hair too: one solid, nothing removed or named, Full
/// clean, the closed form's volume.
#[test]
fn a_wall_just_over_the_resolution_stays() {
    let doc = Document::default();
    for at in [Point3::ORIGIN, AWAY] {
        for gap in [ZONE + 1e-10, ZONE + 1e-9, 1.1e-5, 2e-5] {
            let tag = format!("{gap:e} at {at:?}");
            let made = cut(0.0, gap, at).unwrap_or_else(|e| panic!("{tag}: {e:?}"));
            assert_eq!(
                made.body.regions().filter(|r| r.is_solid()).count(),
                1,
                "{tag}"
            );
            assert!(
                made.body.removed().is_empty(),
                "{tag}: {:?}",
                made.body.removed()
            );
            assert!(
                made.report.warnings.is_empty(),
                "{tag}: {:?}",
                made.report.warnings
            );
            let report = check(&made.body, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
            assert!(report.is_clean(), "{tag}: {:?}", report.list);
            let volume = scx_mass::volume(
                &made.body,
                RelAccuracy::new(1e-10).unwrap(),
                &mut scx_brep::op::Scratch::new(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .value;
            let want = left(0.0, gap);
            assert!(
                (volume - want).abs() <= 1e-3,
                "{tag}: volume {volume} for {want}"
            );
        }
    }
}

/// A wall exactly as thick as the resolution (at the origin, where the gap is the one written) is
/// one place with the side, as a thinner one is: it is gone, named and recorded, and the block is
/// in two, Full clean, at the closed form's volume.
///
/// Changed on purpose (row PF8251): this was refused by name; the pin builds such a wall away
/// (#37044).
#[test]
fn a_wall_exactly_as_thick_as_the_resolution_is_gone() {
    let made = cut(0.0, ZONE, Point3::ORIGIN).unwrap();
    let doc = Document::default();
    let report = check(&made.body, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    assert!(report.is_clean(), "{:?}", report.list);
    assert_eq!(made.body.regions().filter(|r| r.is_solid()).count(), 2);
    assert!(
        made.report
            .warnings
            .iter()
            .any(|w| matches!(w.kind, WarningKind::FeatureRemoved { .. })),
        "{:?}",
        made.report.warnings
    );
    let [gone] = made.body.removed() else {
        panic!("{:?}", made.body.removed());
    };
    // no thinner than the wall where it is thinnest, and no more than a rounding past it
    let thick = gone.bound / gone.area;
    assert!(
        gone.area > 0.0 && (thick / ZONE - 1.0).abs() < 1e-6,
        "{thick:e} on {}",
        gone.area
    );
    let volume = scx_mass::volume(
        &made.body,
        RelAccuracy::new(1e-10).unwrap(),
        &mut scx_brep::op::Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    let want = left(0.0, ZONE);
    assert!((volume - want).abs() <= 1e-3, "{volume} for {want}");
}
