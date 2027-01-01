// Written for solidcorex. Apache-2.0.
//! The pin's kernel loft cases whose sections are too large to pair exactly (TP-kernel-d,
//! 81 §49), judged against closed forms: lofts between two congruent sections one above the
//! other are prisms.
//!
//! - two regular 5000-gons of circumradius 10 ten apart: the prism of the polygon's area,
//!   `n / 2 r^2 sin (2 pi / n)`;
//! - a unit square at radius 2 to 3 revolved a quarter turn from three starts, drawn either
//!   way round: every shell faces outward and the volume is Pappus's, area x centroid radius x
//!   sweep (the pin's `revolve_sheet` walls-face-out cases, as the solid they bound);
//! - two strips 40 x 0.001 cut at 100 points each, the cuts of one a thirty-segment shift from the
//!   other's: the 40 x 0.001 x 10 prism, however the cuts pair.
#![allow(
    clippy::disallowed_methods, // test fixtures' closed forms; the tested paths use fmath
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::TAU;
use scx_brep::op::PlainCx;

use scx_brep::Document;
use scx_brep::op::Scratch;
use scx_make::loft::{Loft, LoftRules, Section, loft};
use scx_make::{Turn, revolve};
use scx_mass::{MassSpec, RelAccuracy, mass, outward};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;

fn level(z: f64) -> Frame {
    Frame::new(
        Point3::new(0.0, 0.0, z),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn polygon(pts: &[Point2]) -> Vec<Segment> {
    (0..pts.len())
        .map(|i| Segment::line(pts[i], pts[(i + 1) % pts.len()]))
        .collect()
}

fn volume_of(sections: &[Section], rule: LoftRules) -> f64 {
    let made = loft(
        sections,
        &Loft::new(rule),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap();
    let spec = MassSpec::new(RelAccuracy::new(1e-10).unwrap()).with_about(Point3::ORIGIN);
    mass(
        &made.body,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .volume
}

#[test]
fn two_5000_gons_ten_apart_loft_to_their_prism() {
    let n = 5000;
    let gon = |r: f64| -> Vec<Segment> {
        let pts: Vec<Point2> = (0..n)
            .map(|k| {
                let a = f64::from(k) * TAU / f64::from(n);
                Point2::new(r * a.cos(), r * a.sin())
            })
            .collect();
        polygon(&pts)
    };
    let sections = [
        Section::new(level(0.0), gon(10.0)),
        Section::new(level(10.0), gon(10.0)),
    ];
    // Its vertices are 7.9e-6 off the lines past them, within the resolution, and corners still.
    let got = volume_of(&sections, LoftRules::as_saved().with_whole_curves(true));
    let area = f64::from(n) / 2.0 * 100.0 * (TAU / f64::from(n)).sin();
    assert!(
        (got - area * 10.0).abs() <= 1e-9 * area * 10.0,
        "{got} vs {}",
        area * 10.0
    );
}

#[test]
fn two_strips_cut_a_hundred_times_at_different_places_loft_to_their_prism() {
    // A strip 40 x 0.001: along the bottom, the top, the 100 cuts on the bottom edge at
    // `cuts` (of 8100 equal steps), the other edges whole.
    let strip = |cuts: &[usize]| -> Vec<Segment> {
        let at = |k: usize| Point2::new(k as f64 * 40.0 / 8100.0, 0.0);
        let mut pts = vec![at(0)];
        pts.extend(cuts.iter().map(|&k| at(k)));
        pts.push(Point2::new(40.0, 0.0));
        pts.push(Point2::new(40.0, 0.001));
        pts.push(Point2::new(0.0, 0.001));
        polygon(&pts)
    };
    let left: Vec<usize> = (0..100).map(|i| 50 + 80 * i).collect();
    let right: Vec<usize> = left.iter().map(|k| k + 30).collect();
    let sections = [
        Section::new(level(0.0), strip(&left)),
        Section::new(level(10.0), strip(&right)),
    ];
    for rule in [
        LoftRules::as_saved().with_whole_curves(true),
        LoftRules::as_saved(),
    ] {
        let got = volume_of(&sections, rule);
        let want = 40.0 * 0.001 * 10.0;
        assert!((got - want).abs() <= 1e-9 * want, "{got} vs {want}");
    }
}

#[test]
fn a_square_revolved_a_quarter_turn_from_any_start_faces_outward_with_pappus_volume() {
    use core::f64::consts::FRAC_PI_2;
    let square = [
        Point2::new(2.0, 0.0),
        Point2::new(3.0, 0.0),
        Point2::new(3.0, 1.0),
        Point2::new(2.0, 1.0),
    ];
    let backwards: Vec<Point2> = square.iter().rev().copied().collect();
    for outline in [&square[..], &backwards[..]] {
        for from in [0.0, -FRAC_PI_2 / 2.0, -FRAC_PI_2] {
            let region = scx_planar::Region::new(
                polygon(outline),
                Vec::new(),
                Document::default().resolution(),
            )
            .unwrap();
            let turn = Turn::Partial {
                from,
                to: from + FRAC_PI_2,
            };
            let body = revolve(
                &region,
                &level(0.0),
                turn,
                &mut PlainCx::new().cx(&Document::default()),
            )
            .unwrap()
            .body;
            outward(
                &body,
                &mut Scratch::new(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap_or_else(|e| panic!("from {from}: {e:?}"));
            let spec = MassSpec::new(RelAccuracy::new(1e-10).unwrap()).with_about(Point3::ORIGIN);
            let m = mass(
                &body,
                &spec,
                &mut Scratch::new(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
            let want = 2.5 * FRAC_PI_2;
            assert!(
                (m.volume - want).abs() <= 1e-9 * want,
                "from {from}: {} vs {want}",
                m.volume
            );
        }
    }
}
