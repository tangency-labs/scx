// Written for solidcorex. Apache-2.0.
//! A loft through circles whose radius changes sharply over its first millimetre stays between
//! its end planes (the pin's `skin_parallel_sections` tests of solidcore#27281, from
//! SolidCraft#27243).
//!
//! The sections are circles about the z axis on parallel planes. At plane-distance parameters
//! the wall's radius is the polynomial through the sections' radii at their heights and its
//! height is linear, so the wall is the surface of revolution of that polynomial: the body lies
//! between the first and last planes and its volume is pi times the integral of the radius
//! squared. A chord-length wall leaves the first plane, sending the wall below its cap.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use scx_brep::Document;
use scx_brep::op::PlainCx;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_check::{Scope, check};
use scx_make::loft::{Loft, LoftRules, Section, loft};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;

use core::f64::consts::PI;

/// The four circular sections of SolidCraft#27243: at plane-distance parameters the cubic radius
/// is 30 + 5/4 (z-1)(z-2)(z-4); pi times its square integrated over [0, 4] is 67840 pi / 21.
#[test]
fn a_circular_loft_that_widens_at_its_base_stays_above_its_first_section() {
    check_circular_slab(
        &[(0.0, 20.0), (1.0, 30.0), (2.0, 30.0), (4.0, 30.0)],
        67840.0 * PI / 21.0,
    );
}

/// Three of the issue's sections: the radius is 20 + 29z/2 - 9z^2/2, its squared integral over
/// [0, 2] is 24724/15.
#[test]
fn a_three_circle_loft_stays_above_its_first_section() {
    check_circular_slab(
        &[(0.0, 20.0), (1.0, 30.0), (2.0, 31.0)],
        24724.0 * PI / 15.0,
    );
}

fn check_circular_slab(sections: &[(f64, f64)], expected: f64) {
    let doc = Document::default();
    let (top, _) = *sections.last().unwrap();
    let sections: Vec<Section> = sections
        .iter()
        .map(|&(z, r)| {
            let at = Frame::new(
                Point3::new(0.0, 0.0, z),
                Vec3::new(0.0, 0.0, 1.0),
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap();
            Section::new(
                at,
                vec![Segment::circle(Point2::new(0.0, 0.0), r, Sense::Forward)],
            )
        })
        .collect();
    let m = loft(
        &sections,
        &Loft::new(LoftRules::as_saved()),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap();
    let body = m.body;
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let found = check(&body, &mut cx, Scope::Import).unwrap();
    assert!(found.is_clean(), "{found:?}");
    let measured = volume(
        &body,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    // Every point of the wall lies between the end planes: its certified Bézier hulls do,
    // within the rounding floor for parts tens of millimetres across.
    let height_rounding = 1e-10;
    let wall = body.face(m.faces.walls[0]).unwrap();
    assert_eq!(m.faces.walls.len(), 1);
    let patches = wall.surface().bezier_patches().unwrap();
    let (mut low, mut high) = (f64::INFINITY, f64::NEG_INFINITY);
    for p in &patches {
        for [_, _, z] in p.hull().unwrap().points() {
            (low, high) = (low.min(z.lo), high.max(z.hi));
        }
    }
    assert!(
        low >= -height_rounding && high <= top + height_rounding,
        "z from {low} to {high}, volume {measured} mm^3"
    );
    // The wall is the revolution of the polynomial radius: its volume to the integral's accuracy.
    assert!(
        (measured - expected).abs() <= 1e-8 * expected,
        "{measured} vs {expected}"
    );
    assert_eq!(body.faces().len(), 3, "one wall and two caps");
    assert_eq!(body.edges().len(), 3, "two rims and one seam");
}
