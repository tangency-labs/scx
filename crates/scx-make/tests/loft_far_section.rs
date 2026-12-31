// Written for solidcorex. Apache-2.0.
//! A small section far from its sketch's origin lofts as it does at the origin (the pin's
//! `a_small_section_far_from_the_origin_matches_as_at_the_origin`, #30288).
//!
//! A loop's area and centre were summed about its plane's origin, where each term is the
//! distance squared (and cubed): far away their rounding swamps a small loop's area and moves
//! its centre, the point a circle's breaks are read from and the frame sections are paired in.
//! The case is the pin's: a 0.4 mm triangle lofted 1 mm up to a circle of radius 0.15, drawn at
//! the origin and then the same loops drawn 1 m to 10 km away in the same planes. Truth is the
//! loft at the origin moved by the offset: the same vertices to within the offset's own rounding.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_brep::Document;
use scx_brep::op::PlainCx;
use scx_make::loft::{Loft, LoftRules, Section, loft};
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;
use scx_testkit::bodies::check::{Tolerance, violations};

fn level(z: f64) -> Frame {
    Frame::new(
        Point3::new(0.0, 0.0, z),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

/// The pin's triangle, drawn about `o` in its plane.
fn triangle(o: (f64, f64)) -> Vec<Segment> {
    let p = [(-0.2, -0.06), (0.24, -0.1), (0.02, 0.2)].map(|(x, y)| Point2::new(o.0 + x, o.1 + y));
    (0..3)
        .map(|i| Segment::line(p[i], p[(i + 1) % 3]))
        .collect()
}

fn circle(o: (f64, f64)) -> Vec<Segment> {
    vec![Segment::circle(Point2::new(o.0, o.1), 0.15, Sense::Forward)]
}

/// The loft's vertices moved back by the offset `o`, in order.
fn lofted(o: (f64, f64)) -> Vec<Point3> {
    let sections = [
        Section::new(level(0.0), triangle(o)),
        Section::new(level(1.0), circle(o)),
    ];
    let made = loft(
        &sections,
        &Loft::new(LoftRules::as_saved()),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap_or_else(|e| panic!("{o:?}: refused {e:?}"));
    let bad = violations(&made.body.edit(), Tolerance::default());
    assert!(bad.is_empty(), "{o:?}: {bad:?}");
    let back = Vec3::new(o.0, o.1, 0.0);
    let mut v: Vec<Point3> = made.body.vertices().map(|v| v.point() - back).collect();
    v.sort_by(|a, b| {
        (a.z, a.x, a.y)
            .partial_cmp(&(b.z, b.x, b.y))
            .unwrap_or(core::cmp::Ordering::Equal)
    });
    v
}

#[test]
fn a_small_section_far_from_its_origin_lofts_as_at_the_origin() {
    let near = lofted((0.0, 0.0));
    // The triangle's three corners and the circle's three breaks.
    assert_eq!(near.len(), 6, "{near:?}");
    for far in [1e3, 1e5, 1e6, 1e7] {
        let got = lofted((far, -0.7 * far));
        assert_eq!(got.len(), near.len(), "{far} mm away: {got:?}");
        let drift = near
            .iter()
            .zip(&got)
            .map(|(a, b)| a.distance(*b))
            .fold(0.0, f64::max);
        // The offset's own rounding: an ulp of 1e7 is about 2e-9.
        assert!(drift < 1e-6, "{far} mm away: a vertex moved by {drift}");
    }
}
