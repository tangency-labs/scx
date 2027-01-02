// Written for solidcorex. Apache-2.0.
//! A loft's soft vertices (the pin's #25995, its `match_loft_section_runs` tests): the joints
//! inside one drawn curve are no features, so between two pairs of corners a section's joints
//! pair among themselves (the pin's `soft_paired`, `spread_partner`) and every section keeps as
//! many spans as the section with most, not every section's joints gathered by every other.
//!
//! Truths: the counts of segments and runs the pin's tests assert, and every matched section
//! closed, of the same count, with its runs the same in every section.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_brep::Document;
use scx_brep::op::PlainCx;
use scx_make::loft::{Loft, LoftRules, MatchedSection, Section, matched_sections};
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn level(z: f64) -> Frame {
    Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap()
}

/// The Catmull-Rom spline through `fit`, one cubic per span (the pin's test helper).
fn catmull_rom(fit: &[Point2], closed: bool) -> Vec<Segment> {
    let n = fit.len();
    let at = |i: isize| -> Point2 {
        if closed {
            fit[i.rem_euclid(n as isize) as usize]
        } else {
            fit[i.clamp(0, n as isize - 1) as usize]
        }
    };
    let slope = |i: isize| (at(i + 1) - at(i - 1)) * 0.5;
    let spans = if closed { n } else { n - 1 };
    (0..spans as isize)
        .map(|i| {
            Segment::cubic(
                at(i),
                at(i) + slope(i) * (1.0 / 3.0),
                at(i + 1) - slope(i + 1) * (1.0 / 3.0),
                at(i + 1),
            )
        })
        .collect()
}

/// The open polyline through `pts`.
fn poly(pts: &[(f64, f64)]) -> Vec<Segment> {
    pts.windows(2)
        .map(|w| Segment::line(p(w[0].0, w[0].1), p(w[1].0, w[1].1)))
        .collect()
}

/// The pin's test generator (a 64-bit LCG), in `[0, 1)`.
fn next(seed: &mut u64) -> f64 {
    *seed = seed
        .wrapping_mul(6_364_136_223_846_793_005)
        .wrapping_add(1_442_695_040_888_963_407);
    (*seed >> 11) as f64 / (1u64 << 53) as f64
}

fn matched(given: Vec<(f64, Vec<Segment>, Vec<bool>)>) -> Vec<MatchedSection> {
    let sections: Vec<Section> = given
        .into_iter()
        .map(|(z, segs, joins)| Section::new(level(z), segs).with_joins(joins))
        .collect();
    let m = matched_sections(
        &sections,
        &Loft::new(LoftRules::as_saved()),
        &[],
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap();
    let n = m[0].segments.len();
    for (k, s) in m.iter().enumerate() {
        assert_eq!(s.segments.len(), n, "section {k}");
        assert_eq!(s.joins, m[0].joins, "section {k}");
        for j in 0..n {
            let gap = s.segments[j]
                .end()
                .distance(s.segments[(j + 1) % n].start());
            assert!(gap < 1e-9, "section {k}, segment {j}: {gap}");
        }
    }
    m
}

fn runs(s: &MatchedSection) -> usize {
    s.joins.iter().filter(|j| !**j).count()
}

/// A dome's section: the spline over `fit` and three straight sides below it, the spline's
/// joints soft.
fn dome(z: f64, fit: &[Point2], r: f64) -> (f64, Vec<Segment>, Vec<bool>) {
    let mut segs = catmull_rom(fit, false);
    segs.extend(
        poly(&[(-r, -1.0), (-r, -20.0), (r, -20.0), (r, -1.0)])
            .into_iter()
            .take(3),
    );
    let spans = segs.len() - 3;
    let joins = (0..segs.len()).map(|i| i > 0 && i < spans).collect();
    (z, segs, joins)
}

/// Smooth closed sections of 9 and 6 spans in turn, each turned a little against the one
/// before: their span joints are no features, so every section keeps the 9 spans and the cut
/// where a smooth section starts, all one run.
#[test]
fn smooth_sections_keep_the_spans_of_the_one_with_most() {
    let given = (0..8u32)
        .map(|s| {
            let n = if s % 2 == 0 { 9u32 } else { 6 };
            let (rx, ry, turn) = (
                20.0 + f64::from(s),
                10.0 + 0.5 * f64::from(s),
                0.07 * f64::from(s),
            );
            let fit: Vec<Point2> = (0..n)
                .map(|i| {
                    let a = turn + core::f64::consts::TAU * f64::from(i) / f64::from(n);
                    let (sin, cos) = scx_num::fmath::sin_cos(a);
                    p(rx * cos, ry * sin)
                })
                .collect();
            let segs = catmull_rom(&fit, true);
            let joins = vec![true; segs.len()];
            (10.0 * f64::from(s), segs, joins)
        })
        .collect();
    for s in &matched(given) {
        assert!(s.segments.len() <= 10, "{:?}", s.sources);
        assert_eq!(runs(s), 1, "{:?}", s.joins);
    }
}

/// The issue's dome: a spline over the top of each section (spans of 12 and 8 in turn) and
/// three straight sides below it, the sections growing. The corners pair; between them the
/// spline's joints pair among themselves, so each section keeps the 12 spans and its 3 sides:
/// 15 segments, 4 runs.
#[test]
fn spline_domes_keep_their_spans_between_the_corners() {
    let given = (0..10u32)
        .map(|s| {
            let n = if s % 2 == 0 { 12u32 } else { 8 };
            let (r, h) = (19.0 + f64::from(s), 5.0 + 0.4 * f64::from(s));
            let fit: Vec<Point2> = (0..=n)
                .map(|i| {
                    let x = r - 2.0 * r * f64::from(i) / f64::from(n);
                    p(x, -1.0 + (h + 1.0) * (1.0 - (x / r) * (x / r)))
                })
                .collect();
            dome(13.0 * f64::from(s), &fit, r)
        })
        .collect();
    for s in &matched(given) {
        assert_eq!(s.segments.len(), 15, "{:?}", s.sources);
        assert_eq!(runs(s), 4, "{:?}", s.joins);
    }
}

/// Fit points spread unevenly, a different number on every section: between the corners every
/// section has as many spans as the spline with most (21), and its 3 sides.
#[test]
fn domes_of_uneven_fit_points_keep_the_spans_of_the_one_with_most() {
    let counts = [13u32, 7, 21, 5, 13, 9, 17, 4, 11, 21, 6, 13];
    let mut seed = 7;
    let given = counts
        .iter()
        .zip(0u32..)
        .map(|(&n, s)| {
            let (r, h) = (19.0 + 3.0 * f64::from(s), 5.0 + 1.5 * f64::from(s));
            let gaps: Vec<f64> = (0..n).map(|_| 0.5 + next(&mut seed)).collect();
            let all: f64 = gaps.iter().sum();
            let mut u = 0.0;
            let mut fit = vec![p(r, -1.0)];
            for g in &gaps {
                u += g / all;
                let x = r - 2.0 * r * f64::min(u, 1.0);
                fit.push(p(x, -1.0 + (h + 1.0) * (1.0 - (x / r) * (x / r))));
            }
            dome(13.0 * f64::from(s), &fit, r)
        })
        .collect();
    for s in &matched(given) {
        assert_eq!(s.segments.len(), 21 + 3, "{:?}", s.sources);
        assert_eq!(runs(s), 4, "{:?}", s.joins);
    }
}

/// Sections of three curves and straight lines, with a corner only every other section has:
/// each curve's joints pair among themselves, the corner a section lacks still cuts its floor,
/// 16 segments in 5 runs.
#[test]
fn sections_of_several_curves_keep_each_curve_and_every_corner() {
    let given = (0..8u32)
        .map(|s| {
            let n = if s % 2 == 0 { 10u32 } else { 6 };
            let (r, h) = (20.0 + f64::from(s), 6.0 + 0.5 * f64::from(s));
            let crown: Vec<Point2> = (0..=n)
                .map(|i| {
                    let x = r - 2.0 * r * f64::from(i) / f64::from(n);
                    p(x, -1.0 + (h + 1.0) * (1.0 - (x / r) * (x / r)))
                })
                .collect();
            let left = [p(-r, -1.0), p(-r - 2.0, -10.0), p(-r, -20.0)];
            let right = [p(r, -20.0), p(r + 2.0, -10.0), p(r, -1.0)];
            let mut segs = catmull_rom(&crown, false);
            segs.extend(catmull_rom(&left, false));
            if s % 2 == 0 {
                segs.extend(poly(&[(-r, -20.0), (r, -20.0)]));
            } else {
                segs.extend(poly(&[(-r, -20.0), (0.0, -20.5), (r, -20.0)]));
            }
            segs.extend(catmull_rom(&right, false));
            let len = segs.len();
            let c = len - if len.is_multiple_of(2) { 6 } else { 5 };
            let joins = (0..len)
                .map(|i| (i > 0 && i < c) || i == c + 1 || i == len - 1)
                .collect();
            (10.0 * f64::from(s), segs, joins)
        })
        .collect();
    for s in &matched(given) {
        assert_eq!(s.segments.len(), 10 + 2 + 2 + 2, "{:?}", s.sources);
        assert_eq!(runs(s), 5, "{:?}", s.joins);
    }
}
