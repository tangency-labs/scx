// Written for solidcorex. Apache-2.0.
//! Walls that would fold through themselves between two sections in parallel planes (PF2087,
//! the pin's `loft_sections::folds`, bd4f61eed7 / #27055): a smooth section starts where its
//! walls turn least, and walls that fold from every start are refused `WallsFold`.
//!
//! The pin's tests (`smlib_sweeps_tests.rs`), ported: T-4813's blob lofted to an outline folded
//! deeply in and out builds a side wall whose every section across the loft is a simple loop, and
//! a circle lofted to an outline with a slot spiralling 1 1/4 turns in is refused.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::TAU;

use scx_brep::Document;
use scx_brep::op::PlainCx;
use scx_make::MakeError;
use scx_make::loft::{Loft, LoftError, LoftRefusal, LoftRules, Section, loft, matched_sections};
use scx_num::cert::Owed;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_planar::Segment;
use scx_planar::spline::{Closure, fit_beziers};
use scx_surface::Surface;

/// T-4813's first section: a closed fit point spline of 8 points, a blob with one dent.
const BLOB: [[f64; 2]; 8] = [
    [178.0, 89.0],
    [178.0, -5.0],
    [324.0, -18.0],
    [404.0, 53.0],
    [328.0, 62.0],
    [363.0, 137.0],
    [280.0, 160.0],
    [188.0, 118.0],
];

/// T-4813's second section: a closed fit point spline of 25 points, folded deeply in and out.
const FOLDED: [[f64; 2]; 25] = [
    [244.0, 236.0],
    [172.0, 168.0],
    [230.0, 76.0],
    [186.0, 14.0],
    [156.0, -44.0],
    [264.0, -112.0],
    [426.0, -62.0],
    [464.0, 28.0],
    [394.0, 44.0],
    [354.0, 28.0],
    [324.0, 44.0],
    [390.0, 72.0],
    [438.0, 96.0],
    [468.0, 158.0],
    [426.0, 214.0],
    [386.0, 206.0],
    [386.0, 164.0],
    [364.0, 108.0],
    [332.0, 108.0],
    [326.0, 172.0],
    [356.0, 226.0],
    [356.0, 274.0],
    [294.0, 258.0],
    [264.0, 244.0],
    [250.0, 232.0],
];

/// A closed fit point spline through `points` on the plane z = `z` (x and y its axes), every
/// span after the first on the curve of the one before (one drawn curve).
fn spline_section(z: f64, points: &[[f64; 2]]) -> Section {
    let mut fit: Vec<Point2> = points.iter().map(|p| Point2::new(p[0], p[1])).collect();
    fit.push(fit[0]);
    let segments: Vec<Segment> = fit_beziers(&fit, Closure::Closed)
        .unwrap()
        .into_iter()
        .map(|[a, b, c, d]| Segment::cubic(a, b, c, d))
        .collect();
    let joins = vec![true; segments.len()];
    let frame = Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
    Section::new(frame, segments).with_joins(joins)
}

fn lofted(sections: &[Section]) -> Result<scx_make::Made<scx_make::loft::LoftFaces>, MakeError> {
    loft(
        sections,
        &Loft::new(LoftRules::as_saved()),
        &mut PlainCx::new().cx(&Document::default()),
    )
}

/// How many times the closed polygon `p` crosses itself (pairs of its edges that cross properly).
fn self_crossings(p: &[Vec2]) -> usize {
    let n = p.len();
    let o = |a: Vec2, b: Vec2, c: Vec2| (b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x);
    let mut count = 0;
    for i in 0..n {
        for j in i + 2..n {
            if (j + 1) % n == i {
                continue;
            }
            let (a, b, c, d) = (p[i], p[(i + 1) % n], p[j], p[(j + 1) % n]);
            if o(c, d, a) * o(c, d, b) < 0.0 && o(a, b, c) * o(a, b, d) < 0.0 {
                count += 1;
            }
        }
    }
    count
}

// The pin's `a_loft_from_a_blob_to_a_folded_outline_does_not_pass_through_itself` (T-4813): from
// the folded section's start nearest the blob's, the two pair points where their outlines run
// opposite ways (the walls' normal vanishes there and turns over), so the wall's sections
// between 60 and 100 mm up crossed themselves. The folded section now starts where the walls
// turn least, and they fold nowhere: every section of the side wall across the loft is a simple
// loop (the wall is ruled, so its section at height `250 v` is its row `v`, sampled at 1500
// points round).
#[test]
fn a_loft_from_a_blob_to_a_folded_outline_does_not_pass_through_itself() {
    let sections = [spline_section(0.0, &BLOB), spline_section(250.0, &FOLDED)];
    let (doc, mut plain) = (Document::default(), PlainCx::new());
    let m = loft(
        &sections,
        &Loft::new(LoftRules::as_saved()),
        &mut plain.cx(&doc),
    )
    .unwrap();
    // The nearest start folds, so the start is moved (the pin's own fallback, RD79), and the
    // walls were sampled: both are the returned body's debt (PF5491), read before anything
    // settles the scratch.
    let owed = crate::loft_owing::sampled_on(&m);
    assert!(
        owed.contains(&Owed::WallsFold) && owed.contains(&Owed::PinRetry),
        "{owed:?}"
    );
    assert_eq!(m.faces.walls.len(), 1, "one side face");
    let wall = m.faces.walls[0];
    let Surface::Nurbs(s) = m.body.face(wall).unwrap().surface() else {
        panic!("a side wall that is not a NURBS skin");
    };
    let d = s.domain();
    let (u0, u1, v0, v1) = (d.x_min(), d.x_max(), d.y_min(), d.y_max());
    for k in 1..50 {
        let v = v0 + (v1 - v0) * f64::from(k) / 50.0;
        let ring: Vec<Vec2> = (0..1500)
            .map(|j| {
                let u = u0 + (u1 - u0) * f64::from(j) / 1500.0;
                let p = s.point([u, v], [Approach::Above; 2]).unwrap();
                Vec2::new(p[0], p[1])
            })
            .collect();
        assert_eq!(
            self_crossings(&ring),
            0,
            "the side wall's section {:.1} mm up crosses itself",
            250.0 * f64::from(k) / 50.0
        );
    }
}

// The pin's `a_loft_whose_walls_fold_for_every_start_is_refused`: a circle (a closed fit point
// spline of 24 points, radius 100) lofted 100 mm up to an outline with a slot that spirals 1 1/4
// turns into it: going in along the slot the outline turns back by 450 degrees, which a circle's
// steady turn cannot follow within half a turn wherever it starts, so the walls fold for every
// pairing. The loft is refused, and so is its match (`matched_sections`, the pin's
// `match_loft_section_runs`).
#[test]
fn a_loft_whose_walls_fold_for_every_start_is_refused() {
    let circle: Vec<[f64; 2]> = (0..24)
        .map(|k| f64::from(k) * TAU / 24.0)
        .map(|a| [100.0 * fmath::cos(a), 100.0 * fmath::sin(a)])
        .collect();
    let mut spiral: Vec<[f64; 2]> = (4..=32)
        .map(|k| f64::from(k * 10).to_radians())
        .map(|a| [100.0 * fmath::cos(a), 100.0 * fmath::sin(a)])
        .collect();
    let wall = |s: f64, side: f64| {
        let (r, a) = (80.0 - 55.0 * s + side, (360.0 - 450.0 * s).to_radians());
        [r * fmath::cos(a), r * fmath::sin(a)]
    };
    spiral.extend((0..=46).map(|i| wall(f64::from(i) / 46.0, 7.0)));
    spiral.extend((0..=46).rev().map(|i| wall(f64::from(i) / 46.0, -7.0)));
    let sections = [spline_section(0.0, &circle), spline_section(100.0, &spiral)];
    let refused = |e: MakeError| {
        assert!(
            matches!(
                e,
                MakeError::Loft(LoftError::Refused(LoftRefusal::WallsFold {
                    section: 0,
                    ..
                }))
            ),
            "{e:?}"
        );
        assert!(
            e.to_string()
                .contains("would fold through themselves between sections 1 and 2"),
            "{e}"
        );
    };
    refused(lofted(&sections).unwrap_err());
    refused(
        matched_sections(
            &sections,
            &Loft::new(LoftRules::as_saved()),
            &[],
            &mut PlainCx::new().cx(&Document::default()),
        )
        .unwrap_err(),
    );
}

// Circles wound alike (every section is wound counter-clockwise about the shared normal) pair
// points whose tangents agree: a cone's walls, no fold, and the loft builds from the nearest
// start, as before (the pin's `circles_wound_alike_do_not_fold...`; scx winds every section
// alike, so the pin's opposite-wound circles do not arise). A circle as a fitted spline started
// half way round from the other's start is started at its nearest point and builds.
#[test]
fn smooth_sections_that_do_not_fold_build_from_their_nearest_start() {
    let ring = |r: f64, from: f64| -> Vec<[f64; 2]> {
        (0..24)
            .map(|k| from + f64::from(k) * TAU / 24.0)
            .map(|a| [r * fmath::cos(a), r * fmath::sin(a)])
            .collect()
    };
    let sections = [
        spline_section(0.0, &ring(10.0, 0.0)),
        spline_section(30.0, &ring(20.0, TAU / 2.0)),
    ];
    let m = lofted(&sections).unwrap();
    assert_eq!(m.faces.walls.len(), 1);
    let matched = matched_sections(
        &sections,
        &Loft::new(LoftRules::as_saved()),
        &[],
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap();
    // The second starts at its point nearest the first's start (10, 0): (20, 0), scaled.
    let start = matched[1].segments[0].start();
    assert!(
        (start.x - 20.0).abs() < 1e-6 && start.y.abs() < 1e-6,
        "{start:?}"
    );
}
