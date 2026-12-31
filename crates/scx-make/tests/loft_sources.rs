// Written for solidcorex. Apache-2.0.
//! `LoftFaces::sources` (PF1048): for each section and each wall, the section's segments as
//! given that the wall runs over (the pin's `ops::sweep::MatchedSection::from`, read for a
//! whole wall).
//!
//! Truths: every wall names at least one segment of every section; each section's segments
//! are all named, in loop order round the walls (forward or back, as the match ran the
//! section); a segment the match cut names the consecutive walls it runs under; a circle's
//! walls all name its one segment; a run of one drawn curve names all its segments; two
//! sections drawn alike name the same segment for every wall.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_brep::Document;
use scx_brep::op::PlainCx;
use scx_make::Made;
use scx_make::loft::{Loft, LoftFaces, LoftRules, Section, loft};
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;

type Q = [f64; 2];

fn pt(p: Q) -> Point2 {
    Point2::new(p[0], p[1])
}

fn polygon(p: &[Q]) -> Vec<Segment> {
    (0..p.len())
        .map(|i| Segment::line(pt(p[i]), pt(p[(i + 1) % p.len()])))
        .collect()
}

fn square(h: f64) -> Vec<Segment> {
    polygon(&[[-h, -h], [h, -h], [h, h], [-h, h]])
}

/// The square with each side drawn as two lines.
fn halved_square(h: f64) -> Vec<Segment> {
    polygon(&[
        [-h, -h],
        [0.0, -h],
        [h, -h],
        [h, 0.0],
        [h, h],
        [0.0, h],
        [-h, h],
        [-h, 0.0],
    ])
}

/// A smooth closed spline through `fit`, one cubic per span.
fn spline(fit: &[Q]) -> Vec<Segment> {
    let n = fit.len();
    let at = |i: usize| pt(fit[i % n]);
    let slope = |i: usize| (at(i + 1) - at(i + n - 1)) / 6.0;
    (0..n)
        .map(|i| Segment::cubic(at(i), at(i) + slope(i), at(i + 1) - slope(i + 1), at(i + 1)))
        .collect()
}

const EGG: [Q; 6] = [
    [20.0, 0.0],
    [12.0, 14.0],
    [-6.0, 16.0],
    [-18.0, 3.0],
    [-10.0, -13.0],
    [9.0, -12.0],
];

fn level(z: f64) -> Frame {
    Frame::new(
        Point3::new(0.0, 0.0, z),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn made(sections: &[Section]) -> Made<LoftFaces> {
    loft(
        sections,
        &Loft::new(LoftRules::as_saved()),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
}

/// The truths every loft's sources keep: one list per section, one entry per wall, each
/// entry non-empty and increasing, every segment named, and round the walls the segments
/// named in loop order one way or the other (each wall's first segment the last one before
/// it or the next).
#[track_caller]
fn kept(m: &Made<LoftFaces>, segments: &[usize]) {
    let s = &m.faces.sources;
    assert_eq!(s.len(), segments.len());
    for (k, (walls, &n)) in s.iter().zip(segments).enumerate() {
        assert_eq!(walls.len(), m.faces.walls.len(), "section {k}");
        let mut named = vec![false; n];
        for w in walls {
            assert!(!w.is_empty(), "section {k}: {walls:?}");
            assert!(w.windows(2).all(|p| p[0] < p[1]), "section {k}: {walls:?}");
            for &i in w {
                named[i] = true;
            }
        }
        assert!(named.iter().all(|&x| x), "section {k}: {walls:?}");
        if n > 1 {
            let steps = |dir: usize| {
                walls
                    .iter()
                    .zip(walls.iter().cycle().skip(1))
                    .all(|(a, b)| {
                        let (last, first) = (*a.last().unwrap(), b[0]);
                        first == last || first == (last + dir) % n
                    })
            };
            assert!(steps(1) || steps(n - 1), "section {k}: {walls:?}");
        }
    }
}

#[test]
fn squares_drawn_alike_name_the_same_side_for_each_wall() {
    let m = made(&[
        Section::new(level(0.0), square(5.0)),
        Section::new(level(10.0), square(3.0)),
    ]);
    kept(&m, &[4, 4]);
    assert_eq!(m.faces.walls.len(), 4);
    let s = &m.faces.sources;
    for j in 0..4 {
        assert_eq!(s[0][j].len(), 1);
        assert_eq!(s[0][j], s[1][j], "wall {j}: {s:?}");
    }
}

#[test]
fn a_side_the_match_cuts_names_both_its_walls() {
    let m = made(&[
        Section::new(level(0.0), square(5.0)),
        Section::new(level(10.0), halved_square(3.0)),
    ]);
    kept(&m, &[4, 8]);
    assert_eq!(m.faces.walls.len(), 8);
    let s = &m.faces.sources;
    // Each side of the plain square is under two walls; each half of the other under one.
    for side in 0..4 {
        assert_eq!(
            s[0].iter().filter(|w| w.contains(&side)).count(),
            2,
            "{s:?}"
        );
    }
    for j in 0..8 {
        assert_eq!(s[1][j].len(), 1);
        // Halves 2i and 2i + 1 lie on side i of the plain square.
        assert_eq!(s[0][j], vec![s[1][j][0] / 2], "wall {j}: {s:?}");
    }
}

#[test]
fn a_circles_walls_all_name_its_one_segment() {
    let circle = vec![Segment::circle(Point2::new(0.0, 0.0), 3.0, Sense::Forward)];
    let m = made(&[
        Section::new(level(0.0), square(5.0)),
        Section::new(level(10.0), circle),
    ]);
    kept(&m, &[4, 1]);
    assert!(m.faces.sources[1].iter().all(|w| w == &vec![0]));
}

#[test]
fn a_section_given_the_other_way_round_is_named_as_given() {
    let mut turned = square(3.0);
    turned.reverse();
    let turned: Vec<Segment> = turned.iter().map(Segment::reversed).collect();
    let m = made(&[
        Section::new(level(0.0), square(5.0)),
        Section::new(level(10.0), turned),
    ]);
    kept(&m, &[4, 4]);
    // Side i of the turned square, given as segment 3 - i, lies over side i of the first.
    let s = &m.faces.sources;
    for j in 0..4 {
        assert_eq!(s[1][j], vec![3 - s[0][j][0]], "wall {j}: {s:?}");
    }
}

#[test]
fn one_drawn_curve_names_all_its_segments() {
    let joined = |z: f64, by: f64| {
        let fit: Vec<Q> = EGG.iter().map(|q| [q[0] * by, q[1] * by]).collect();
        let segments = spline(&fit);
        let joins = vec![true; segments.len()];
        Section::new(level(z), segments).with_joins(joins)
    };
    let m = made(&[joined(0.0, 1.0), joined(15.0, 0.6)]);
    assert_eq!(m.faces.walls.len(), 1);
    kept(&m, &[6, 6]);
    assert_eq!(m.faces.sources[0], vec![(0..6).collect::<Vec<_>>()]);
}

/// The pin's square, circle, square (solidcore sweep `loft_sections` tests): the circle's four
/// walls all run over its one segment.
#[test]
fn a_circle_between_squares_names_its_one_segment_under_every_wall() {
    let circle = vec![Segment::circle(Point2::new(0.0, 0.0), 10.0, Sense::Forward)];
    let m = made(&[
        Section::new(level(0.0), square(10.0)),
        Section::new(level(20.0), circle),
        Section::new(level(40.0), square(10.0)),
    ]);
    kept(&m, &[4, 1, 4]);
    assert_eq!(m.faces.walls.len(), 4);
    assert!(m.faces.sources[1].iter().all(|w| w == &vec![0]));
    assert_eq!(m.faces.sources[0], m.faces.sources[2]);
}
