// Written for solidcorex. Apache-2.0.
//! `loft::matched_sections` (PF1635): a loft's sections as the loft matches them, for a caller
//! that hands the loft to another kernel (the pin's `ops::sweep::match_loft_sections` and
//! `match_loft_section_runs`, read by SolidCraft's `loft_numbered_loops_by` and
//! `loft_numbered_runs_shown`).
//!
//! Truths: every section has the same number of segments, closed and counter-clockwise about
//! its frame's normal, the normal the sections share; corresponding vertices line up (a square
//! and a smaller one drawn alike match vertex for vertex at the scale between them); the sources
//! read wall by wall are the loft's own `LoftFaces::sources`; a run's joins are the same in every
//! section and its walls are the loft's; a segment of no length is named with the one before it;
//! one section is refused as the loft refuses it.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_brep::Document;
use scx_brep::op::PlainCx;
use scx_make::MakeError;
use scx_make::loft::{
    Loft, LoftError, LoftRefusal, LoftRules, MatchedSection, Section, loft, loft_connectors,
    matched_sections,
};
use scx_num::frame::Frame;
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
    Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap()
}

fn matched(sections: &[Section], how: &Loft) -> Result<Vec<MatchedSection>, MakeError> {
    matched_sections(
        sections,
        how,
        &[],
        &mut PlainCx::new().cx(&Document::default()),
    )
}

fn walls_of(sections: &[Section], how: &Loft) -> Vec<Vec<Vec<usize>>> {
    let doc = Document::default();
    loft(sections, how, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .faces
        .sources
}

/// The sources read wall by wall: a segment that goes on the run before it adds to that wall.
fn by_wall(m: &MatchedSection) -> Vec<Vec<usize>> {
    let mut walls: Vec<Vec<usize>> = Vec::new();
    for (j, from) in m.sources.iter().enumerate() {
        match walls.last_mut() {
            Some(w) if j > 0 && m.joins[j] => w.extend(from),
            _ => walls.push(from.clone()),
        }
    }
    for w in &mut walls {
        w.sort_unstable();
        w.dedup();
    }
    walls
}

/// Twice the signed area of the polygon through the segments' starts.
fn twice_area(segments: &[Segment]) -> f64 {
    let n = segments.len();
    (0..n)
        .map(|i| {
            let (a, b) = (segments[i].start(), segments[(i + 1) % n].start());
            a.x * b.y - b.x * a.y
        })
        .sum()
}

/// The truths of every match: as many segments in each section, each closed round and with as
/// many joins and sources, its frame on the plane given, its normal the shared one.
#[track_caller]
fn kept(m: &[MatchedSection], given: &[Section]) {
    assert_eq!(m.len(), given.len());
    let n = m[0].segments.len();
    for (k, (s, g)) in m.iter().zip(given).enumerate() {
        assert_eq!(s.segments.len(), n, "section {k}");
        assert_eq!(s.joins.len(), n, "section {k}");
        assert_eq!(s.sources.len(), n, "section {k}");
        assert_eq!(s.joins, m[0].joins, "section {k}");
        assert!(
            s.frame.origin().distance(g.frame.origin()) < 1e-12,
            "section {k}"
        );
        assert!(
            s.frame.z().dot(*m[0].frame.z()) > 1.0 - 1e-12,
            "section {k}"
        );
        assert!(
            s.frame.z().dot(*g.frame.z()).abs() > 1.0 - 1e-12,
            "section {k}"
        );
        for j in 0..n {
            let next = &s.segments[(j + 1) % n];
            assert!(
                s.segments[j].end().distance(next.start()) < 1e-9,
                "section {k}, segment {j}"
            );
            assert!(!s.sources[j].is_empty(), "section {k}, segment {j}");
        }
    }
}

#[test]
fn a_square_and_a_halved_one_match_vertex_for_vertex() {
    let sections = [
        Section::new(level(0.0), square(5.0)),
        Section::new(level(10.0), halved_square(3.0)),
    ];
    // By its curves the halved square has four sides, each under the wall of its halves.
    let by_curves = Loft::new(LoftRules::for_new_loft());
    let whole = matched(&sections, &by_curves).unwrap();
    assert_eq!(
        whole[0].sources,
        (0..4).map(|i| vec![i]).collect::<Vec<_>>()
    );
    let halves = (0..4).map(|i| vec![2 * i, 2 * i + 1]);
    assert_eq!(whole[1].sources, halves.collect::<Vec<_>>());
    let drawn = Loft::new(LoftRules::as_saved());
    let m = matched(&sections, &drawn).unwrap();
    kept(&m, &sections);
    assert_eq!(m[0].segments.len(), 8);
    // The first is cut at its sides' middles, so each vertex of the second is 3/5 of the first's.
    for j in 0..8 {
        let (a, b) = (m[0].segments[j].start(), m[1].segments[j].start());
        assert!(
            (b.x - 0.6 * a.x).abs() < 1e-9 && (b.y - 0.6 * a.y).abs() < 1e-9,
            "vertex {j}: {a:?} {b:?}"
        );
    }
    // Halves 2i and 2i + 1 lie on side i of the plain square.
    for j in 0..8 {
        assert_eq!(m[1].sources[j].len(), 1);
        assert_eq!(m[0].sources[j], vec![m[1].sources[j][0] / 2], "segment {j}");
    }
    assert!(m.iter().all(|s| twice_area(&s.segments) > 0.0));
    // The walls are the halves' by either rule.
    for how in [&by_curves, &drawn] {
        let walls = walls_of(&sections, how);
        for (k, s) in m.iter().enumerate() {
            assert_eq!(by_wall(s), walls[k], "section {k}");
        }
    }
}

#[test]
fn a_section_given_the_other_way_round_comes_back_counter_clockwise() {
    let mut turned = square(3.0);
    turned.reverse();
    let turned: Vec<Segment> = turned.iter().map(Segment::reversed).collect();
    assert!(twice_area(&turned) < 0.0);
    let sections = [
        Section::new(level(0.0), square(5.0)),
        Section::new(level(10.0), turned),
    ];
    let m = matched(&sections, &Loft::new(LoftRules::as_saved())).unwrap();
    kept(&m, &sections);
    assert!(m.iter().all(|s| twice_area(&s.segments) > 0.0));
    // Side i of the turned square, given as segment 3 - i, lies over side i of the first.
    for j in 0..4 {
        assert_eq!(m[1].sources[j], vec![3 - m[0].sources[j][0]], "segment {j}");
    }
}

#[test]
fn a_section_whose_plane_faces_back_is_read_with_the_shared_normal() {
    let down = Frame::new(Point3::new(0.0, 0.0, 10.0), -Vec3::Z, Vec3::X).unwrap();
    let sections = [
        Section::new(level(0.0), square(5.0)),
        Section::new(down, square(3.0)),
    ];
    let m = matched(&sections, &Loft::new(LoftRules::as_saved())).unwrap();
    kept(&m, &sections);
    assert!(m[1].frame.z().dot(Vec3::Z) > 1.0 - 1e-12);
    assert!(m.iter().all(|s| twice_area(&s.segments) > 0.0));
}

#[test]
fn a_run_of_one_drawn_curve_keeps_its_joins_and_the_loft_walls() {
    let joined = |z: f64, by: f64| {
        let fit: Vec<Q> = EGG.iter().map(|q| [q[0] * by, q[1] * by]).collect();
        let segments = spline(&fit);
        let joins = vec![true; segments.len()];
        Section::new(level(z), segments).with_joins(joins)
    };
    let sections = [
        joined(0.0, 1.0),
        Section::new(level(8.0), square(6.0)),
        joined(15.0, 0.6),
    ];
    let m = matched(&sections, &Loft::new(LoftRules::as_saved())).unwrap();
    kept(&m, &sections);
    // The square's corners keep vertices, so the walls are its four sides' runs.
    let walls = walls_of(&sections, &Loft::new(LoftRules::as_saved()));
    for (k, s) in m.iter().enumerate() {
        assert_eq!(by_wall(s), walls[k], "section {k}");
    }
    let starts = m[0].joins.iter().filter(|&&j| !j).count();
    assert_eq!(starts, walls[0].len());
    let shown = loft_connectors(
        &sections,
        &Loft::new(LoftRules::as_saved()),
        &[],
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap();
    assert_eq!(shown.len(), starts);
}

#[test]
fn a_segment_of_no_length_is_named_with_the_one_before() {
    let rect = [[0.0, 0.0], [40.0, 0.0], [40.0, 20.0], [0.0, 20.0]];
    let mut twice = polygon(&rect);
    twice.insert(1, Segment::line(pt([40.0, 0.0]), pt([40.0, 0.0])));
    let sections = [
        Section::new(level(0.0), twice),
        Section::new(level(10.0), polygon(&rect)),
    ];
    let m = matched(&sections, &Loft::new(LoftRules::as_saved())).unwrap();
    kept(&m, &sections);
    assert_eq!(m[0].segments.len(), 4);
    assert!(
        m[0].sources.iter().any(|f| f == &vec![0, 1]),
        "{:?}",
        m[0].sources
    );
    let walls = walls_of(&sections, &Loft::new(LoftRules::as_saved()));
    assert_eq!(by_wall(&m[0]), walls[0]);
}

#[test]
fn one_section_is_refused_as_the_loft_refuses_it() {
    let sections = [Section::new(level(0.0), square(5.0))];
    let e = matched(&sections, &Loft::new(LoftRules::as_saved())).unwrap_err();
    assert!(
        matches!(
            e,
            MakeError::Loft(LoftError::Refused(LoftRefusal::TooFewSections { count: 1 }))
        ),
        "{e:?}"
    );
}
