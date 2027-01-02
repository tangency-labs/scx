// Written for solidcorex. Apache-2.0.
//! Sheets lofted through open sections in planes and in space together (`KC-20`, SolidCraft's
//! `open_space_sections`): planar sections matched as [`loft_open`] matches them, sections in
//! space halved at their parameter and turned to run as the one before, each sheet held to the
//! sheet [`loft_sheet`] makes through the sections so matched.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document, EdgeShape};
use scx_check::{Class, Scope};
use scx_curve::{Circle, Curve, Ellipse, Hyperbola, Line, Parabola};
use scx_make::loft::{
    LoftError, LoftRefusal, LoftSheet, OpenSection, Section, SectionCurve, SectionPoint,
    SpaceSection, loft_open, loft_open_space, loft_open_space_paired_points, loft_sheet,
    space_profile_fraction, space_profile_point, space_section_point,
};
use scx_make::{Made, MakeError, PatchSide};
use scx_mass::{RelAccuracy, area};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_planar::Segment;
use scx_surface::Surface;

type P = [f64; 3];

fn line(a: P, b: P) -> PatchSide {
    let (a, b) = (Point3::from_array(a), Point3::from_array(b));
    PatchSide::new(
        Curve::Line(Line::new(a, b - a).unwrap()),
        Extent1d::new(0.0, 1.0).unwrap(),
    )
}

/// The lines through the points, one curve from each to the next.
fn open(at: &[P]) -> Vec<PatchSide> {
    at.windows(2).map(|w| line(w[0], w[1])).collect()
}

fn space(at: &[P]) -> OpenSection {
    OpenSection::Space(SpaceSection::new(open(at)))
}

/// The section through `points` in the plane `z`, one segment from each to the next.
fn level(z: f64, points: &[[f64; 2]]) -> Section {
    let frame = Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
    let at = |p: [f64; 2]| Point2::new(p[0], p[1]);
    let sides = points.windows(2).map(|w| Segment::line(at(w[0]), at(w[1])));
    Section::new(frame, sides.collect())
}

fn cx_doc() -> Document {
    Document::default()
}

#[track_caller]
fn made(sections: &[OpenSection]) -> Made<LoftSheet> {
    let m = loft_open_space(sections, &mut PlainCx::new().cx(&cx_doc())).unwrap();
    clean(&m.body);
    m
}

#[track_caller]
fn skinned(sections: &[Vec<PatchSide>], degree: usize) -> Made<LoftSheet> {
    let free = [scx_make::loft::Leave::default(); 2];
    let m = loft_sheet(sections, degree, free, &mut PlainCx::new().cx(&cx_doc())).unwrap();
    clean(&m.body);
    m
}

#[track_caller]
fn clean(b: &Brep) {
    let found = scx_check::check(b, &mut PlainCx::new().cx(&cx_doc()), Scope::Full).unwrap();
    assert!(found.is_clean(), "{found:?}");
    assert_eq!(found.class, Class::Sheet);
}

fn refused(sections: &[OpenSection]) -> LoftRefusal {
    match loft_open_space(sections, &mut PlainCx::new().cx(&cx_doc())) {
        Err(MakeError::Loft(LoftError::Refused(r))) => r,
        other => panic!("not refused: {other:?}"),
    }
}

/// Faces, edges that bound something and vertices, and the free edges.
fn counts(b: &Brep) -> ([usize; 3], usize) {
    let edges = b
        .edges()
        .filter(|e| !matches!(e.shape(), EdgeShape::Collapsed));
    let free = edges.clone().filter(|e| e.uses().len() == 1).count();
    ([b.faces().len(), edges.count(), b.vertices().len()], free)
}

fn area_of(b: &Brep) -> f64 {
    area(
        b,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

#[track_caller]
fn near(got: f64, want: f64, rel: f64) {
    assert!((got - want).abs() <= rel * want, "{got} vs {want}");
}

fn sources(m: &Made<LoftSheet>) -> Vec<Vec<(usize, usize)>> {
    let faces = m.faces.faces.iter();
    faces
        .map(|f| f.sources.iter().map(|s| (s.section, s.curve)).collect())
        .collect()
}

/// Planar sections only are matched exactly as `loft_open` matches them: the same sheet, faces
/// and sources (its tests `matched_open_sections_are_the_sheet_through_them` and
/// `open_sections_with_fewer_segments_are_halved`).
#[test]
fn planar_sections_only_are_loft_open() {
    let cases = [
        vec![
            level(0.0, &[[0.0, 0.0], [5.0, 0.0], [10.0, 0.0]]),
            level(5.0, &[[0.0, 1.0], [5.0, 6.0], [10.0, 3.0]]),
            level(10.0, &[[0.0, 0.0], [5.0, 2.0], [10.0, 0.0]]),
        ],
        vec![
            level(0.0, &[[0.0, 0.0], [10.0, 0.0]]),
            level(12.0, &[[0.0, 0.0], [5.0, 5.0], [10.0, 0.0]]),
        ],
        // The second runs against the first and is turned.
        vec![
            level(0.0, &[[0.0, 0.0], [4.0, 0.0], [10.0, 0.0]]),
            level(12.0, &[[10.0, 0.0], [0.0, 3.0]]),
        ],
    ];
    for sections in cases {
        let given: Vec<OpenSection> = sections.iter().cloned().map(OpenSection::Flat).collect();
        let m = made(&given);
        let want = loft_open(&sections, &[], &mut PlainCx::new().cx(&cx_doc())).unwrap();
        assert_eq!(counts(&m.body), counts(&want.body));
        assert_eq!(m.faces.faces.len(), want.faces.faces.len());
        for (a, b) in m.faces.faces.iter().zip(&want.faces.faces) {
            assert_eq!(a.sources, b.sources);
        }
        assert_eq!(area_of(&m.body), area_of(&want.body));
    }
    let m = made(&[
        OpenSection::Flat(level(0.0, &[[0.0, 0.0], [5.0, 0.0], [10.0, 0.0]])),
        OpenSection::Flat(level(5.0, &[[0.0, 1.0], [5.0, 6.0], [10.0, 3.0]])),
        OpenSection::Flat(level(10.0, &[[0.0, 0.0], [5.0, 2.0], [10.0, 0.0]])),
    ]);
    near(area_of(&m.body), 144.9825342005579, 1e-9);
}

/// A planar line and a section in space of two lines: the line is cut in half by length, and the
/// sheet is the ruled one through the halves and the lines in space.
#[test]
fn a_planar_section_with_fewer_pieces_is_halved_against_one_in_space() {
    let bent = [[0.0, 0.0, 12.0], [5.0, 5.0, 14.0], [10.0, 0.0, 12.0]];
    let m = made(&[
        OpenSection::Flat(level(0.0, &[[0.0, 0.0], [10.0, 0.0]])),
        space(&bent),
    ]);
    let want = skinned(
        &[
            open(&[[0.0, 0.0, 0.0], [5.0, 0.0, 0.0], [10.0, 0.0, 0.0]]),
            open(&bent),
        ],
        1,
    );
    assert_eq!(counts(&m.body), ([2, 7, 6], 6));
    assert_eq!(sources(&m), [vec![(0, 0), (1, 0)], vec![(0, 0), (1, 1)]]);
    near(area_of(&m.body), area_of(&want.body), 1e-12);
    // The half point is a vertex of the sheet.
    let half = Point3::new(5.0, 0.0, 0.0);
    assert!(m.body.vertices().any(|v| v.point().distance(half) < 1e-12));
}

/// A section in space with fewer pieces has its longest cut at the middle of its parameter (the
/// last of equal ones first), and one that runs against the section before it is turned: its
/// pieces keep their given numbers.
#[test]
fn a_section_in_space_is_halved_and_turned() {
    let flat = OpenSection::Flat(level(
        0.0,
        &[[0.0, 0.0], [3.0, 1.0], [6.0, 0.0], [10.0, 0.0]],
    ));
    // Two lines in space: the second the longer, so it is halved; given from x = 10 back to 0.
    let back = [[10.0, 0.0, 9.0], [6.0, 2.0, 10.0], [0.0, 0.0, 8.0]];
    let m = made(&[flat, space(&back)]);
    let want = skinned(
        &[
            open(&[
                [0.0, 0.0, 0.0],
                [3.0, 1.0, 0.0],
                [6.0, 0.0, 0.0],
                [10.0, 0.0, 0.0],
            ]),
            open(&[
                [0.0, 0.0, 8.0],
                [3.0, 1.0, 9.0],
                [6.0, 2.0, 10.0],
                [10.0, 0.0, 9.0],
            ]),
        ],
        1,
    );
    assert_eq!(counts(&m.body).0[0], 3);
    assert_eq!(
        sources(&m),
        [
            vec![(0, 0), (1, 1)],
            vec![(0, 1), (1, 1)],
            vec![(0, 2), (1, 0)]
        ]
    );
    near(area_of(&m.body), area_of(&want.body), 1e-12);
}

/// Where a section knows its curves, the spans of one drawn curve in space are one wall against a
/// planar section's one segment.
#[test]
fn the_spans_of_one_curve_in_space_are_one_wall() {
    let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let pts = vec![
        [0.0, 0.0, 10.0],
        [3.0, 4.0, 12.0],
        [7.0, -4.0, 12.0],
        [10.0, 0.0, 10.0],
    ];
    let c = NurbsCurve::new(knots, pts, None).unwrap();
    let (a, b) = c.split(0.4).unwrap();
    let side = |c: NurbsCurve<3>| {
        let d = c.domain();
        PatchSide::new(
            Curve::Nurbs(c.into()),
            Extent1d::new(d.min(), d.max()).unwrap(),
        )
    };
    let curved =
        OpenSection::Space(SpaceSection::new(vec![side(a), side(b)]).with_joins(vec![false, true]));
    let flat = OpenSection::Flat(level(0.0, &[[0.0, 0.0], [10.0, 0.0]]).with_joins(vec![false]));
    let m = made(&[flat, curved]);
    assert_eq!(counts(&m.body), ([1, 4, 4], 4));
    assert_eq!(sources(&m), [vec![(0, 0), (1, 0), (1, 1)]]);
    let one = m.faces.faces[0].sources[2];
    assert_eq!(
        one,
        SectionCurve {
            section: 1,
            curve: 1
        }
    );
    // Without the joins, the line is halved against the two spans: two faces.
    let curved = OpenSection::Space(SpaceSection::new(vec![
        side(c.split(0.4).unwrap().0),
        side(c.split(0.4).unwrap().1),
    ]));
    let m = made(&[
        OpenSection::Flat(level(0.0, &[[0.0, 0.0], [10.0, 0.0]])),
        curved,
    ]);
    assert_eq!(counts(&m.body).0[0], 2);
}

/// Fewer than two sections, a section in space with no curves, and a closed one are refused by
/// name, as the application refuses a closed section.
#[test]
fn closed_empty_or_lone_sections_are_refused() {
    let flat = OpenSection::Flat(level(0.0, &[[0.0, 0.0], [10.0, 0.0]]));
    assert_eq!(
        refused(core::slice::from_ref(&flat)),
        LoftRefusal::TooFewSections { count: 1 }
    );
    assert_eq!(
        refused(&[
            flat.clone(),
            OpenSection::Space(SpaceSection::new(Vec::new()))
        ]),
        LoftRefusal::Count {
            section: 1,
            count: 0
        }
    );
    let ring = space(&[
        [0.0, 0.0, 5.0],
        [10.0, 0.0, 5.0],
        [5.0, 5.0, 6.0],
        [0.0, 0.0, 5.0],
    ]);
    assert_eq!(
        refused(&[flat.clone(), ring]),
        LoftRefusal::SectionClosed { section: 1 }
    );
    let gap = OpenSection::Space(SpaceSection::new(vec![
        line([0.0, 0.0, 5.0], [5.0, 0.0, 5.0]),
        line([5.0, 1.0, 5.0], [10.0, 0.0, 5.0]),
    ]));
    assert_eq!(
        refused(&[flat, gap]),
        LoftRefusal::Gap {
            section: 1,
            curve: 0
        }
    );
}

/// A curve of a section in space that is one point within the resolution is left out (PF5494,
/// SolidCraft's Surface Loft test `..._without_rails_follows_them_exactly`, "Stepped"): a line
/// in y = 100 along x from 0 to 10, a piece 1e-6 long rising at x = 10, and a line falling back
/// to z = 0 at x = 20, lofted to the line 30 higher drawn the other way. The piece's ends are
/// one place at the resolution (1e-5), so the section runs on from the first line to the last
/// as two lines meeting within it do, and the loft is the one through those two lines: flat
/// walls in y = 100, one plane, of the 20 · 30 rectangle less at most what the fall leaves
/// under it (the triangle 10 · 1e-6 / 2, the pin's 599.999995; the fall's start is one place
/// with the first line's end, so scx's wall is the whole rectangle, 600, within 5e-6 of it).
/// Before, the piece was refused as degenerate (the pin skins it as a strip of its own,
/// narrower than the resolution).
#[test]
fn a_curve_in_space_that_is_one_point_within_the_resolution_is_left_out() {
    let step = [
        [0.0, 100.0, 0.0],
        [10.0, 100.0, 0.0],
        [10.0, 100.0, 1e-6],
        [20.0, 100.0, 0.0],
    ];
    let back = [[20.0, 100.0, 30.0], [0.0, 100.0, 30.0]];
    let m = made(&[space(&step), space(&back)]);
    // The walls run on into each other: one face, a plane in y = 100; the piece (curve 1)
    // is the source of none.
    assert_eq!(counts(&m.body).0[0], 1);
    for f in m.body.faces() {
        let Surface::Plane(p) = f.surface() else {
            panic!("not a plane: {:?}", f.surface());
        };
        let n: Vec3 = *p.frame().z();
        assert!(n.y.abs() > 1.0 - 1e-12, "{n:?}");
        assert!((p.frame().origin().y - 100.0).abs() < 1e-9);
    }
    let named: Vec<(usize, usize)> = sources(&m).concat();
    assert!(
        named.contains(&(0, 0)) && named.contains(&(0, 2)),
        "{named:?}"
    );
    assert!(!named.contains(&(0, 1)), "{named:?}");
    // The same sheet as the section given without the piece: the lines meet within 1e-6.
    let without = OpenSection::Space(SpaceSection::new(vec![
        line(step[0], step[1]),
        line(step[2], step[3]),
    ]));
    let want = made(&[without, space(&back)]);
    near(area_of(&m.body), area_of(&want.body), 1e-12);
    // The rectangle 20 · 30 less at most the triangle under the fall, 10 · 1e-6 / 2.
    let a = area_of(&m.body);
    assert!(
        (600.0 - 5e-6 * (1.0 + 1e-6)..=600.0 * (1.0 + 1e-12)).contains(&a),
        "{a}"
    );

    // Every curve one point, the section not: nothing is left to loft.
    let dust = OpenSection::Space(SpaceSection::new(
        (0..4)
            .map(|i| {
                let x = f64::from(i) * 8e-6;
                line([x, 0.0, 5.0], [x + 8e-6, 0.0, 5.0])
            })
            .collect(),
    ));
    let flat = OpenSection::Flat(level(0.0, &[[0.0, 0.0], [10.0, 0.0]]));
    assert_eq!(
        refused(&[flat, dust]),
        LoftRefusal::Degenerate {
            section: 1,
            segment: 0
        }
    );
}

fn at(segment: usize, fraction: f64) -> SectionPoint {
    SectionPoint { segment, fraction }
}

/// Solidcore's `a_point_is_paired_as_the_loft_pairs_it` (#36133). Zig-zags A of two lines and B of
/// three: A's last (as long as its first) is halved at (15, 0, 1), so B's (20, 20, 0) pairs with
/// that. Half way along B's last line, (25, 20, 1), lies half way along A's last half, at three
/// quarters of its second line, (17.5, 0, 0.5). B drawn from its far end pairs alike.
#[test]
fn a_point_is_paired_as_the_loft_pairs_it() {
    let doc = cx_doc();
    let a = [[0.0, 0.0, 0.0], [10.0, 0.0, 2.0], [20.0, 0.0, 0.0]];
    let b = [
        [0.0, 20.0, 0.0],
        [10.0, 20.0, 2.0],
        [20.0, 20.0, 0.0],
        [30.0, 20.0, 2.0],
    ];
    let mut back = b;
    back.reverse();
    for (b, segment) in [(b, 2), (back, 0)] {
        let both = [space(&a), space(&b)];
        let mut held = PlainCx::new();
        let mut paired =
            |p| loft_open_space_paired_points(&both, 1, p, &mut held.cx(&doc)).map(Option::unwrap);
        let pair = paired(at(segment, 0.5)).unwrap();
        assert_eq!(
            (pair[0].segment, pair[1]),
            (1, at(segment, 0.5)),
            "{pair:?}"
        );
        assert!((pair[0].fraction - 0.75).abs() < 1e-12, "{pair:?}");
        for off in [at(7, 0.5), at(0, f64::NAN)] {
            assert!(matches!(
                paired(off),
                Err(MakeError::Loft(LoftError::Refused(
                    LoftRefusal::PointOffSection { section: 1 }
                )))
            ));
        }
    }
    // A planar section among them: (5, 0, 0), half way along its first line, against A's.
    let flat = OpenSection::Flat(level(-5.0, &[[0.0, 0.0], [10.0, 0.0], [20.0, 0.0]]));
    let both = [flat, space(&a)];
    let pair = loft_open_space_paired_points(&both, 1, at(0, 0.5), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .unwrap();
    assert_eq!(pair[0].segment, 0);
    assert!((pair[0].fraction - 0.5).abs() < 1e-12, "{pair:?}");
}

/// Under a resolution of 1e-3 a section's lines may end 8e-4 apart, and the skin's curve goes
/// through the middle of that gap, 4e-4 from both: twice what a point 20.6 from the origin may be
/// off its curve (1e-5 of that, 2.1e-4). So the joint is paired with no point there, from
/// either section; the section's end, where the skin is on the line, is, and so is the joint of
/// lines that meet.
#[test]
fn a_point_is_not_paired_with_one_off_its_sections_curves() {
    let doc = Document::with_resolution(Resolution::new(Length::from_mm(1e-3)).unwrap());
    let own = space(&[[0.0; 3], [5.0, 0.0, 0.0], [10.0, 0.0, 0.0]]);
    let other = |z: f64| {
        let first = line([0.0, 20.0, 0.0], [5.0, 20.0, 0.0]);
        let last = line([5.0, 20.0, z], [10.0, 20.0, 0.0]);
        [
            own.clone(),
            OpenSection::Space(SpaceSection::new(vec![first, last])),
        ]
    };
    let paired = |both: &[OpenSection], section, p| {
        loft_open_space_paired_points(both, section, p, &mut PlainCx::new().cx(&doc)).unwrap()
    };
    let gap = other(8e-4);
    for section in [0, 1] {
        assert_eq!(paired(&gap, section, at(0, 1.0)), None);
        assert!(paired(&gap, section, at(0, 0.0)).is_some());
    }
    let pair = paired(&other(0.0), 0, at(0, 1.0)).unwrap();
    assert!(
        pair[1].segment == 0 && (pair[1].fraction - 1.0).abs() < 1e-9,
        "{pair:?}"
    );
}

/// Solidcore's `a_curves_fraction_nearest_a_point_is_its_points_inverse` (#36133). A curve drawn as
/// two lines, (0, 0, 0) to (10, 0, 0) to (10, 10, 0): the point (5, 3, 0) is nearest the first's
/// middle, fraction 0.5 x 1/2 = 0.25, 3 away; (12, 7.5, 0) the second's three quarters,
/// (1 + 0.75) / 2 = 0.875, 2 away; the end is 1. Each fraction's point is the point again.
#[test]
fn a_curves_fraction_nearest_a_point_is_its_points_inverse() {
    let doc = cx_doc();
    let sides = open(&[[0.0; 3], [10.0, 0.0, 0.0], [10.0, 10.0, 0.0]]);
    let mut held = PlainCx::new();
    for (p, want, gap) in [
        ([5.0, 3.0, 0.0], 0.25, 3.0),
        ([12.0, 7.5, 0.0], 0.875, 2.0),
        ([10.0, 10.0, 0.0], 1.0, 0.0),
    ] {
        let p = Point3::from_array(p);
        let (f, d) = space_profile_fraction(&sides, p, &mut held.cx(&doc))
            .unwrap()
            .unwrap();
        assert!(
            (f - want).abs() < 1e-12 && (d - gap).abs() < 1e-12,
            "{f} {d}"
        );
        let back = space_profile_point(&sides, f).unwrap();
        assert!(back.distance(p) <= gap + 1e-12);
    }
    // Three quarters of the unit circle from (0, -1): its point at (0, 1) is two thirds along.
    let round =
        Curve::Circle(Circle::new(Frame::WORLD, Length::from_mm(1.0), Sense::Forward).unwrap());
    let turn = core::f64::consts::FRAC_PI_2;
    let arc = PatchSide::new(round, Extent1d::new(-turn, 2.0 * turn).unwrap());
    let on = Point3::new(0.0, 2.0, 0.0);
    let (f, d) = space_profile_fraction(&[arc], on, &mut held.cx(&doc))
        .unwrap()
        .unwrap();
    assert!(
        (f - 2.0 / 3.0).abs() < 1e-12 && (d - 1.0).abs() < 1e-12,
        "{f} {d}"
    );
    let none = space_profile_fraction(&[], on, &mut held.cx(&doc)).unwrap();
    assert!(none.is_none());
    let nowhere = Point3::new(f64::NAN, 0.0, 0.0);
    assert!(space_profile_fraction(&sides, nowhere, &mut held.cx(&doc)).is_err());
}

/// A degree-one curve along x through `x` at the knots given.
fn along_x(knots: &[f64], x: &[f64]) -> PatchSide {
    let ends = [knots[0], knots[knots.len() - 1]];
    let points = x.iter().map(|&x| [x, 0.0, 0.0]).collect();
    let knots = KnotVector::new(1, knots.to_vec()).unwrap();
    let curve = NurbsCurve::<3>::new(knots, points, None).unwrap();
    PatchSide::new(
        Curve::Nurbs(curve.into()),
        Extent1d::new(ends[0], ends[1]).unwrap(),
    )
}

/// A point is given by a number only where that number reads back as the point, and the distance
/// is that of the point it reads as. All on the x axis, `e = 2^-62`.
///
/// - A line from -10 to 0, then a curve whose first 10 mm are a knot span of `e`: 5 is `e / 2`
///   along the second, which `(1 + e / 2) / 2` rounds to the joint, 5 mm away, and the next
///   double is past the span. The curve and its own fraction still name it.
/// - The span of `e` at the middle of one curve's interval: no fraction of that names 5 either.
/// - A span of 1/8 in both places: named, read back and 0 away.
/// - The joint of two lines is the second's start by the reading rule; where the lines end 1/2 mm
///   apart, the first's end is named by a number just before it, and not taken for the other.
#[test]
fn a_fraction_is_given_only_where_it_reads_back_as_the_point() {
    let doc = cx_doc();
    let mut held = PlainCx::new();
    let e = 1.0 / f64::from(1u32 << 31) / f64::from(1u32 << 31);
    let line = || along_x(&[0.0, 0.0, 1.0, 1.0], &[-10.0, 0.0]);
    let on = |x: f64| Point3::new(x, 0.0, 0.0);
    let not_held = |e: MakeError, at: usize| {
        let MakeError::Loft(LoftError::Refused(LoftRefusal::PointNotHeld {
            section: 0,
            segment,
        })) = e
        else {
            panic!("{e:?}")
        };
        assert_eq!(segment, at);
    };
    let second = |e: f64| along_x(&[0.0, 0.0, e, 1.0, 1.0], &[0.0, 10.0, 20.0]);
    let whole = |e: f64| along_x(&[-1.0, -1.0, 0.0, e, 1.0, 1.0], &[-10.0, 0.0, 10.0, 20.0]);

    let two = vec![line(), second(e)];
    not_held(
        space_profile_fraction(&two, on(5.0), &mut held.cx(&doc)).unwrap_err(),
        1,
    );
    let section = SpaceSection::new(two);
    let (at, gap) = space_section_point(&section, 0, on(5.0), &mut held.cx(&doc))
        .unwrap()
        .unwrap();
    assert!(
        at.segment == 1 && at.fraction == e / 2.0 && gap == 0.0,
        "{at:?} {gap}"
    );

    let one = vec![whole(e)];
    not_held(
        space_profile_fraction(&one, on(5.0), &mut held.cx(&doc)).unwrap_err(),
        0,
    );
    let section = SpaceSection::new(one);
    not_held(
        space_section_point(&section, 0, on(5.0), &mut held.cx(&doc)).unwrap_err(),
        0,
    );

    for (sides, want) in [
        (vec![line(), second(0.125)], (1.0 + 0.0625) / 2.0),
        (vec![whole(0.125)], (1.0 + 0.0625) / 2.0),
    ] {
        let (f, gap) = space_profile_fraction(&sides, on(5.0), &mut held.cx(&doc))
            .unwrap()
            .unwrap();
        assert!((f - want).abs() < 1e-15 && gap < 1e-12, "{f} {gap}");
        assert!(space_profile_point(&sides, f).unwrap().distance(on(5.0)) < 1e-12);
    }

    for (start, x) in [(0.0, 0.0), (0.5, 0.0), (0.5, 0.5)] {
        let sides = [line(), along_x(&[0.0, 0.0, 1.0, 1.0], &[start, 10.0])];
        let (f, gap) = space_profile_fraction(&sides, on(x), &mut held.cx(&doc))
            .unwrap()
            .unwrap();
        let back = space_profile_point(&sides, f).unwrap();
        assert!((f - 0.5).abs() < 1e-15 && gap < 1e-12, "{f} {gap}");
        assert!(back.distance(on(x)) < 1e-12, "{back:?} for {x}");
    }
}

/// The point of a conic's interval nearest a point can lie between its ends though the whole
/// curve's nearest point is off the interval.
///
/// - The upper half of the ellipse (4 cos t, sin t) from (0, -1/4): with `s = sin t` the squared
///   distance is `16 (1 - s^2) + (s + 1/4)^2`, concave in `s`, so least at an end of [0, 1]:
///   `s = 1`, the top, 5/4 away, against `sqrt(16 + 1/16)` at the interval's ends. The whole
///   ellipse's is the bottom.
/// - The parabola `y = x^2 / 4` from (1/10, 3): the distance is stationary where
///   `x^3 / 8 - x / 2 - 1/10 = 0`, near 2.09 (the whole curve's), -0.20 (a greatest) and -1.89.
///   Cut to `x` from -4 to 1/2 it is the last, 2.90 away, against 2.96 at the end at 1/2.
/// - The branch (cosh t, sinh t) from (4, 1/10): stationary where
///   `2 cosh t sinh t = 4 sinh t + cosh t / 10`; cut to `t` from -3 to 0, the negative root.
#[test]
fn the_nearest_point_of_a_trimmed_conic_can_be_a_foot_of_its_own() {
    let doc = cx_doc();
    let mm = Length::from_mm;
    let near = |curve: Curve, [a, b]: [f64; 2], p: [f64; 3]| {
        let side = PatchSide::new(curve, Extent1d::new(a, b).unwrap());
        let p = Point3::from_array(p);
        let (f, d) = space_profile_fraction(
            core::slice::from_ref(&side),
            p,
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .unwrap();
        let q = side.curve.point(a + (b - a) * f);
        assert!((q.distance(p) - d).abs() < 1e-12);
        // No point of the interval is nearer.
        for i in 0..=4000 {
            let t = a + (b - a) * f64::from(i) / 4000.0;
            let there = side.curve.point(t).distance(p);
            assert!(d <= there + 1e-11, "{there} at {t}, against {d} at {f}");
        }
        (f, d, q)
    };
    let ellipse = Ellipse::new(Frame::WORLD, mm(4.0), mm(1.0), Sense::Forward).unwrap();
    let (f, d, _) = near(
        Curve::Ellipse(ellipse),
        [0.0, core::f64::consts::PI],
        [0.0, -0.25, 0.0],
    );
    assert!(
        (f - 0.5).abs() < 1e-9 && (d - 1.25).abs() < 1e-12,
        "{f} {d}"
    );
    // Its axis (the frame's x) along +y and the frame's y along +x: (2 t, t^2).
    let up = Frame::new(Point3::ORIGIN, -Vec3::Z, Vec3::Y).unwrap();
    let parabola = Curve::Parabola(Parabola::new(up, mm(1.0), Sense::Forward).unwrap());
    assert!(parabola.point(1.0).distance(Point3::new(2.0, 1.0, 0.0)) < 1e-12);
    let (_, _, Point3 { x, .. }) = near(parabola, [-2.0, 0.25], [0.1, 3.0, 0.0]);
    assert!(
        (x * x * x / 8.0 - x / 2.0 - 0.1).abs() < 1e-7 && x < -1.5,
        "{x}"
    );
    let branch = Hyperbola::new(Frame::WORLD, mm(1.0), mm(1.0), Sense::Forward).unwrap();
    let (_, _, q) = near(Curve::Hyperbola(branch), [-3.0, 0.0], [4.0, 0.1, 0.0]);
    assert!(
        (2.0 * q.x * q.y - 4.0 * q.y - 0.1 * q.x).abs() < 1e-7 && q.y < -1.0,
        "{q:?}"
    );
}

/// Four polynomials of degree two, `c[0] + c[1] t + c[2] t^2` each: x, y, z and the weight.
type Quadratic = [[f64; 3]; 4];
/// Two curves end to end at a height, each with where its range of length 1 starts.
type Meeting<'a> = &'a dyn Fn(f64) -> [(Quadratic, f64); 2];

/// The curve `q` over `[a, a + 1]` on knots that go on past both ends, so that it ends at none of
/// its control points: they are its blossoms at neighbouring knots. And over the same range on the
/// end knots alone, its clamped twin.
fn past_its_ends(q: Quadratic, a: f64) -> [NurbsCurve<3>; 2] {
    let b = a + 1.0;
    [
        [a - 1.0, a - 0.5, a, b, b + 0.5, b + 1.0],
        [a, a, a, b, b, b],
    ]
    .map(|knots| {
        let at = |i: usize| {
            let (s, t) = (knots[i], knots[i + 1]);
            q.map(|c| c[0] + c[1] * (s + t) / 2.0 + c[2] * s * t)
        };
        let h = [at(1), at(2), at(3)];
        let points = h.map(|[x, y, z, w]| [x / w, y / w, z / w]).to_vec();
        let weights = h.map(|p| p[3]).to_vec();
        let weights = weights.iter().any(|&w| w != 1.0).then_some(weights);
        let knots = KnotVector::new(2, knots.to_vec()).unwrap();
        NurbsCurve::new(knots, points, weights).unwrap()
    })
}

fn side_of(c: &NurbsCurve<3>) -> PatchSide {
    PatchSide::new(Curve::Nurbs(c.clone().into()), c.domain())
}

/// `(t, t^2, z)`.
fn parabola(z: f64) -> Quadratic {
    [
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 1.0],
        [z, 0.0, 0.0],
        [1.0, 0.0, 0.0],
    ]
}

/// Quarter `k` of the unit circle at height `z` over `[0, 1]`: the first is
/// `(1 - t^2, 2 t) / (1 + t^2)`, each next one a quarter turn on.
fn quarter(k: usize, z: f64) -> Quadratic {
    let (mut x, mut y) = ([1.0, 0.0, -1.0], [0.0, 2.0, 0.0]);
    for _ in 0..k {
        (x, y) = (y.map(|c| -c), x);
    }
    [x, y, [z, 0.0, z], [1.0, 0.0, 1.0]]
}

/// PF8088: curves that do not end at their control points meet where the curves do. Ruled straight
/// up 10 mm, the area is 10 times the length:
///
/// - two pieces of a parabola, `sqrt(17) + asinh(4) / 4`, and two quarters of a circle, pi: smooth
///   where they meet, so one wall;
/// - a parabola's piece and its mirror image in `x = 1`, `sqrt(5) + asinh(2) / 2`: a corner, so two
///   walls, though the curves are said to go on.
///
/// The clamped twins give the same.
#[test]
fn pieces_that_end_at_no_control_point_meet_where_the_curves_do() {
    let mirrored = |z: f64| {
        let [_, _, z, w] = parabola(z);
        [[0.0, 1.0, 0.0], [4.0, -4.0, 1.0], z, w]
    };
    let shapes: [(&str, f64, usize, Meeting<'_>); 3] = [
        (
            "parabola",
            17.0_f64.sqrt() + fmath::asinh(4.0) / 4.0,
            1,
            &|z| [(parabola(z), 0.0), (parabola(z), 1.0)],
        ),
        ("circle", core::f64::consts::PI, 1, &|z| {
            [(quarter(0, z), 0.0), (quarter(1, z), 0.0)]
        }),
        (
            "corner",
            5.0_f64.sqrt() + fmath::asinh(2.0) / 2.0,
            2,
            &|z| [(parabola(z), 0.0), (mirrored(z), 1.0)],
        ),
    ];
    for (what, length, walls, curves) in shapes {
        for twin in [0, 1] {
            let sides = |z: f64| -> Vec<PatchSide> {
                let both = curves(z).map(|(q, a)| past_its_ends(q, a));
                both.iter().map(|c| side_of(&c[twin])).collect()
            };
            let sheets = [None, Some(false), Some(true)].map(|joined| {
                let section = |z: f64| {
                    let s = SpaceSection::new(sides(z));
                    OpenSection::Space(match joined {
                        Some(j) => s.with_joins(vec![false, j]),
                        None => s,
                    })
                };
                made(&[section(0.0), section(10.0)])
            });
            let given = skinned(&[sides(0.0), sides(10.0)], 1);
            for m in sheets.iter().chain([&given]) {
                let want = [walls, 3 * walls + 1, 2 * walls + 2];
                assert_eq!(counts(&m.body).0, want, "{what}, twin {twin}");
                near(area_of(&m.body), 10.0 * length, 1e-9);
            }
        }
    }
}

/// PF8088: one such curve a section, alone: the sheet's corners are the curve's ends.
#[test]
fn a_lone_curve_that_ends_at_no_control_point_is_skinned_to_its_ends() {
    for twin in [0, 1] {
        let sides = |z: f64| vec![side_of(&past_its_ends(quarter(0, z), 0.0)[twin])];
        let spaced = |z: f64| OpenSection::Space(SpaceSection::new(sides(z)));
        for m in [
            made(&[spaced(0.0), spaced(10.0)]),
            skinned(&[sides(0.0), sides(10.0)], 1),
        ] {
            assert_eq!(counts(&m.body), ([1, 4, 4], 4));
            near(area_of(&m.body), 5.0 * core::f64::consts::PI, 1e-9);
        }
    }
}

/// PF8088: four quarters of a circle that end at none of their control points close round: the
/// cylinder's one wall, its seam and two rims.
#[test]
fn a_ring_of_curves_that_end_at_no_control_point_closes() {
    for twin in [0, 1] {
        let ring = |z: f64| -> Vec<PatchSide> {
            (0..4)
                .map(|k| side_of(&past_its_ends(quarter(k, z), 0.0)[twin]))
                .collect()
        };
        let m = skinned(&[ring(0.0), ring(10.0)], 1);
        assert_eq!(counts(&m.body), ([1, 3, 2], 2));
        near(area_of(&m.body), 20.0 * core::f64::consts::PI, 1e-9);
    }
}

/// PF8088, the other way round: control points that meet where the curves do not. The second piece
/// of the parabola is moved so that its first control point is the first piece's last: the curves
/// are then apart, and the section is refused.
#[test]
fn curves_apart_are_refused_though_their_control_points_meet() {
    let sides = |z: f64| {
        let [a, _] = past_its_ends(parabola(z), 0.0);
        let [b, _] = past_its_ends(parabola(z), 1.0);
        let (last, first) = (a.points()[2], b.points()[0]);
        let points = b
            .points()
            .iter()
            .map(|p| core::array::from_fn(|i| p[i] + last[i] - first[i]))
            .collect();
        let b = NurbsCurve::new(b.knot_vector().clone(), points, None).unwrap();
        assert_eq!(a.points()[2], b.points()[0]);
        vec![side_of(&a), side_of(&b)]
    };
    let gap = LoftRefusal::Gap {
        section: 0,
        curve: 0,
    };
    let spaced = |z: f64| OpenSection::Space(SpaceSection::new(sides(z)));
    assert_eq!(refused(&[spaced(0.0), spaced(10.0)]), gap);
    let free = [scx_make::loft::Leave::default(); 2];
    let sheet = loft_sheet(
        &[sides(0.0), sides(10.0)],
        1,
        free,
        &mut PlainCx::new().cx(&cx_doc()),
    );
    match sheet {
        Err(MakeError::Loft(LoftError::Refused(r))) => assert_eq!(r, gap),
        other => panic!("not refused: {other:?}"),
    }
}

/// Seven parallel lines with straight pieces between them, the sheet through itself at the second and the
/// sixth: refused where they are one line, as where they are 0.01 apart.
#[test]
fn a_sheet_through_one_line_twice_passes_through_itself() {
    let refused = |second: [f64; 2], k: f64| {
        let profile = [
            [-2.0, 1.0],
            [0.0, 0.0],
            [2.0, -1.0],
            [3.0, 0.0],
            [2.0, 1.0],
            second,
            [-2.0, -1.0],
        ];
        let sections = profile.map(|[x, z]| {
            let at = |y: f64| [x * k, y * k, z * k];
            vec![line(at(0.0), at(2.0))]
        });
        let free = [scx_make::loft::Leave::default(); 2];
        let made = loft_sheet(&sections, 1, free, &mut PlainCx::new().cx(&cx_doc()));
        match made.map(|_| ()) {
            Err(MakeError::Loft(LoftError::Refused(LoftRefusal::PassesThrough {
                place, ..
            }))) => place,
            other => panic!("{second:?} {k}: {other:?}"),
        }
    };
    for k in [1.0, 10.0] {
        for second in [[0.0, 0.0], [0.0, 0.01], [0.01, 0.0]] {
            let at = refused(second, k);
            assert!(at.x.abs().max(at.z.abs()) < 0.02 * k, "{second:?}: {at:?}");
        }
    }
}
