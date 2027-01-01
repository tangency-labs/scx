// Written for solidcorex. Apache-2.0.
//! A loft goes through its sections' curves drawn whole, however they are cut (issue 1497), circles on
//! one axis also wherever they start, and `LoftRules::as_saved` makes the loft of before.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document, EdgeShape, UseGeom};
use scx_check::{Scope, check};
use scx_curve::{Circle, Curve, Ellipse, Line};
use scx_make::PatchSide;
use scx_make::loft::{
    Leave, Loft, LoftCapped, LoftEnd, LoftError, LoftFaces, LoftRefusal, LoftRules, Section,
    SectionPoint, loft, loft_capped, loft_rails, loft_sheet_by, loft_to_point_by, loft_uncapped,
    matched_sections,
};
use scx_make::{Made, MakeError, RailFit};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_planar::Segment;
use scx_surface::Surface;

/// The rules of a new loft.
const NEW: LoftRules = LoftRules::for_new_loft();

/// The volume through circles of radius 20, 40 and 41 at heights 0, 1 and 2, spaced by height: the
/// radius is the parabola `20 + 59 t - 38 t^2` through them at `t` 0, 1/2 and 1, and
/// `2 pi` times the integral of its square over `[0, 1]` is this times `pi`.
const BY_HEIGHT: f64 = 2.0 * (400.0 + 1180.0 + 1961.0 / 3.0 - 1121.0 + 1444.0 / 5.0);

/// The volume of `body`, which the full check finds nothing against.
#[track_caller]
fn volume_of(body: &Brep) -> f64 {
    let doc = Document::default();
    let found = check(body, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    assert!(found.is_clean(), "{:?} {:?}", found.list, found.undecided);
    let accuracy = RelAccuracy::new(1e-11).unwrap();
    let mut budget = Budget::unlimited();
    let v = volume(
        body,
        accuracy,
        &mut Scratch::new(),
        &mut budget,
        &Stop::new(),
    );
    v.unwrap().value
}

fn level(z: f64) -> Frame {
    Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap()
}

/// The circle of radius `r` about the origin as arcs from each of `cuts` (degrees) to the next, or
/// whole from the only one.
fn circle(r: f64, cuts: &[f64]) -> Vec<Segment> {
    let c = Point2::ORIGIN;
    let way = |d: f64| {
        let (s, c) = fmath::sin_cos(d.to_radians());
        Vec2::new(c, s)
    };
    if let [from] = cuts {
        let from = way(*from).normalized().unwrap();
        return vec![Segment::circle_from(c, r, from, Sense::Forward)];
    }
    let next = cuts.iter().cycle().skip(1);
    cuts.iter()
        .zip(next)
        .map(|(&a, &b)| Segment::arc(c, c + way(a) * r, c + way(b) * r, Sense::Forward))
        .collect()
}

/// The three circles of the issue, each cut at its own angles.
fn three(cuts: [&[f64]; 3]) -> [Section; 3] {
    let [a, b, c] = cuts;
    [(20.0, 0.0, a), (40.0, 1.0, b), (41.0, 2.0, c)]
        .map(|(r, z, cuts)| Section::new(level(z), circle(r, cuts)))
}

fn lofted(sections: &[Section], how: &Loft) -> Brep {
    let doc = Document::default();
    loft(sections, how, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

#[track_caller]
fn near(got: f64, want: f64) {
    assert!((got - want).abs() <= 1e-9 * want, "{got} is not {want}");
}

/// Where a circle starts turned the choice between the wall spaced by the heights and the one along the
/// curves: 8743.184 started at 35, 45 or 217 degrees, 8805.675 at 0 or 90, on solidcore too.
#[test]
fn three_circles_make_one_loft_wherever_they_start() {
    for start in [0.0, 1.0, 22.5, 37.0, 45.0, 60.0, 90.0, 135.0, 217.0] {
        let first = three([&[start], &[0.0], &[0.0]]);
        near(volume_of(&lofted(&first, &Loft::new(NEW))), PI * BY_HEIGHT);
        let last = three([&[0.0], &[45.0], &[start]]);
        near(volume_of(&lofted(&last, &Loft::new(NEW))), PI * BY_HEIGHT);
    }
}

/// The same through the circles' walls alone and through the sections given curve by curve.
#[test]
fn every_loft_of_three_circles_is_the_one_through_their_curves() {
    let doc = Document::default();
    for start in [0.0, 13.0, 45.0] {
        let sections = three([&[start], &[0.0], &[0.0]]);
        let sheet =
            loft_uncapped(&sections, &Loft::new(NEW), &mut PlainCx::new().cx(&doc)).unwrap();
        let solid = lofted(&sections, &Loft::new(NEW));
        let area = |b: &Brep| {
            let accuracy = RelAccuracy::new(1e-10).unwrap();
            let mut budget = Budget::unlimited();
            scx_mass::area(b, accuracy, &mut Scratch::new(), &mut budget, &Stop::new())
                .unwrap()
                .value
        };
        let caps = PI * (20.0 * 20.0 + 41.0 * 41.0);
        near(area(&sheet.body), area(&solid) - caps);
        let given = curve_by_curve(&[start, start + 360.0]);
        let capped = loft_capped(&given, 3, NEW, &mut PlainCx::new().cx(&doc)).unwrap();
        near(volume_of(&capped.body), PI * BY_HEIGHT);
    }
}

/// The issue's circles as `loft_capped` takes them, cut at `at` (degrees), its first and last one
/// turn apart.
fn curve_by_curve(at: &[f64]) -> Vec<Vec<PatchSide>> {
    [(20.0, 0.0), (40.0, 1.0), (41.0, 2.0)]
        .map(|(r, z)| {
            let circle = Circle::new(level(z), Length::from_mm(r), Sense::Forward).unwrap();
            at.windows(2)
                .map(|w| {
                    let turn = Extent1d::new(w[0].to_radians(), w[1].to_radians()).unwrap();
                    PatchSide::new(Curve::Circle(circle), turn)
                })
                .collect()
        })
        .to_vec()
}

/// A loft saved before the rule keeps its shape: by `LoftRules::as_saved` the circles drawn from 45
/// degrees do not get the wall by the heights still. 8743.184 is solidcore's volume at the pin
/// ad0b97bd24, for the wall made again from circle to circle because the first one runs back.
#[test]
fn the_rule_of_before_gives_the_lofts_of_before() {
    let doc = Document::default();
    let drawn = Loft::new(NEW).with_rules(LoftRules::as_saved());
    let from = |start: f64| volume_of(&lofted(&three([&[start], &[0.0], &[0.0]]), &drawn));
    near(from(0.0), PI * BY_HEIGHT);
    near(from(45.0), 8_743.183_773_759);
    let given = curve_by_curve(&[45.0, 405.0]);
    let cx = &mut PlainCx::new();
    let made = loft_capped(&given, 3, LoftRules::as_saved(), &mut cx.cx(&doc)).unwrap();
    near(volume_of(&made.body), 8_743.183_773_759);
}

/// Curve by curve, a circle's quarters end at exact quarters of it wherever it starts: off by a
/// rounding in one section and not in the next, they left a sliver wall, and the loft was refused
/// at 186 of the 360 whole degrees.
#[test]
fn circles_given_curve_by_curve_may_start_anywhere() {
    let doc = Document::default();
    for start in [24.0, 33.0, 80.0, 102.0, 135.0, 217.0, 359.0] {
        let whole = curve_by_curve(&[start, start + 360.0]);
        let halves = curve_by_curve(&[start, start + 180.0, start + 360.0]);
        for given in [whole, halves] {
            let made = loft_capped(&given, 3, NEW, &mut PlainCx::new().cx(&doc)).unwrap();
            near(volume_of(&made.body), PI * BY_HEIGHT);
        }
    }
}

/// The side of a square of side 20 that starts at corner `k`: an arc 2 deep into it at its middle,
/// cut at `cuts`, shares of its sweep.
fn bent_side(k: u32, cuts: &[f64]) -> Vec<Segment> {
    // Chord 20, depth 2: radius (10^2 + 2^2) / 4 about a point as far past the side.
    let r = 26.0_f64;
    let half = fmath::asin(10.0 / r);
    let turn = |p: Vec2| (0..k).fold(p, |p, _| Vec2::new(-p.y, p.x));
    let c = turn(Vec2::new(0.0, -10.0 - 24.0));
    let at = |share: f64| {
        let (s, c1) = fmath::sin_cos(half * (2.0 * share - 1.0));
        Point2::ORIGIN + c + turn(Vec2::new(r * s, r * c1))
    };
    let ends: Vec<f64> = [0.0].iter().chain(cuts).chain(&[1.0]).copied().collect();
    let centre = Point2::ORIGIN + c;
    ends.windows(2)
        .map(|w| Segment::arc(centre, at(w[0]), at(w[1]), Sense::Reversed))
        .collect()
}

/// The square of [`bent_side`]s, started at its segment `start`.
fn bent_square(cuts: &[f64], start: usize) -> Section {
    let mut all: Vec<Segment> = (0..4).flat_map(|k| bent_side(k, cuts)).collect();
    all.rotate_left(start);
    Section::new(level(0.0), all)
}

/// The ruled skin of [`bent_square`]'s whole arcs to the circle of radius 5 at height 20,
/// integrated apart from the kernel (docs/12, `loft-changes-at-a-smooth-split`).
const BENT: f64 = 3_539.690_247_847;

fn made(sections: &[Section], how: &Loft) -> Result<Made<LoftFaces>, MakeError> {
    loft(sections, how, &mut PlainCx::new().cx(&Document::default()))
}

/// However an arc is cut, and wherever in it the section starts, the loft is the one of the whole
/// arcs. Each part keeps a face of its own, and the faces name the segments as given.
#[test]
fn arcs_drawn_in_parts_loft_as_the_whole_ones() {
    let top = || Section::new(level(20.0), circle(5.0, &[0.0]));
    for (cuts, start) in [
        (&[][..], 0),
        (&[0.5], 0),
        (&[0.5], 1),
        (&[0.3], 1),
        (&[0.2, 0.7], 0),
        (&[0.2, 0.7], 2),
    ] {
        let m = made(&[bent_square(cuts, start), top()], &Loft::new(NEW)).unwrap();
        near(volume_of(&m.body), BENT);
        let count = 4 * (cuts.len() + 1);
        assert_eq!(m.faces.walls.len(), count, "{cuts:?}");
        let mut own: Vec<usize> = m.faces.sources[0].concat();
        assert!(m.faces.sources[0].iter().all(|s| s.len() == 1));
        own.sort_unstable();
        assert_eq!(own, (0..count).collect::<Vec<_>>(), "{cuts:?} {start}");
        assert_eq!(m.faces.sources[1], vec![vec![0]; count]);
    }
    let drawn = Loft::new(NEW).with_rules(LoftRules::as_saved());
    let split = made(&[bent_square(&[0.5], 0), top()], &drawn).unwrap();
    near(volume_of(&split.body), 3_548.631_142);
}

/// Circles spaced by chord length, which the cuts moved before: as whole ones, for any cut of any.
/// A face ends at each cut.
#[test]
fn cut_circles_loft_as_whole_ones() {
    let rs = [(20.0, 0.0), (24.0, 10.0), (21.0, 25.0)];
    let sections = |cuts: [&[f64]; 3]| {
        let mut cuts = cuts.into_iter();
        rs.map(|(r, z)| Section::new(level(z), circle(r, cuts.next().unwrap())))
    };
    let whole = made(&sections([&[0.0], &[0.0], &[0.0]]), &Loft::new(NEW)).unwrap();
    let whole = volume_of(&whole.body);
    let (none, halves, uneven): (&[f64], &[f64], &[f64]) =
        (&[0.0], &[45.0, 225.0], &[10.0, 50.0, 200.0]);
    for (cuts, walls) in [
        ([halves, none, none], 2),
        ([halves, halves, halves], 2),
        ([uneven, none, none], 3),
        ([uneven, uneven, uneven], 3),
        // The first circle starts at 0, where its seam stays an edge.
        ([none, halves, none], 3),
        ([none, none, uneven], 4),
        ([halves, uneven, none], 5),
    ] {
        let m = made(&sections(cuts), &Loft::new(NEW)).unwrap();
        near(volume_of(&m.body), whole);
        assert_eq!(m.faces.walls.len(), walls, "{cuts:?}");
        for (k, (own, cuts)) in m.faces.sources.iter().zip(cuts).enumerate() {
            let mut named: Vec<usize> = own.concat();
            named.sort_unstable();
            named.dedup();
            assert_eq!(named, (0..cuts.len()).collect::<Vec<_>>(), "section {k}");
            assert!(own.iter().all(|f| f.len() == 1), "section {k}: {own:?}");
        }
    }
}

/// A connector on a part of an arc is at the same place of the whole one.
#[test]
fn a_connector_on_a_part_of_an_arc_stays_where_it_is() {
    let on = |segment: usize, fraction: f64| SectionPoint { segment, fraction };
    let top = || Section::new(level(20.0), circle(5.0, &[0.0]));
    let with = |cuts: &[f64], at: SectionPoint| {
        let how = Loft::new(NEW).with_connectors(vec![vec![at, on(0, 0.7)]]);
        volume_of(&made(&[bent_square(cuts, 0), top()], &how).unwrap().body)
    };
    let whole = with(&[], on(0, 0.65));
    assert!((whole - BENT).abs() > 1.0, "the connector moves the loft");
    near(with(&[0.5], on(1, 0.3)), whole);
    near(with(&[0.2, 0.7], on(1, 0.9)), whole);
    near(with(&[0.65], on(0, 1.0)), whole);
    near(with(&[0.65], on(1, 0.0)), whole);
}

/// A connector off its segment is refused as it is on a whole arc, though the place would be on the
/// whole of it.
#[test]
fn a_connector_past_the_end_of_a_part_is_refused() {
    let top = || Section::new(level(20.0), circle(5.0, &[0.0]));
    for fraction in [1.5, -0.25, f64::NAN] {
        let at = SectionPoint {
            segment: 1,
            fraction,
        };
        let up = SectionPoint {
            segment: 0,
            fraction: 0.7,
        };
        let how = Loft::new(NEW).with_connectors(vec![vec![at, up]]);
        for cuts in [&[][..], &[0.5], &[0.2, 0.7]] {
            let refused = made(&[bent_square(cuts, 0), top()], &how).unwrap_err();
            assert!(
                matches!(
                    refused,
                    MakeError::Loft(LoftError::Refused(LoftRefusal::ConnectorOffSection { .. }))
                ),
                "{cuts:?} {fraction}: {refused:?}"
            );
        }
    }
}

/// Arcs of two circles stay two, smooth as they meet: an oval of four arcs is the loft of before.
#[test]
fn arcs_of_different_circles_stay_apart() {
    // Ends of radius 5 about (+-15, 0) and sides of radius 25 about (0, -+15): 15^2 + 15^2 is not
    // 20^2, so the sides are centred where the circles touch, 20 from each end's centre.
    let h = 175.0_f64.sqrt();
    let oval = |r: f64, z: f64| {
        let ends = [Point2::new(15.0, 0.0), Point2::new(-15.0, 0.0)];
        let sides = [Point2::new(0.0, -h), Point2::new(0.0, h)];
        let touch = |e: Point2, s: Point2| e + (e - s) * (r / 20.0);
        let [e, w] = ends;
        let [below, above] = sides;
        let [ne, nw, sw, se] = [
            touch(e, below),
            touch(w, below),
            touch(w, above),
            touch(e, above),
        ];
        Section::new(
            level(z),
            vec![
                Segment::arc(e, se, ne, Sense::Forward),
                Segment::arc(below, ne, nw, Sense::Forward),
                Segment::arc(w, nw, sw, Sense::Forward),
                Segment::arc(above, sw, se, Sense::Forward),
            ],
        )
    };
    let sections = [oval(5.0, 0.0), oval(3.0, 12.0)];
    let new = made(&sections, &Loft::new(NEW)).unwrap();
    let old = made(&sections, &Loft::new(NEW).with_rules(LoftRules::as_saved()));
    let old = old.unwrap();
    assert_eq!(
        volume_of(&new.body).to_bits(),
        volume_of(&old.body).to_bits()
    );
    assert_eq!(new.faces, old.faces);
}

/// To a point, the arcs of a circle and of half an ellipse may be cut anywhere: the volume is a
/// third of the section's area times the height.
#[test]
fn sections_in_parts_loft_to_a_point_as_whole_ones() {
    let doc = Document::default();
    let apex = Point3::new(0.0, 0.0, 9.0);
    let half_ellipse = |cuts: &[f64]| {
        let at = |t: f64| {
            let (s, c) = fmath::sin_cos(PI * t);
            Point2::new(6.0 * c, 4.0 * s)
        };
        let ends: Vec<f64> = [0.0].iter().chain(cuts).chain(&[1.0]).copied().collect();
        let major = Vec2::new(6.0, 0.0);
        let mut out: Vec<Segment> = ends
            .windows(2)
            .map(|w| {
                let ends = [at(w[0]), at(w[1])];
                Segment::ellipse(Point2::ORIGIN, major, 4.0 / 6.0, ends, Sense::Forward)
            })
            .collect();
        out.push(Segment::line(at(1.0), at(0.0)));
        out
    };
    for (of, walls, area) in [
        (circle(5.0, &[30.0, 100.0, 290.0]), 3, PI * 25.0),
        (half_ellipse(&[]), 2, PI * 12.0),
        (half_ellipse(&[0.35]), 3, PI * 12.0),
    ] {
        let of = Section::new(level(0.0), of);
        let m = loft_to_point_by(
            &[of],
            apex,
            LoftEnd::Free,
            NEW,
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap();
        near(volume_of(&m.body), 3.0 * area);
        assert_eq!(m.faces.walls.len(), walls);
        let own = &m.faces.sources[0];
        assert_eq!(own.concat(), (0..walls).collect::<Vec<_>>());
    }
}

/// The match gives the whole arcs, each with the segments it was drawn in.
#[test]
fn matched_sections_run_along_whole_arcs() {
    let sections = [
        bent_square(&[0.3], 0),
        Section::new(level(20.0), circle(5.0, &[0.0])),
    ];
    let doc = Document::default();
    let of = |how: &Loft| {
        let m = matched_sections(&sections, how, &[], &mut PlainCx::new().cx(&doc)).unwrap();
        m[0].sources.clone()
    };
    let whole = vec![vec![0, 1], vec![2, 3], vec![4, 5], vec![6, 7]];
    assert_eq!(of(&Loft::new(NEW)), whole);
    let drawn = of(&Loft::new(NEW).with_rules(LoftRules::as_saved()));
    assert_eq!(drawn, (0..8).map(|i| vec![i]).collect::<Vec<_>>());
}

/// What is wrong with a section names its segment as given, past arcs drawn in parts.
#[test]
fn a_gap_past_an_arc_in_parts_is_named_as_given() {
    let mut open = bent_square(&[0.5], 0);
    let Some(Segment::Arc { start, .. }) = open.segments.get_mut(6) else {
        panic!("no arc");
    };
    start.y += 1.0;
    let sections = [open, Section::new(level(20.0), circle(5.0, &[0.0]))];
    let refused = made(&sections, &Loft::new(NEW));
    assert!(
        matches!(
            refused,
            Err(MakeError::Loft(LoftError::Refused(LoftRefusal::Open {
                section: 0,
                segment: 5
            })))
        ),
        "{refused:?}"
    );
}

/// Along the circle of radius `r` about `at`, level and `flat` along y, from each of `cuts`
/// (degrees) to the next.
fn ring(at: Point3, r: f64, flat: f64, cuts: &[f64]) -> Vec<PatchSide> {
    let frame = Frame::new(at, Vec3::Z, Vec3::X).unwrap();
    let [x, y] = [r, r * flat].map(Length::from_mm);
    let curve = if flat == 1.0 {
        Curve::Circle(Circle::new(frame, x, Sense::Forward).unwrap())
    } else {
        Curve::Ellipse(Ellipse::new(frame, x, y, Sense::Forward).unwrap())
    };
    let on = |a: f64, b: f64| Extent1d::new(a.to_radians(), b.to_radians()).unwrap();
    let side = |w: &[f64]| PatchSide::new(curve.clone(), on(w[0], w[1]));
    cuts.windows(2).map(side).collect()
}

/// Along the line from `a` to `b`, cut at `cuts`, shares of it.
fn straight(a: Point3, b: Point3, cuts: &[f64]) -> Vec<PatchSide> {
    let at = |t: f64| a + (b - a) * t;
    let side = |w: &[f64]| {
        let line = Line::through(at(w[0]), at(w[1])).unwrap();
        PatchSide::new(Curve::Line(line), Extent1d::new(0.0, 1.0).unwrap())
    };
    cuts.windows(2).map(side).collect()
}

fn capped(sections: &[Vec<PatchSide>], degree: usize, rule: LoftRules) -> Made<LoftCapped> {
    let doc = Document::default();
    loft_capped(sections, degree, rule, &mut PlainCx::new().cx(&doc)).unwrap()
}

/// The curves of section `section` a loft's walls name, in order.
fn named(made: &Made<LoftCapped>, section: usize) -> Vec<usize> {
    let sources = made.faces.walls.iter().flat_map(|w| &w.sources);
    let own = sources.filter(|s| s.section == section).map(|s| s.curve);
    let mut own: Vec<usize> = own.collect();
    own.sort_unstable();
    own
}

/// Sections given curve by curve that are circles all round are the circles, wherever each is cut
/// and the other way round too: the three of the issue, and a frustum and a cone, whose volumes are
/// `pi h / 3 (R^2 + R r + r^2)`. Cut a quarter turn apart they were twisted into a waist.
#[test]
fn circles_given_in_parts_loft_as_the_whole_ones() {
    let at = |z: f64| Point3::new(0.0, 0.0, z);
    let cuts = [
        [0.0, 180.0, 360.0],
        [40.0, 220.0, 400.0],
        [90.0, 270.0, 450.0],
        [10.0, 50.0, 370.0],
        [217.0, 307.0, 577.0],
    ];
    for a in cuts {
        for b in cuts {
            let three = [(20.0, 0.0, a), (40.0, 1.0, b), (41.0, 2.0, a)];
            let three = three.map(|(r, z, cuts)| ring(at(z), r, 1.0, &cuts));
            let m = capped(&three, 3, NEW);
            near(volume_of(&m.body), PI * BY_HEIGHT);
            assert_eq!(m.body.faces().count(), 3);
            assert_eq!([0, 1, 2].map(|k| named(&m, k)), [[0, 1]; 3].map(Vec::from));

            let frustum = [ring(at(0.0), 10.0, 1.0, &a), ring(at(9.0), 4.0, 1.0, &b)];
            let want = PI * 9.0 / 3.0 * (100.0 + 40.0 + 16.0);
            near(volume_of(&capped(&frustum, 1, NEW).body), want);
            let back = frustum.clone().map(|mut s| {
                s.reverse();
                s.iter().map(reversed).collect::<Vec<_>>()
            });
            near(volume_of(&capped(&back, 1, NEW).body), want);
            let tip = ring(at(9.0), 1e-7, 1.0, &b);
            let cone = [ring(at(0.0), 10.0, 1.0, &a), tip];
            let m = capped(&cone, 1, NEW);
            near(volume_of(&m.body), PI * 9.0 / 3.0 * 100.0);
        }
    }
    // The rule of before pairs the halves as they were given, a quarter turn apart.
    let twisted = [
        ring(at(0.0), 10.0, 1.0, &cuts[0]),
        ring(at(9.0), 4.0, 1.0, &cuts[2]),
    ];
    let before = volume_of(&capped(&twisted, 1, LoftRules::as_saved()).body);
    assert!(before < 0.9 * PI * 468.0, "{before}");
}

/// The side along a circle run the other way.
fn reversed(s: &PatchSide) -> PatchSide {
    let Curve::Circle(c) = &s.curve else {
        unreachable!()
    };
    PatchSide::new(Curve::Circle(c.reversed()), s.interval.negated())
}

/// Ellipses all round, copies of one another in proportion: the elliptic frustum, `flat` times the
/// round one, cut the same way or another.
#[test]
fn ellipses_given_in_parts_loft_as_the_whole_ones() {
    let at = |z: f64| Point3::new(0.0, 0.0, z);
    let flat = 0.4;
    for cuts in [[0.0, 180.0, 360.0], [30.0, 170.0, 390.0]] {
        let given = [
            ring(at(0.0), 10.0, flat, &cuts),
            ring(at(9.0), 4.0, flat, &cuts),
        ];
        let m = capped(&given, 1, NEW);
        near(volume_of(&m.body), flat * PI * 468.0);
        assert_eq!(m.body.faces().count(), 3);
    }
}

/// A half disc of radius 10 to a lens at height 10: a half circle over a line 16 long, and the
/// diameter over an arc. Both arcs and the line cut at one share are one column, the loft of the
/// whole ones, wherever in it the sections start.
#[test]
fn arcs_cut_at_one_share_loft_as_the_whole_ones() {
    let lens = |cuts: &[f64], start: usize| {
        let turned: Vec<f64> = cuts.iter().map(|t| 180.0 * t).collect();
        let p = Point3::new;
        let mut low = ring(Point3::ORIGIN, 10.0, 1.0, &turned);
        low.extend(straight(p(-10.0, 0.0, 0.0), p(10.0, 0.0, 0.0), &[0.0, 1.0]));
        let mut high = straight(p(8.0, 4.0, 10.0), p(-8.0, 4.0, 10.0), cuts);
        let rise = fmath::atan(0.5).to_degrees();
        let under = [180.0 - rise, 360.0 + rise];
        high.extend(ring(p(0.0, 0.0, 10.0), 80.0_f64.sqrt(), 1.0, &under));
        low.rotate_left(start);
        high.rotate_left(start);
        [low, high]
    };
    let whole = capped(&lens(&[0.0, 1.0], 0), 1, NEW);
    let want = volume_of(&whole.body);
    near(want, 1_605.835_741_128);
    for (cuts, starts) in [
        (&[0.0, 0.5, 1.0][..], 3),
        (&[0.0, 0.25, 1.0], 3),
        (&[0.0, 0.1, 1.0], 3),
        (&[0.0, 0.1, 0.35, 0.8, 1.0], 5),
    ] {
        for start in 0..starts {
            let given = lens(cuts, start);
            let m = capped(&given, 1, NEW);
            near(volume_of(&m.body), want);
            assert_eq!(m.body.faces().count(), whole.body.faces().count());
            let all: Vec<usize> = (0..given[0].len()).collect();
            for section in 0..2 {
                let mut own = named(&m, section);
                own.dedup();
                assert_eq!(own, all, "{cuts:?} {start}");
            }
        }
    }
    let before = volume_of(&capped(&lens(&[0.0, 0.25, 1.0], 0), 1, LoftRules::as_saved()).body);
    assert!((before - 1_606.415_804).abs() < 1e-5, "{before}");
}

/// A strip between an arc of 200 degrees and one of 80 above it: a third of the way along the one
/// goes to a third of the way along the other, where the faces meet. By each arc's own spline form
/// it went beside it.
#[test]
fn arcs_of_other_sweeps_are_paired_by_their_shares() {
    let (low, high) = ([-100.0, 100.0], [-40.0, 40.0]);
    let sections = [
        ring(Point3::ORIGIN, 10.0, 1.0, &low),
        ring(Point3::new(0.0, 0.0, 10.0), 6.0, 1.0, &high),
    ];
    let doc = Document::default();
    // How far the corner of a face nearest each third of each arc is from it, at most.
    let gap = |rule| {
        let how = [Leave::default(); 2];
        let made = loft_sheet_by(&sections, 1, how, rule, &mut PlainCx::new().cx(&doc));
        let body = made.unwrap().body;
        let off = |r: f64, [from, to]: [f64; 2], z: f64, share: f64| {
            let (s, c) = fmath::sin_cos((from + (to - from) * share).to_radians());
            let at = Point3::new(r * c, r * s, z);
            let far = body.vertices().map(|v| v.point().distance(at));
            far.fold(f64::INFINITY, f64::min)
        };
        let thirds = [1.0 / 3.0, 2.0 / 3.0];
        let each = thirds.map(|t| off(10.0, low, 0.0, t).max(off(6.0, high, 10.0, t)));
        each[0].max(each[1])
    };
    assert!(gap(NEW) < 1e-9);
    assert!(gap(LoftRules::as_saved()) > 1e-2);
}

/// Cut at other shares the caller pairs the places it cut at: they keep their columns, and in each
/// the arcs are paired by their spans of equal turn. Quarters of a circle of radius 10 go to an
/// eighth and three eighths of one of radius 6: 994.780469446 through the arcs' rational spans, one
/// in the first column and two in the second, integrated apart from the kernel. Paired by the turn
/// at every point it is 994.937047288; by each arc's own spline form it was 995.208468539.
#[test]
fn arcs_cut_at_other_shares_keep_their_places() {
    let at = |z: f64| Point3::new(0.0, 0.0, z);
    let tail = |r: f64, z: f64| {
        let p = |x: f64| Point3::new(x, 0.0, z);
        straight(p(-r), p(r), &[0.0, 1.0])
    };
    let given = |share: f64| {
        let mut low = ring(at(0.0), 10.0, 1.0, &[0.0, 90.0, 180.0]);
        low.extend(tail(10.0, 0.0));
        let mut high = ring(at(10.0), 6.0, 1.0, &[0.0, 180.0 * share, 180.0]);
        high.extend(tail(6.0, 10.0));
        [low, high]
    };
    let volume = |share, rule| volume_of(&capped(&given(share), 1, rule).body);
    near(volume(0.25, NEW), 994.780_469_445_801_7);
    near(volume(0.25, LoftRules::as_saved()), 995.208_468_539_487_3);
    // Cut alike it is half the frustum of the whole circles, `pi h / 6 (R^2 + R r + r^2)`.
    near(volume(0.5, NEW), PI * 10.0 / 6.0 * 196.0);
}

/// For each side of a polygon, the shares of it it is cut at.
type Cuts<'a> = &'a [&'a [f64]];

/// `corners` joined by lines, side `k` cut at `cuts[k]`, shares of it, and begun at its segment
/// `start`.
fn cut_polygon(corners: &[Point2], cuts: Cuts<'_>, start: usize) -> Vec<Segment> {
    let next = corners.iter().cycle().skip(1);
    let sides = corners.iter().zip(next).enumerate();
    let mut all: Vec<Segment> = sides
        .flat_map(|(k, (&a, &b))| {
            let cuts = cuts.get(k).copied().unwrap_or(&[]);
            let ends: Vec<f64> = [0.0].iter().chain(cuts).chain(&[1.0]).copied().collect();
            let line = |w: &[f64]| Segment::line(a + (b - a) * w[0], a + (b - a) * w[1]);
            ends.windows(2).map(line).collect::<Vec<_>>()
        })
        .collect();
    all.rotate_left(start);
    all
}

/// A 40 x 16 rectangle with its sides drawn in parts, to a hexagon, a triangle and a circle: the
/// loft of the whole sides, with asked end angles too. Cut in the middle of the long sides it was
/// 6409.435 to the hexagon for 6755.846.
#[test]
fn lines_drawn_in_parts_loft_as_the_whole_ones() {
    let p = |x: f64, y: f64| Point2::new(x, y);
    let gon = |n: u32, from: f64| -> Vec<Segment> {
        let at = |k: u32| {
            let (s, c) = fmath::sin_cos((from + f64::from(k) * 360.0 / f64::from(n)).to_radians());
            p(6.0 * c, 6.0 * s)
        };
        cut_polygon(&(0..n).map(at).collect::<Vec<_>>(), &[], 0)
    };
    let rectangle = [p(-20.0, -8.0), p(20.0, -8.0), p(20.0, 8.0), p(-20.0, 8.0)];
    let leave = |angle: f64| {
        LoftEnd::Leave(Leave {
            angle: angle.to_radians(),
            strength: 1.0,
        })
    };
    let angled = Loft::new(NEW).with_ends(leave(10.0), leave(10.0));
    let cut: [(Cuts<'_>, usize); 5] = [
        (&[&[0.5], &[], &[0.5]], 0),
        (&[&[0.5], &[], &[0.5]], 1),
        (&[&[0.25], &[], &[0.25]], 0),
        (&[&[0.3, 0.8], &[], &[0.4, 0.6]], 2),
        (&[&[0.5], &[0.1], &[0.7], &[0.5]], 7),
    ];
    for (top, want) in [
        (gon(6, 0.0), 6_755.845_603),
        (gon(3, 90.0), 5_725.966_845),
        (circle(6.0, &[0.0]), 6_896.621_576),
    ] {
        let of = |cuts: Cuts<'_>, start: usize, how: &Loft| {
            let low = Section::new(level(0.0), cut_polygon(&rectangle, cuts, start));
            made(&[low, Section::new(level(20.0), top.clone())], how).unwrap()
        };
        let [whole, bent] = [&Loft::new(NEW), &angled].map(|how| volume_of(&of(&[], 0, how).body));
        assert!((whole - want).abs() < 1e-6, "{whole} {want}");
        for (cuts, start) in cut {
            let m = of(cuts, start, &Loft::new(NEW));
            near(volume_of(&m.body), whole);
            near(volume_of(&of(cuts, start, &angled).body), bent);
            // Every segment as given is under some wall.
            let count = 4 + cuts.iter().map(|c| c.len()).sum::<usize>();
            let mut under: Vec<usize> = m.faces.sources[0].iter().flatten().copied().collect();
            under.sort_unstable();
            under.dedup();
            assert_eq!(under, (0..count).collect::<Vec<_>>(), "{cuts:?} {start}");
        }
    }
}

/// A frustum of a square, whose walls are flat: a side drawn in parts keeps a face for each, and
/// the caps the vertices between them.
#[test]
fn flat_walls_keep_a_face_for_each_part_of_a_side() {
    let square = |r: f64| [(-r, -r), (r, -r), (r, r), (-r, r)].map(|(x, y)| Point2::new(x, y));
    let of = |low: Cuts<'_>, high: Cuts<'_>, rule: LoftRules| {
        let sections = [
            Section::new(level(0.0), cut_polygon(&square(10.0), low, 0)),
            Section::new(level(20.0), cut_polygon(&square(4.0), high, 0)),
        ];
        made(&sections, &Loft::new(NEW).with_rules(rule)).unwrap()
    };
    let cut: [(Cuts<'_>, Cuts<'_>, usize); 5] = [
        (&[], &[], 4),
        (&[&[0.5]], &[], 5),
        (&[&[0.5]], &[&[0.5]], 5),
        (&[&[0.5]], &[&[0.25]], 6),
        (&[&[0.2, 0.7], &[], &[0.5]], &[], 7),
    ];
    for (low, high, walls) in cut {
        for rule in [NEW, LoftRules::as_saved()] {
            let m = of(low, high, rule);
            near(volume_of(&m.body), 20.0 / 3.0 * (400.0 + 160.0 + 64.0));
            assert!(
                m.body
                    .faces()
                    .all(|f| matches!(f.surface(), Surface::Plane(_)))
            );
            let count = m.faces.walls.len();
            assert_eq!(m.faces.sources[0].len(), count);
            if rule == NEW {
                assert_eq!(count, walls, "{low:?} {high:?}");
                assert_eq!(m.body.vertices().count(), 2 * walls);
            }
        }
    }
    let m = of(&[&[0.5]], &[&[0.25]], NEW);
    let mut own: Vec<[&[usize]; 2]> = (0..6)
        .map(|f| [0, 1].map(|k| &m.faces.sources[k][f][..]))
        .collect();
    own.sort_unstable();
    let want: [[&[usize]; 2]; 6] = [
        [&[0], &[0]],
        [&[0], &[1]],
        [&[1], &[1]],
        [&[2], &[2]],
        [&[3], &[3]],
        [&[4], &[4]],
    ];
    assert_eq!(own, want);
}

/// A side of a 10 x 10 box drawn in three, the middle part, or the first or last, five resolutions long:
/// each part has the face over it, named by it and no neighbour, whichever way round the sections run and
/// wherever they start, and also over a side drawn whole.
#[test]
fn a_short_part_of_a_side_is_named_by_itself() {
    let square =
        [(0.0, 0.0), (10.0, 0.0), (10.0, 10.0), (0.0, 10.0)].map(|(x, y)| Point2::new(x, y));
    for short in [[0.6, 0.600_005], [0.000_005, 0.6], [0.6, 0.999_995]] {
        for back in [false, true] {
            for start in 0..6 {
                let drawn = |cuts: Cuts<'_>| {
                    let mut all = cut_polygon(&square, cuts, 0);
                    if back {
                        all = all
                            .iter()
                            .rev()
                            .map(|s| Segment::line(s.end(), s.start()))
                            .collect();
                    }
                    let n = all.len();
                    all.rotate_left(start % n);
                    all
                };
                let what = format!("{short:?} back {back} from {start}");
                let cut: Cuts<'_> = &[&short];
                let of = |high: Cuts<'_>| {
                    let sections =
                        [(0.0, cut), (7.0, high)].map(|(z, c)| Section::new(level(z), drawn(c)));
                    let m = made(&sections, &Loft::new(NEW)).unwrap();
                    near(volume_of(&m.body), 700.0);
                    [0, 1].map(|k| m.faces.sources[k].clone())
                };
                let own: Vec<Vec<usize>> = (0..6).map(|i| vec![i]).collect();
                for mut named in of(cut) {
                    named.sort_unstable();
                    assert_eq!(named, own, "{what}");
                }
                let [mut low, high] = of(&[]);
                low.sort_unstable();
                assert_eq!(low, own, "{what}, whole above");
                let mut times = [0; 4];
                for one in &high {
                    assert_eq!(one.len(), 1, "{what}: {high:?}");
                    times[one[0]] += 1;
                }
                times.sort_unstable();
                assert_eq!(times, [1, 1, 1, 3], "{what}: {high:?}");
            }
        }
    }
}

/// Reading a circle drawn in many arcs is paid for by the arc, and a grant one short ends it.
#[test]
fn reading_arcs_as_one_circle_is_paid_for_by_the_arc() {
    let doc = Document::default();
    let cost = |n: u32| {
        let cuts: Vec<f64> = (0..n)
            .map(|i| 360.0 * f64::from(i) / f64::from(n))
            .collect();
        let sections =
            [(0.0, 20.0), (10.0, 10.0)].map(|(z, r)| Section::new(level(z), circle(r, &cuts)));
        let ask = |mut plain: PlainCx, stop: &Stop| {
            let cx = &mut plain.cx_stopping(&doc, stop);
            let e = matched_sections(&sections, &Loft::new(NEW), &[], cx)
                .map(|_| ())
                .map_err(|e| e.kind());
            (e, plain.charged())
        };
        let (all, units) = ask(PlainCx::with_budget(1 << 40), &Stop::new());
        assert_eq!(all, Ok(()));
        for (grant, want) in [
            (units, Ok(())),
            (units - 1, Err(ErrorKind::Exhausted)),
            (units / 2, Err(ErrorKind::Exhausted)),
        ] {
            assert_eq!(ask(PlainCx::with_budget(grant), &Stop::new()).0, want);
        }
        let stop = Stop::new();
        stop.set();
        assert_eq!(ask(PlainCx::new(), &stop).0, Err(ErrorKind::Cancelled));
        units as f64
    };
    let (some, many) = (cost(500), cost(2000));
    assert!(many < 4.5 * some, "{some} {many}");
}

/// A corner so flat that the vertex stands off the line by more than the resolution is a corner.
#[test]
fn a_flat_corner_is_not_a_part_of_a_line() {
    let of = |off: f64| {
        let corner = Point2::new(0.0, -8.0 - off);
        let [a, b, c, d] = [(-20.0, -8.0), (20.0, -8.0), (20.0, 8.0), (-20.0, 8.0)]
            .map(|(x, y)| Point2::new(x, y));
        let low = cut_polygon(&[a, corner, b, c, d], &[], 0);
        let top = Section::new(level(20.0), circle(6.0, &[0.0]));
        volume_of(
            &made(&[Section::new(level(0.0), low), top], &Loft::new(NEW))
                .unwrap()
                .body,
        )
    };
    let whole = of(0.0);
    assert!((of(5e-6) - whole).abs() < 1e-2);
    assert!((of(1e-3) - whole).abs() > 1.0, "{}", of(1e-3) - whole);
}

/// The frustum from radius 5 to radius 3 ten above it, held by straight rails: a circle cut in
/// parts is the circle, along one rail, two and four, and the parts keep a face each.
#[test]
fn along_rails_a_cut_circle_is_the_circle() {
    let rail = |degrees: f64| {
        let (s, c) = fmath::sin_cos(degrees.to_radians());
        let ends = vec![[5.0 * c, 5.0 * s, 0.0], [3.0 * c, 3.0 * s, 10.0]];
        NurbsCurve::new(
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            ends,
            None,
        )
        .unwrap()
    };
    let halves = [45.0, 225.0];
    for on in [vec![0.0], vec![0.0, 180.0], vec![0.0, 90.0, 180.0, 270.0]] {
        let rails: Vec<_> = on.iter().copied().map(rail).collect();
        for (low, high) in [
            (&[0.0][..], &halves[..]),
            (&halves, &[0.0]),
            (&halves, &halves),
        ] {
            let sections = [
                Section::new(level(0.0), circle(5.0, low)),
                Section::new(level(10.0), circle(3.0, high)),
            ];
            let m = loft_rails(
                &sections,
                &Loft::new(NEW),
                &rails,
                RailFit::Scale,
                Accuracy::new(Length::from_mm(1e-3)).unwrap(),
                &mut PlainCx::new().cx(&Document::default()),
            )
            .unwrap();
            near(volume_of(&m.body), 490.0 * PI / 3.0);
            assert!(m.faces.walls.len() >= 2, "{on:?} {low:?} {high:?}");
        }
    }
}

/// Along rails that bow out a split side is the whole one: the bent square to the circle, whose
/// volume is the one of the whole arcs, and another one as drawn.
#[test]
fn along_rails_a_split_side_is_the_whole_one() {
    let bowed = |corner: [f64; 2], top: [f64; 2]| {
        let [x, y] = corner;
        let points = vec![
            [x, y, 0.0],
            [0.9 * x, 0.9 * y, 10.0],
            [top[0], top[1], 20.0],
        ];
        NurbsCurve::new(
            KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
            points,
            None,
        )
        .unwrap()
    };
    let d = 5.0 * 0.5_f64.sqrt();
    let rails = [bowed([-10.0, -10.0], [-d, -d]), bowed([10.0, 10.0], [d, d])];
    let railed = |cuts: &[f64], rules: LoftRules, fit: RailFit| {
        let top = Section::new(level(20.0), circle(5.0, &[0.0]));
        let m = loft_rails(
            &[bent_square(cuts, 0), top],
            &Loft::new(rules),
            &rails,
            fit,
            Accuracy::new(Length::from_mm(1e-3)).unwrap(),
            &mut PlainCx::new().cx(&Document::default()),
        );
        volume_of(&m.unwrap().body)
    };
    for fit in [RailFit::Scale, RailFit::Stretch] {
        let whole = railed(&[], NEW, fit);
        near(railed(&[], LoftRules::as_saved(), fit), whole);
        for cuts in [&[0.5][..], &[0.3], &[0.2, 0.7]] {
            near(railed(cuts, NEW, fit), whole);
        }
    }
}

/// Two rails that pass each other unevenly on one wall of a square prism, 16 x 16 x 30, leave it the
/// prism, also where the side they run on is drawn in parts below, above or in both.
#[test]
fn rails_that_pass_on_a_wall_drawn_in_parts_keep_the_prism() {
    let rail = |at: &dyn Fn(f64) -> f64| {
        let points = (0..=64).map(|i| f64::from(i) / 64.0);
        let mut knots = vec![0.0];
        knots.extend((0..=64).map(f64::from));
        knots.push(64.0);
        NurbsCurve::new(
            KnotVector::new(1, knots).unwrap(),
            points.map(|f| [at(f), -8.0, 30.0 * f]).collect(),
            None,
        )
        .unwrap()
    };
    let rails = [rail(&|f| -8.0 + 16.0 * f * f), rail(&|f| -4.0 * f)];
    let square = |z: f64, cuts: &[f64]| {
        let mut x = vec![-8.0];
        x.extend(cuts);
        let mut p: Vec<_> = x.iter().map(|&x| Point2::new(x, -8.0)).collect();
        p.extend([(8.0, -8.0), (8.0, 8.0), (-8.0, 8.0)].map(|(x, y)| Point2::new(x, y)));
        let sides = (0..p.len()).map(|i| Segment::line(p[i], p[(i + 1) % p.len()]));
        Section::new(level(z), sides.collect())
    };
    for fit in [RailFit::Scale, RailFit::Stretch] {
        for (low, high) in [
            (&[][..], &[][..]),
            (&[3.0], &[]),
            (&[], &[3.0]),
            (&[-2.0], &[3.0]),
        ] {
            let m = loft_rails(
                &[square(0.0, low), square(30.0, high)],
                &Loft::new(NEW),
                &rails,
                fit,
                Accuracy::new(Length::from_mm(1e-3)).unwrap(),
                &mut PlainCx::new().cx(&Document::default()),
            );
            near(volume_of(&m.unwrap().body), 7680.0);
        }
    }
}

/// Arcs of an ellipse turning 80 and 130 degrees, whole and both cut at a half of their turn: one
/// sheet. The whole arc kept the joints of its quarters, the cut one had two equal spans.
#[test]
fn arcs_of_an_ellipse_cut_at_one_share_loft_as_the_whole_ones() {
    let strip = |cuts: &[f64]| {
        let at =
            |from: f64, turn: f64| -> Vec<f64> { cuts.iter().map(|t| from + turn * t).collect() };
        let sections = [
            ring(Point3::ORIGIN, 10.0, 0.5, &at(0.0, 80.0)),
            ring(Point3::new(0.0, 0.0, 10.0), 8.0, 0.5, &at(10.0, 130.0)),
        ];
        let doc = Document::default();
        let free = [Leave::default(); 2];
        let sheet = loft_sheet_by(&sections, 1, free, NEW, &mut PlainCx::new().cx(&doc)).unwrap();
        let accuracy = RelAccuracy::new(1e-11).unwrap();
        let mut all = Budget::unlimited();
        scx_mass::area(
            &sheet.body,
            accuracy,
            &mut Scratch::new(),
            &mut all,
            &Stop::new(),
        )
        .unwrap()
        .value
    };
    let whole = strip(&[0.0, 1.0]);
    near(strip(&[0.0, 0.5, 1.0]), whole);
    near(strip(&[0.0, 0.2, 0.9, 1.0]), whole);
}

/// A wall round half a turned circle runs to a point on the axis, where both of its arcs end: the
/// edge there is collapsed, and its curve in the wall runs over `[0, 1]` as the edge does, in a
/// saved loft too, though the wall's side is 2 long.
#[test]
fn the_edge_at_a_point_and_its_curve_are_over_one_interval() {
    let arcs = |z: f64, r: f64, from: f64| {
        let cuts = [from, from + 144.0, from + 360.0];
        ring(Point3::new(0.0, 0.0, z), r, 1.0, &cuts)
    };
    let sections = [
        arcs(0.0, 10.0, 0.0),
        arcs(10.0, 7.5, 0.0),
        arcs(20.0, 9.0, 180.0),
    ];
    let made = capped(&sections, 3, LoftRules::as_saved());
    let unit = Extent1d::new(0.0, 1.0).unwrap();
    let mut wide = 0;
    for u in made.body.faces().flat_map(|f| f.uses().collect::<Vec<_>>()) {
        if *u.edge().shape() != EdgeShape::Collapsed {
            continue;
        }
        let UseGeom::Pcurve { curve, interval } = u.geom() else {
            continue;
        };
        assert_eq!(*interval, unit);
        let [a, b] = [0.0, 1.0].map(|t| curve.point(t));
        wide += usize::from((b - a).length() > 1.5);
    }
    assert!(wide > 0);
}

/// Two circles make a cone by the rules of a new loft and of a saved one, and by this rule alone.
#[test]
fn two_circles_make_a_cone_by_every_rule() {
    let sections =
        [(5.0, 0.0), (3.0, 10.0)].map(|(r, z)| Section::new(level(z), circle(r, &[0.0])));
    let alone = LoftRules::as_saved().with_whole_curves(true);
    for rules in [
        NEW,
        LoftRules::as_saved(),
        alone,
        NEW.with_whole_curves(false),
    ] {
        let doc = Document::default();
        let made = loft_uncapped(&sections, &Loft::new(rules), &mut PlainCx::new().cx(&doc));
        let body = made.unwrap().body;
        assert!(
            body.faces()
                .all(|f| matches!(f.surface(), Surface::Cone(_))),
            "{rules:?}"
        );
    }
}

/// Two sections hinged on a side have no wall there, only the edge where their sides both run. Drawn
/// in parts that side is the whole one still: no edge is left between two parts of it, and none is
/// refused for lying past the other section's (0 to 10 in halves, beside 8 to 20).
#[test]
fn a_hinged_side_drawn_in_parts_is_the_whole_one() {
    let square = |degrees: f64, [from, to]: [f64; 2], cuts: &[f64]| {
        let (sin, cos) = fmath::sin_cos(degrees.to_radians());
        let frame = Frame::new(Point3::ORIGIN, Vec3::new(0.0, -sin, cos), Vec3::X).unwrap();
        let p = |x: f64, y: f64| Point2::new(x, y);
        let corners = [p(from, 0.0), p(to, 0.0), p(to, 10.0), p(from, 10.0)];
        Section::new(frame, cut_polygon(&corners, &[cuts], 0))
    };
    let doc = Document::default();
    for x in [[0.0, 10.0], [1.0, 12.0], [8.0, 20.0], [2.0, 8.0]] {
        let of = |a: &[f64], b: &[f64], back: bool| {
            let mut s = [square(0.0, [0.0, 10.0], a), square(90.0, x, b)];
            if back {
                s.reverse();
            }
            s
        };
        for back in [false, true] {
            let how = Loft::new(NEW);
            let sheet = |s: &[Section]| {
                let m = loft_uncapped(s, &how, &mut PlainCx::new().cx(&doc)).unwrap();
                let found = check(&m.body, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
                assert!(found.list.is_empty(), "{x:?} {back} {:?}", found.list);
                let accuracy = RelAccuracy::new(1e-10).unwrap();
                let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
                scx_mass::area(&m.body, accuracy, &mut Scratch::new(), budget, stop)
                    .unwrap()
                    .value
            };
            let whole = of(&[], &[], back);
            let (solid, walls) = (volume_of(&lofted(&whole, &how)), sheet(&whole));
            for (a, b) in [
                (&[0.5][..], &[][..]),
                (&[], &[0.5]),
                (&[0.5], &[0.5]),
                (&[0.5], &[0.3]),
                (&[0.2, 0.7], &[0.4]),
            ] {
                let parts = of(a, b, back);
                near(volume_of(&lofted(&parts, &how)), solid);
                near(sheet(&parts), walls);
            }
        }
    }
}
