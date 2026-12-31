// Written for solidcorex. Apache-2.0.
// Ported from solidcore at 08ddd4cd09: the connector tests of
// `solidcore-sweep/src/sweep/loft_sections.rs` (`no_connectors_match_as_without_them` to
// `open_sections_pair_strip_by_strip_at_a_connector`) and the connector cases of SolidCraft's
// `engine/src/cmd/features_more_tests.rs`.
// Upstream record: none (not in SMLib).
// Changes: the pairs are read from `loft_connectors` and `open_connectors`, and the bodies are held
// to closed forms or solidcore's volumes. Turned circles, connectors on a smooth run's vertices,
// the order refusals and the sheets are new.
//! Connectors of lofts (`PF123`, [`Loft::with_connectors`]): the points that pair, the edges a loft
//! has, and the bodies.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use core::f64::consts::{FRAC_PI_2, PI, TAU};

use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_check::Scope;
use scx_make::loft::{
    Connector, Guides, Loft, LoftError, LoftFaces, LoftRefusal, LoftRules, RailNode, Section,
    SectionPoint, Spiral, Wire, WireAt, loft, loft_connectors, loft_guided, loft_open, loft_rails,
    loft_spirals, open_connectors,
};
use scx_make::{Made, MakeError, RailFit};
use scx_mass::{RelAccuracy, area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_planar::Segment;
use scx_surface::Surface;

type Q = [f64; 2];

fn polygon(p: &[Q]) -> Vec<Segment> {
    let pt = |q: Q| Point2::new(q[0], q[1]);
    (0..p.len())
        .map(|i| Segment::line(pt(p[i]), pt(p[(i + 1) % p.len()])))
        .collect()
}

/// A square from its corner at -45 degrees.
fn square(h: f64) -> Vec<Segment> {
    polygon(&[[h, -h], [h, h], [-h, h], [-h, -h]])
}

fn circle(r: f64, sense: Sense) -> Vec<Segment> {
    vec![Segment::circle(Point2::new(0.0, 0.0), r, sense)]
}

/// The closed Catmull-Rom spline through the points: smooth, of one curve.
fn spline(fit: &[Q]) -> Vec<Segment> {
    let n = fit.len();
    let at = |i: usize| Point2::new(fit[i % n][0], fit[i % n][1]);
    let slope = |i: usize| (at(i + 1) - at(i + n - 1)) / 6.0;
    (0..n)
        .map(|i| Segment::cubic(at(i), at(i) + slope(i), at(i + 1) - slope(i + 1), at(i + 1)))
        .collect()
}

fn plain(z: f64, segments: Vec<Segment>) -> Section {
    let (n, x) = (Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0));
    let frame = Frame::new(Point3::new(0.0, 0.0, z), n, x).unwrap();
    Section::new(frame, segments)
}

/// The segments, all one drawn curve.
fn drawn(z: f64, segments: Vec<Segment>) -> Section {
    let joins = vec![true; segments.len()];
    plain(z, segments).with_joins(joins)
}

fn on(segment: usize, fraction: f64) -> SectionPoint {
    SectionPoint { segment, fraction }
}

fn place(s: &Section, p: SectionPoint) -> Q {
    let q = s.segments[p.segment].point_at(p.fraction);
    [q.x, q.y]
}

fn near(a: Q, b: Q) -> bool {
    fmath::hypot(a[0] - b[0], a[1] - b[1]) < 1e-9
}

/// Where the connectors are on each section.
fn places(sections: &[Section], shown: &[Connector]) -> Vec<Vec<Q>> {
    let at = |c: &Connector| {
        let on = sections.iter().zip(&c.points);
        on.map(|(s, &p)| place(s, p)).collect()
    };
    shown.iter().map(at).collect()
}

fn how(connectors: &[Vec<SectionPoint>]) -> Loft {
    Loft::new(LoftRules::as_saved()).with_connectors(connectors.to_vec())
}

fn shown(sections: &[Section], connectors: &[Vec<SectionPoint>]) -> Vec<Connector> {
    let cx = &mut PlainCx::new();
    let shown = loft_connectors(
        sections,
        &how(connectors),
        &[],
        &mut cx.cx(&Document::default()),
    );
    shown.unwrap()
}

/// The loft, which must check clean and have a wall for every edge it shows.
#[track_caller]
fn made(sections: &[Section], connectors: &[Vec<SectionPoint>]) -> Made<LoftFaces> {
    let m = loft(
        sections,
        &how(connectors),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap();
    clean(&m.body);
    assert_eq!(m.faces.walls.len(), shown(sections, connectors).len());
    m
}

#[track_caller]
fn clean(b: &Brep) {
    let cx = &mut PlainCx::new();
    let found = scx_check::check(b, &mut cx.cx(&Document::default()), Scope::Full).unwrap();
    assert!(found.is_clean(), "{found:?}");
}

fn volume_of(b: &Brep) -> f64 {
    let tol = RelAccuracy::new(1e-11).unwrap();
    let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
    volume(b, tol, &mut Scratch::new(), budget, stop)
        .unwrap()
        .value
}

#[track_caller]
fn same(got: f64, want: f64, tol: f64) {
    assert!((got - want).abs() <= tol * want.abs(), "{got} vs {want}");
}

#[track_caller]
fn refusal<T: core::fmt::Debug>(r: Result<T, MakeError>) -> LoftRefusal {
    match r {
        Err(MakeError::Loft(LoftError::Refused(why))) => why,
        other => panic!("not refused: {other:?}"),
    }
}

fn refused(sections: &[Section], connectors: &[Vec<SectionPoint>]) -> LoftRefusal {
    refusal(loft(
        sections,
        &how(connectors),
        &mut PlainCx::new().cx(&Document::default()),
    ))
}

/// The volume of the loft of height `h` between two polygons whose vertices `pairs` are joined by
/// straight edges and whose sides by ruled walls: the sections' areas are a quadratic.
fn ruled(pairs: &[Vec<Q>], h: f64) -> f64 {
    let round = || pairs.iter().zip(pairs.iter().cycle().skip(1));
    let area = |s: usize, t: usize| -> f64 {
        let twice = round().map(|(a, b)| a[s][0] * b[t][1] - b[t][0] * a[s][1]);
        twice.sum::<f64>() / 2.0
    };
    h / 3.0 * (area(0, 0) + area(1, 1) + (area(0, 1) + area(1, 0)) / 2.0)
}

/// How far apart two directions are.
fn apart(a: f64, b: f64) -> f64 {
    let d = (a - b).rem_euclid(TAU);
    d.min(TAU - d)
}

fn angle(q: Q) -> f64 {
    fmath::atan2(q[1], q[0])
}

/// A square and a circle over it: the pin's, and its app's.
fn square_and_circle() -> [Section; 2] {
    [
        plain(0.0, square(50.0)),
        plain(80.0, circle(30.0, Sense::Forward)),
    ]
}

/// Without connectors the square's corners run to the circle's diagonals, and these are the edges
/// shown.
#[test]
fn without_connectors_the_edges_shown_are_the_matchs() {
    let given = square_and_circle();
    let edges = shown(&given, &[]);
    assert_eq!(edges.len(), 4);
    assert!(edges.iter().all(|c| c.given.is_none()));
    for p in places(&given, &edges) {
        assert!(apart(angle(p[0]), angle(p[1])) < 1e-9, "{p:?}");
    }
    let plain = loft(
        &given,
        &Loft::new(LoftRules::as_saved()),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap();
    assert_eq!(volume_of(&plain.body), volume_of(&made(&given, &[]).body));
}

/// One connector from the square's corner at -45 degrees to the circle's point at -15 turns every
/// break of the circle by 30 degrees.
#[test]
fn one_connector_turns_a_circles_breaks() {
    let given = square_and_circle();
    let connectors = [vec![on(0, 0.0), on(0, 23.0 / 24.0)]];
    let edges = shown(&given, &connectors);
    assert_eq!(edges.len(), 4);
    for p in places(&given, &edges) {
        assert!(apart(angle(p[1]), angle(p[0]) + PI / 6.0) < 1e-9, "{p:?}");
    }
    let named: Vec<_> = edges.iter().filter(|c| c.given == Some(0)).collect();
    assert_eq!(named.len(), 1);
    assert!(near(place(&given[0], named[0].points[0]), [50.0, -50.0]));
    // solidcore's.
    let m = made(&given, &connectors);
    same(volume_of(&m.body), 466_234.767_220_788_34, 1e-12);
}

/// A connector from the middle of a side to the circle's point at -45 degrees (the app's case)
/// adds a wall there and turns the others.
#[test]
fn a_connector_from_the_middle_of_a_side_cuts_it() {
    let given = square_and_circle();
    let connectors = [vec![on(0, 0.5), on(0, 0.875)]];
    let edges = shown(&given, &connectors);
    assert_eq!(edges.len(), 5);
    let at = places(&given, &edges);
    let diagonal = 30.0 * 0.5f64.sqrt();
    assert!(edges.iter().zip(&at).any(|(c, p)| c.given == Some(0)
        && near(p[0], [50.0, 0.0])
        && near(p[1], [diagonal, -diagonal])));
    let (with, without) = (made(&given, &connectors), made(&given, &[]));
    let (with, without) = (volume_of(&with.body), volume_of(&without.body));
    // the pin's app at 8bab5bcad1 (`loft_with_rails_shaped`, joins all `false`: the pin's only route
    // taking connectors), as a section without joins is here (PF5353).
    same(with, 443_623.201_615_990_1, 1e-12);
    same(without, 485_443.914_022_748_1, 1e-12);
}

/// A rounded square on z = 19 and a circle at a right angle to it: the circle splits at the
/// square's vertex directions carried through the frame the sections share, each line's piece
/// centred on a cardinal point.
#[test]
fn a_circle_at_a_right_angle_splits_at_the_carried_directions() {
    let standing = Frame::new(
        Point3::new(0.0, 99.698, 0.0),
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let c = Point2::new(0.0, 32.822);
    let given = [
        plain(19.0, rounded()),
        Section::new(standing, vec![Segment::circle(c, 10.3646, Sense::Forward)]),
    ];
    let edges = shown(&given, &[]);
    assert_eq!(edges.len(), 8);
    // The pin's app at 8bab5bcad1 (`loft_with_rails_joined`, joins all `false`), as a section
    // without joins is here (PF5353); the pin's piece-by-piece loft (no joins) gives
    // 91,139.31, creased where the rounded square's arcs meet its lines. The directions seen in
    // the circle's own plane gave 92,941.02.
    same(
        volume_of(&made(&given, &[]).body),
        91_118.660_269_843_24,
        1e-12,
    );
    let corner = fmath::atan2(50.0, 37.0) - fmath::atan2(37.0, 50.0);
    let angles: Vec<f64> = places(&given, &edges)
        .iter()
        .map(|p| fmath::atan2(p[1][1] - c.y, p[1][0] - c.x))
        .collect();
    for (k, e) in edges.iter().enumerate() {
        let (a, b) = (angles[k], angles[(k + 1) % 8]);
        let sweep = apart(a, b);
        // The square's even segments are its arcs, drawn the way the loft runs.
        let line = e.points[0].segment % 2 == 1;
        let want = if line { FRAC_PI_2 - corner } else { corner };
        assert!((sweep - want).abs() < 1e-9, "{e:?}: {sweep}");
        if line {
            let middle = fmath::atan2(fmath::sin(a) + fmath::sin(b), fmath::cos(a) + fmath::cos(b))
                .rem_euclid(FRAC_PI_2);
            assert!(middle.min(FRAC_PI_2 - middle) < 1e-9, "{e:?}: {middle}");
        }
    }
}

/// A square of side 100 with corners rounded to radius 13, arcs and lines in turn.
fn rounded() -> Vec<Segment> {
    let (a, b) = (50.0, 37.0);
    let arc = |c: Q, p: Q, q: Q| {
        Segment::arc(
            Point2::new(c[0], c[1]),
            Point2::new(p[0], p[1]),
            Point2::new(q[0], q[1]),
            Sense::Forward,
        )
    };
    let line = |p: Q, q: Q| Segment::line(Point2::new(p[0], p[1]), Point2::new(q[0], q[1]));
    vec![
        arc([-b, -b], [-a, -b], [-b, -a]),
        line([-b, -a], [b, -a]),
        arc([b, -b], [b, -a], [a, -b]),
        line([a, -b], [a, b]),
        arc([b, b], [a, b], [b, a]),
        line([b, a], [-b, a]),
        arc([-b, b], [-b, a], [-a, b]),
        line([-a, b], [-a, -b]),
    ]
}

/// Connectors that come round the second section in another order than round the first.
#[test]
fn crossing_connectors_are_refused() {
    let given = [plain(0.0, square(50.0)), plain(40.0, square(30.0))];
    let corner = |segment| on(segment, 0.0);
    let connectors = [
        vec![corner(0), corner(0)],
        vec![corner(1), corner(2)],
        vec![corner(2), corner(1)],
    ];
    let cross = LoftRefusal::ConnectorsCross {
        first: 1,
        second: 2,
        section: 1,
    };
    assert_eq!(refused(&given, &connectors), cross);
}

/// A straight rail from the middle of the rounded square's bottom line to the circle's point 20
/// degrees on from where the match puts that middle turns every break of the circle by 20 degrees
/// and cuts nothing, the same with no joins given (PF5353; the pin's piece-by-piece loft turns
/// none).
#[test]
fn a_rail_turns_a_circles_breaks_without_cutting() {
    let to = 290f64.to_radians();
    let end = [30.0 * fmath::cos(to), 30.0 * fmath::sin(to), 50.0];
    let rail = NurbsCurve::new(
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        vec![[0.0, -50.0, 0.0], end],
        None,
    )
    .unwrap();
    let edges = |sections: &[Section], rails: &[NurbsCurve<3>]| {
        let cx = &mut PlainCx::new();
        let edges = loft_connectors(
            sections,
            &Loft::new(LoftRules::as_saved()),
            rails,
            &mut cx.cx(&Document::default()),
        );
        places(sections, &edges.unwrap())
    };
    let given = |joins: bool| {
        let s = plain(0.0, rounded());
        let s = if joins {
            s.with_joins(vec![false; 8])
        } else {
            s
        };
        [s, plain(50.0, circle(30.0, Sense::Forward))]
    };
    let rails = core::slice::from_ref(&rail);
    let (was, now) = (edges(&given(true), &[]), edges(&given(true), rails));
    assert_eq!((was.len(), now.len()), (8, 8));
    for (was, now) in was.iter().zip(&now) {
        assert!(near(was[0], now[0]));
        assert!(
            apart(angle(now[1]), angle(was[1]) + PI / 9.0) < 1e-9,
            "{was:?} turned to {now:?}"
        );
    }
    let close = |a: &Vec<Vec<Q>>, b: &Vec<Vec<Q>>| {
        a.iter()
            .flatten()
            .zip(b.iter().flatten())
            .all(|(a, b)| near(*a, *b))
    };
    // A section without joins is one with them all `false` (PF5353): the rails turn it alike.
    assert!(close(&now, &edges(&given(false), rails)));
    let m = loft_rails(
        &given(true),
        &Loft::new(LoftRules::as_saved()),
        rails,
        RailFit::Scale,
        Accuracy::new(Length::from_mm(1e-3)).unwrap(),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap();
    clean(&m.body);
    assert_eq!(m.faces.walls.len(), 8);
}

const FIT: [Q; 5] = [
    [-3.5, 31.5],
    [41.5, 16.5],
    [-13.9, -26.5],
    [-10.7, 0.0],
    [-30.0, 20.0],
];

/// A rectangle and a smooth spline drawn the other way: the loft has an edge at each corner alone,
/// and any of its edges given back leave it as it is. Two of them moved along the spline pair too.
#[test]
fn the_edges_a_loft_shows_reproduce_it() {
    let rect = polygon(&[[-30.0, -15.0], [30.0, -15.0], [30.0, 15.0], [-30.0, 15.0]]);
    let given = [
        plain(0.0, rect).with_joins(vec![false; 4]),
        drawn(40.0, spline(&FIT)),
    ];
    let edges = shown(&given, &[]);
    assert_eq!(edges.len(), 4);
    assert!(edges.iter().all(|c| c.points[0].fraction == 0.0));
    let all: Vec<Vec<SectionPoint>> = edges.iter().map(|c| c.points.clone()).collect();
    let mut sets = vec![all.clone()];
    for (i, a) in all.iter().enumerate() {
        for b in all.iter().skip(i + 1) {
            sets.push(vec![a.clone(), b.clone()]);
        }
    }
    let cx = &mut PlainCx::new();
    let body = |c: &[Vec<SectionPoint>], cx: &mut PlainCx| {
        loft(&given, &how(c), &mut cx.cx(&Document::default())).map(|m| m.body)
    };
    let without = body(&[], cx);
    for set in &sets {
        let back = shown(&given, set);
        assert_eq!(back.iter().filter(|c| c.given.is_some()).count(), set.len());
        let points: Vec<_> = back.iter().map(|c| c.points.clone()).collect();
        assert_eq!(points, all);
        match (&without, body(set, cx)) {
            (Ok(a), Ok(b)) => assert_eq!(volume_of(a), volume_of(&b)),
            (a, b) => panic!("{a:?} {b:?}"),
        }
    }
    let moved: Vec<Vec<SectionPoint>> = all[1..3]
        .iter()
        .map(|c| {
            let mut c = c.clone();
            let f = &mut c[1].fraction;
            *f += if *f < 0.5 { 0.05 } else { -0.05 };
            c
        })
        .collect();
    let edges = shown(&given, &moved);
    for (c, points) in moved.iter().enumerate() {
        let named = edges.iter().find(|e| e.given == Some(c)).unwrap();
        for (s, (a, b)) in given.iter().zip(points.iter().zip(&named.points)) {
            assert!(near(place(s, *a), place(s, *b)));
        }
    }
}

/// Two connectors on two squares, the first inside a side of each and the second at a corner: both
/// are edges, and the body is the ruled one between the pairs.
#[test]
fn connectors_inside_sides_pair() {
    let given = [plain(0.0, square(50.0)), plain(40.0, square(30.0))];
    let connectors = [vec![on(1, 0.3), on(1, 0.7)], vec![on(3, 0.0), on(3, 0.0)]];
    let edges = shown(&given, &connectors);
    let at = places(&given, &edges);
    let pairs = [
        [[20.0, 50.0], [-12.0, 30.0]],
        [[-50.0, -50.0], [-30.0, -30.0]],
    ];
    for (c, want) in pairs.iter().enumerate() {
        let k = edges.iter().position(|e| e.given == Some(c)).unwrap();
        assert!(near(at[k][0], want[0]) && near(at[k][1], want[1]), "{at:?}");
    }
    let m = made(&given, &connectors);
    clean(&m.body);
    same(volume_of(&m.body), ruled(&at, 40.0), 1e-12);
}

/// Connectors from every corner of a square to the next one's of another: a prism turned by a
/// quarter, of closed form.
#[test]
fn connectors_at_every_corner_turn_a_prism() {
    let given = [plain(0.0, square(50.0)), plain(40.0, square(30.0))];
    let connectors: Vec<_> = (0..4)
        .map(|k| vec![on(k, 0.0), on((k + 1) % 4, 0.0)])
        .collect();
    let m = made(&given, &connectors);
    assert_eq!(m.faces.walls.len(), 4);
    // The middle section is a square turned by 45 degrees, and the mixed area is none.
    same(
        volume_of(&m.body),
        40.0 / 3.0 * (100.0 * 100.0 + 60.0 * 60.0),
        1e-12,
    );
}

/// Two connectors from a square's opposite corners to a circle drawn clockwise, at -10 and 150
/// degrees: the corners between land at their shares of the angles between.
#[test]
fn two_connectors_on_a_circle_drawn_the_other_way() {
    let given = [
        plain(0.0, square(50.0)),
        plain(40.0, circle(30.0, Sense::Reversed)),
    ];
    let connectors = [
        vec![on(0, 0.0), on(0, 10.0 / 360.0)],
        vec![on(2, 0.0), on(0, 210.0 / 360.0)],
    ];
    let edges = shown(&given, &connectors);
    assert_eq!(edges.len(), 4);
    let at = places(&given, &edges);
    for (corner, degrees) in [
        ([50.0, -50.0], -10.0),
        ([50.0, 50.0], 70.0),
        ([-50.0, 50.0], 150.0),
        ([-50.0, -50.0], 250.0),
    ] {
        let p = at.iter().find(|p| near(p[0], corner)).unwrap();
        assert!(apart(angle(p[1]), f64::to_radians(degrees)) < 1e-9, "{p:?}");
    }
    let m = made(&given, &connectors);
    // the pin's app at 8bab5bcad1 (`loft_with_rails_shaped`, joins all `false`: the pin's only route
    // taking connectors), as a section without joins is here (PF5353).
    same(volume_of(&m.body), 235_913.828_409_202_63, 1e-12);
}

/// Circles alone are turned by a connector, and split by two, the frustum twisted.
#[test]
fn connectors_turn_circles_alone() {
    let given = [
        plain(0.0, circle(30.0, Sense::Forward)),
        plain(40.0, circle(20.0, Sense::Forward)),
        plain(80.0, circle(10.0, Sense::Reversed)),
    ];
    let one = [vec![on(0, 0.25), on(0, 0.5), on(0, 0.25)]];
    let edges = shown(&given, &one);
    assert_eq!(edges.len(), 1);
    assert_eq!(edges[0].given, Some(0));
    let m = made(&given[..2], &[one[0][..2].to_vec()]);
    let twisted = |h: f64, r: f64, s: f64, by: f64| h * PI / 3.0 * (r * r + s * s + r * s * by);
    clean(&m.body);
    // A quarter turn between them leaves the mixed area none.
    same(volume_of(&m.body), twisted(40.0, 30.0, 20.0, 0.0), 1e-9);
    let two = [vec![on(0, 0.25), on(0, 0.5)], vec![on(0, 0.75), on(0, 0.0)]];
    let m = made(&given[..2], &two);
    assert_eq!(m.faces.walls.len(), 2);
    same(volume_of(&m.body), twisted(40.0, 30.0, 20.0, 0.0), 1e-9);
    assert_eq!(made(&given, &one).faces.walls.len(), 1);
}

/// Points that are not of their section name the connector and the section, and so do connectors
/// that meet on one section alone.
#[test]
fn hostile_connector_points_are_refused_by_name() {
    let given = square_and_circle();
    let off = |points: Vec<SectionPoint>, section| {
        let why = LoftRefusal::ConnectorOffSection {
            connector: 0,
            section,
        };
        assert_eq!(refused(&given, &[points]), why);
    };
    off(vec![on(0, f64::NAN), on(0, 0.5)], 0);
    off(vec![on(0, 0.0)], 1);
    off(vec![on(9, 0.0), on(0, 0.5)], 0);
    off(vec![on(0, 0.0), on(0, 1.5)], 1);
    off(vec![on(0, 0.0), on(0, 0.5), on(0, 0.5)], 1);
    off(vec![], 0);
    let meet = [vec![on(0, 0.0), on(0, 0.0)], vec![on(1, 0.0), on(0, 1.0)]];
    let why = LoftRefusal::ConnectorsCoincide {
        first: 0,
        second: 1,
        section: 1,
    };
    assert_eq!(refused(&given, &meet), why);
    // On every section they are one.
    let twice = [vec![on(0, 0.0), on(0, 0.9)], vec![on(3, 1.0), on(0, 0.9)]];
    let edges = shown(&given, &twice);
    let named: Vec<_> = edges.iter().filter_map(|c| c.given).collect();
    assert_eq!(named, [0]);
}

/// A connector on no segment of its section is off it in a section that is turned round, too, by
/// whatever number.
#[test]
fn a_connector_past_the_last_segment_of_a_turned_section_is_refused_by_name() {
    let mut back = square(20.0);
    back.reverse();
    for s in &mut back {
        *s = Segment::line(s.end(), s.start());
    }
    let turned = [plain(0.0, square(20.0)), plain(40.0, back)];
    for segment in [4, 5, 99, usize::MAX - 1, usize::MAX] {
        let why = LoftRefusal::ConnectorOffSection {
            connector: 0,
            section: 1,
        };
        let points = vec![on(0, 0.5), on(segment, 0.5)];
        assert_eq!(refused(&turned, &[points]), why, "{segment}");
    }
}

/// Two open sections, two lines and one, with a connector inside both: a strip of one wall and one
/// of two, the second section's line cut in half for it.
#[test]
fn open_sections_pair_strip_by_strip_at_a_connector() {
    let line = |a: Q, b: Q| Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]));
    let first = vec![
        line([0.0, 0.0], [60.0, 0.0]),
        line([60.0, 0.0], [100.0, 0.0]),
    ];
    let given = [
        plain(0.0, first),
        plain(40.0, vec![line([0.0, 10.0], [80.0, 20.0])]),
    ];
    let connectors = [vec![on(0, 0.5), on(0, 0.25)]];
    let want = [
        ([0.0, 0.0], [0.0, 10.0], None),
        ([30.0, 0.0], [20.0, 12.5], Some(0)),
        ([60.0, 0.0], [50.0, 16.25], None),
        ([100.0, 0.0], [80.0, 20.0], None),
    ];
    let mut areas = Vec::new();
    for runs in [false, true] {
        let given = if runs {
            let [a, b] = given.clone();
            [a.with_joins(vec![false; 2]), b.with_joins(vec![false])]
        } else {
            given.clone()
        };
        let cx = &mut PlainCx::new();
        let edges = open_connectors(&given, &connectors, &mut cx.cx(&Document::default())).unwrap();
        assert_eq!(edges.len(), 4);
        for ((e, p), (a, b, name)) in edges.iter().zip(places(&given, &edges)).zip(want) {
            assert!(
                e.given == name && near(p[0], a) && near(p[1], b),
                "{edges:?}"
            );
        }
        let m = loft_open(&given, &connectors, &mut cx.cx(&Document::default())).unwrap();
        clean(&m.body);
        let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
        let found = area(
            &m.body,
            RelAccuracy::new(1e-9).unwrap(),
            &mut Scratch::new(),
            budget,
            stop,
        );
        areas.push(found.unwrap().value);
    } // With runs, the only way solidcore's app makes it, solidcore's area.
    same(areas[1], 3_879.468_125_339_343_7, 1e-12);
    same(areas[0], areas[1], 1e-5);
}

const EGG: [Q; 6] = [
    [20.0, 0.0],
    [12.0, 14.0],
    [-6.0, 16.0],
    [-18.0, 3.0],
    [-10.0, -13.0],
    [9.0, -12.0],
];

fn scaled(by: f64) -> [Q; 6] {
    EGG.map(|q| [q[0] * by, q[1] * by])
}

/// A connector on a vertex that only divides a smooth run ends the run there, whether the match
/// pairs the two vertices without it or not (solidcore leaves the first as it was:
/// `bug:loft-connector-no-edge-on-soft-column`).
#[test]
fn a_connector_on_a_smooth_runs_vertex_is_an_edge() {
    let given = [drawn(0.0, spline(&EGG)), drawn(10.0, spline(&scaled(0.5)))];
    let without = shown(&given, &[]);
    assert_eq!(without.len(), 1);
    assert_eq!(without[0].points, [on(0, 0.0), on(0, 0.0)]);
    let volumes = [5_371.406_25, 5_363.228_709_656_251];
    for (to, volume) in [0.0, 0.1].into_iter().zip(volumes) {
        let connector = vec![on(2, 0.0), on(2, to)];
        // Alone it is where the one wall starts, beside another connector an edge between two.
        let one = [connector.clone()];
        assert_eq!(shown(&given, &one).len(), 1);
        let m = made(&given, &one);
        clean(&m.body);
        same(volume_of(&m.body), volume, 1e-12);
        let two = [vec![on(0, 0.0), on(0, 0.0)], connector];
        let edges = shown(&given, &two);
        let mut named: Vec<_> = edges.iter().map(|c| c.given).collect();
        named.sort();
        assert_eq!(named, [Some(0), Some(1)]);
        for (e, p) in edges.iter().zip(places(&given, &edges)) {
            let want = &two[e.given.unwrap()];
            assert!(near(p[0], place(&given[0], want[0])));
            assert!(near(p[1], place(&given[1], want[1])));
        }
        assert_eq!(made(&given, &two).faces.walls.len(), 2);
    }
    // Beside a square the corners' edges stay, and the connector adds one.
    let square = plain(20.0, square(10.0)).with_joins(vec![false; 4]);
    let given = [given[0].clone(), square];
    let connectors = [vec![on(2, 0.0), on(2, 0.5)]];
    assert_eq!(
        (shown(&given, &[]).len(), shown(&given, &connectors).len()),
        (4, 5)
    );
    let m = made(&given, &connectors);
    same(volume_of(&m.body), 10_392.970_083_981_112, 1e-11);
}

/// Three sections, the connector inside a side of each.
#[test]
fn a_connector_runs_through_three_sections() {
    let given = [
        plain(0.0, square(50.0)),
        plain(40.0, square(30.0)),
        plain(80.0, square(40.0)),
    ];
    let m = made(&given, &[vec![on(0, 0.5), on(0, 0.7), on(0, 0.4)]]);
    assert_eq!(m.faces.walls.len(), 5);
    // the pin's app at 8bab5bcad1 (`loft_with_rails_shaped`, joins all `false`: the pin's only route
    // taking connectors), as a section without joins is here (PF5353).
    same(volume_of(&m.body), 399_996.475_465_186_5, 1e-12);
}

/// A section drawn the other way round, or in a plane that faces back, has its points where it was
/// drawn and makes the same loft.
#[test]
fn connectors_are_points_of_the_section_as_it_was_drawn() {
    let given = [plain(0.0, square(50.0)), plain(80.0, square(30.0))];
    let connectors = [vec![on(0, 0.5), on(0, 0.75)], vec![on(2, 0.25), on(1, 0.5)]];
    let want = volume_of(&made(&given, &connectors).body);
    let reversed: Vec<Segment> = {
        let mut p = [[30.0, -30.0], [30.0, 30.0], [-30.0, 30.0], [-30.0, -30.0]];
        p.reverse();
        polygon(&p)
    };
    // From (-30, -30) up, along the top, down, and back along the bottom.
    let back = [vec![on(0, 0.5), on(2, 0.25)], vec![on(2, 0.25), on(1, 0.5)]];
    let edges = |s: &[Section], c: &[Vec<SectionPoint>]| {
        let shown = shown(s, c);
        let at = places(s, &shown);
        assert_eq!(shown.iter().filter(|c| c.given.is_some()).count(), 2);
        for (e, p) in shown.iter().zip(&at) {
            if let Some(c) = e.given {
                assert!(near(p[1], [[30.0, 15.0], [0.0, 30.0]][c]), "{p:?}");
            }
        }
    };
    let other = [given[0].clone(), plain(80.0, reversed)];
    edges(&given, &connectors);
    edges(&other, &back);
    same(volume_of(&made(&other, &back).body), want, 1e-12);
    // Facing down, x stays and y turns over.
    let down = Frame::new(
        Point3::new(0.0, 0.0, 80.0),
        Vec3::new(0.0, 0.0, -1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let over = polygon(&[[30.0, 30.0], [30.0, -30.0], [-30.0, -30.0], [-30.0, 30.0]]);
    let other = [given[0].clone(), Section::new(down, over)];
    same(volume_of(&made(&other, &connectors).body), want, 1e-12);
}

fn straight(a: [f64; 3], b: [f64; 3]) -> NurbsCurve<3> {
    let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    NurbsCurve::new(knots, vec![a, b], None).unwrap()
}

/// A rail the connectors leave on one side on the first section and on the other on the second.
#[test]
fn a_connector_that_crosses_a_rail_is_refused() {
    let square = plain(0.0, square(50.0)).with_joins(vec![false; 4]);
    let given = [square, plain(80.0, circle(30.0, Sense::Forward))];
    let connectors = [
        vec![on(0, 0.0), on(0, 0.875)],
        vec![on(2, 0.0), on(0, 0.375)],
    ];
    let to = |degrees: f64| {
        let t = degrees.to_radians();
        let rail = straight(
            [50.0, 0.0, 0.0],
            [30.0 * fmath::cos(t), 30.0 * fmath::sin(t), 80.0],
        );
        loft_connectors(
            &given,
            &how(&connectors),
            &[rail],
            &mut PlainCx::new().cx(&Document::default()),
        )
    };
    let why = LoftRefusal::ConnectorCrossesRail {
        connector: 1,
        rail: 0,
        section: 1,
    };
    assert_eq!(refusal(to(200.0)), why);
    // Between them it turns the corner there: 45 degrees on the square's side is at 0 without it.
    let edges = to(20.0).unwrap();
    let at = places(&given, &edges);
    let corner = at.iter().find(|p| near(p[0], [50.0, 50.0])).unwrap();
    let want = 20.0 + 45.0 * 115.0 / 135.0;
    assert!(
        apart(angle(corner[1]), f64::to_radians(want)) < 1e-9,
        "{corner:?}"
    );
}

/// Connectors of open sections: at the ends of both, of one alone, crossing, meeting, and on a
/// section that runs the other way.
#[test]
fn connectors_of_open_sections_keep_their_order() {
    let line = |a: Q, b: Q| Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]));
    let given = [
        plain(0.0, vec![line([0.0, 0.0], [100.0, 0.0])]),
        plain(40.0, vec![line([0.0, 10.0], [80.0, 20.0])]),
    ];
    let cx = &mut PlainCx::new();
    let mut at = |s: &[Section], c: &[[f64; 2]]| {
        let c: Vec<_> = c.iter().map(|c| vec![on(0, c[0]), on(0, c[1])]).collect();
        let edges = open_connectors(s, &c, &mut cx.cx(&Document::default()))?;
        let made = loft_open(s, &c, &mut cx.cx(&Document::default()))?;
        clean(&made.body);
        let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
        let tol = RelAccuracy::new(1e-11).unwrap();
        let area = area(&made.body, tol, &mut Scratch::new(), budget, stop);
        let given: Vec<_> = edges.iter().map(|e| e.given).collect();
        Ok::<_, MakeError>((given, places(s, &edges), area.unwrap().value))
    };
    let (names, _, _) = at(&given, &[[1.0, 1.0], [0.4, 0.5], [0.0, 0.0]]).unwrap();
    assert_eq!(names, [Some(2), Some(1), Some(0)]);
    let (names, forward, area) = at(&given, &[[0.5, 0.75], [0.25, 0.5]]).unwrap();
    assert_eq!(names, [None, Some(1), Some(0), None]);
    let end = LoftRefusal::ConnectorAtEnd {
        connector: 0,
        section: 1,
    };
    assert_eq!(refusal(at(&given, &[[0.5, 0.0]])), end);
    let cross = LoftRefusal::ConnectorsCross {
        first: 0,
        second: 1,
        section: 1,
    };
    assert_eq!(refusal(at(&given, &[[0.25, 0.75], [0.75, 0.25]])), cross);
    let meet = LoftRefusal::ConnectorsCoincide {
        first: 0,
        second: 1,
        section: 1,
    };
    assert_eq!(refusal(at(&given, &[[0.25, 0.5], [0.75, 0.5]])), meet);
    let back = plain(40.0, vec![line([80.0, 20.0], [0.0, 10.0])]);
    let turned = [given[0].clone(), back];
    let (names, backward, other) = at(&turned, &[[0.5, 0.25], [0.25, 0.5]]).unwrap();
    assert_eq!(names, [None, Some(1), Some(0), None]);
    for (a, b) in forward.iter().flatten().zip(backward.iter().flatten()) {
        assert!(near(*a, *b));
    }
    same(other, area, 1e-12);
}

/// A guide whose one rail goes through the first corners, the stations the skin's own rows (as
/// `loft.rs`'s).
struct Corners {
    rails: Vec<NurbsCurve<3>>,
}

impl Guides for Corners {
    fn rails(&self) -> &[NurbsCurve<3>] {
        &self.rails
    }

    fn nodes(&self, wire: &Wire<'_>) -> Result<Vec<RailNode>, LoftError> {
        let t = match wire.at {
            WireAt::Section(k) => k as f64,
            WireAt::Station { span, f } => span as f64 + f,
        };
        Ok(vec![RailNode { t, u: 0.0 }])
    }

    fn station(
        &self,
        _span: usize,
        _f: f64,
        skin: &NurbsCurve<3>,
    ) -> Result<NurbsCurve<3>, LoftError> {
        Ok(skin.clone())
    }
}

/// A square and its double, 10 above, with a connector in the middle of the first side of each,
/// held by `loft_guided` to the rail through their first corners: the loft has the walls the
/// connector makes, as `loft` gives them, and is still the frustum, `h (A1 + A2 + sqrt(A1 A2)) / 3`.
#[test]
fn a_guided_loft_has_the_walls_its_connectors_make_and_is_the_frustum() {
    let given = [plain(0.0, square(5.0)), plain(10.0, square(10.0))];
    let connectors = [vec![on(0, 0.5), on(0, 0.5)]];
    let rail = straight([5.0, -5.0, 0.0], [10.0, -10.0, 10.0]);
    let guide = Corners { rails: vec![rail] };
    // held to the resolution (the finest a guided loft takes), as `loft.rs` holds its frustum
    let tol = Accuracy::new(Length::from_mm(
        Document::default().resolution().zone().mm(),
    ))
    .unwrap();
    let plainly = made(&given, &connectors);
    let m = loft_guided(
        &given,
        &how(&connectors),
        &guide,
        tol,
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap();
    clean(&m.body);
    // the side's middle is a vertex of every section, so the first side is two walls
    assert_eq!(shown(&given, &connectors).len(), 5);
    assert_eq!(m.faces.walls.len(), 5);
    assert_eq!(m.body.faces().count(), plainly.body.faces().count());
    same(
        volume_of(&m.body),
        10.0 * (100.0 + 400.0 + 200.0) / 3.0,
        1e-9,
    );
    // Without the connector it is four walls, and the same body.
    let alone = loft_guided(
        &given,
        &Loft::new(LoftRules::as_saved()),
        &guide,
        tol,
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap();
    assert_eq!(alone.faces.walls.len(), 4);
    same(volume_of(&alone.body), volume_of(&m.body), 1e-12);
}

/// The blade of `loft_spirals.rs`, the rectangle 40 x 0.4 turned a whole turn over 60 on a spiral
/// through each corner, with a connector in the middle of each long side: the walls are one more
/// each, and the body is the blade's closed forms (volume 40 x 0.4 x 60, area the ends and the
/// helicoid strips).
#[test]
fn a_loft_on_spirals_has_the_walls_its_connectors_make_and_is_the_blade() {
    let (a, b, h) = (20.0, 0.2, 60.0);
    let base = [[-a, -b], [a, -b], [a, b], [-a, b]];
    let rectangle = polygon(&base);
    let given = [plain(0.0, rectangle.clone()), plain(h, rectangle)];
    let spirals: Vec<Spiral> = base
        .iter()
        .map(|p| {
            let (r, at) = (fmath::hypot(p[0], p[1]), fmath::atan2(p[1], p[0]));
            Spiral {
                axis: given[0].frame,
                radius: [r, r],
                angle: [at, at + TAU],
                height: [0.0, h],
            }
        })
        .collect();
    let tol = Accuracy::new(Length::from_mm(2e-5)).unwrap();
    let spiralled = |connectors: &[Vec<SectionPoint>]| {
        loft_spirals(
            &given,
            &how(connectors),
            &spirals,
            RailFit::Scale,
            tol,
            &mut PlainCx::new().cx(&Document::default()),
        )
        .unwrap()
    };
    // Volume and area of the blade: the ends and, for each half width, the helicoid strip
    // `W(a) = h (a sqrt(1 + k^2 a^2) + asinh(k a) / k)`, `k = 2 pi / h`.
    let k = TAU / h;
    let w = |a: f64| {
        h * (a * (1.0 + k * k * a * a).sqrt() + fmath::ln(k * a + (1.0 + k * k * a * a).sqrt()) / k)
    };
    let (want_volume, want_area) = (
        2.0 * a * 2.0 * b * h,
        2.0 * 4.0 * a * b + 2.0 * w(a) + 2.0 * w(b),
    );
    let sound = |m: &Made<LoftFaces>| {
        let found = scx_check::check(
            &m.body,
            &mut PlainCx::new().cx(&Document::default()),
            Scope::Import,
        )
        .unwrap();
        assert!(found.is_clean(), "{found:?}");
        let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
        let tol = RelAccuracy::new(1e-12).unwrap();
        let got_area = area(&m.body, tol, &mut Scratch::new(), budget, stop)
            .unwrap()
            .value;
        same(volume_of(&m.body), want_volume, 1e-6);
        same(got_area, want_area, 1e-6);
    };
    let alone = spiralled(&[]);
    assert_eq!(alone.faces.walls.len(), 4);
    sound(&alone);
    // a connector in the middle of each long side, which the rails do not cross
    let connectors = [vec![on(0, 0.5), on(0, 0.5)], vec![on(2, 0.5), on(2, 0.5)]];
    let m = spiralled(&connectors);
    assert_eq!(m.faces.walls.len(), 6);
    assert_eq!(shown(&given, &connectors).len(), 6);
    sound(&m);
}

/// A connector inside a side of two squares drawn each side apart (joins all false) cuts the
/// side into two lines, not a joint of two curves: the walls stay flat and the loft takes the
/// flat route, as with no joins, its volume the ruled solid's.
#[test]
fn a_connector_inside_a_side_drawn_apart_keeps_the_walls_flat() {
    let apart = |z: f64, segments: Vec<Segment>| {
        let joins = vec![false; segments.len()];
        plain(z, segments).with_joins(joins)
    };
    let given = [apart(0.0, square(50.0)), apart(40.0, square(30.0))];
    let connectors = [vec![on(0, 0.3), on(0, 0.6)]];
    let m = made(&given, &connectors);
    assert!(
        m.body
            .faces()
            .all(|f| matches!(f.surface(), Surface::Plane(_)))
    );
    let at = places(&given, &shown(&given, &connectors));
    same(volume_of(&m.body), ruled(&at, 40.0), 1e-12);
}
