// Written for solidcorex. Apache-2.0.
//! Lofts by the earlier rules a design may have been made with (`LoftRules`, PF12417): sections spaced by
//! their weighted control points, square ends left by each control point's own distance, and
//! stations that may lean. The recorded volumes and areas are solidcore's for the same sections
//! by the same rules, at the pin 42939542c5, except where a test says otherwise.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::{FRAC_PI_2, TAU};

use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_curve::{Circle, Curve};
use scx_make::loft::{
    CurveSection, Loft, LoftEnd, LoftRules, Section, SectionPoint, SpaceEnds, loft,
    loft_centerline_by, loft_end_frames, loft_rails, loft_rails_space_by, loft_sheet_with_ends_by,
};
use scx_make::{PatchSide, Path, Piece, RailFit};
use scx_mass::{RelAccuracy, area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_planar::Segment;
use scx_testkit::bodies::check::{Tolerance, violations};

const PLAIN: LoftRules = LoftRules::as_saved();
const SPACED: LoftRules = PLAIN.with_weighted_spacing(true);
const OWN: LoftRules = PLAIN.with_own_end_speeds(true);
const LEANING: LoftRules = PLAIN.with_leaning_stations(true);

fn level(z: f64) -> Frame {
    Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap()
}

fn within() -> RelAccuracy {
    RelAccuracy::new(1e-11).unwrap()
}

#[track_caller]
fn volume_of(body: &Brep) -> f64 {
    assert!(violations(&body.edit(), Tolerance::default()).is_empty());
    let mut budget = Budget::unlimited();
    volume(
        body,
        within(),
        &mut Scratch::new(),
        &mut budget,
        &Stop::new(),
    )
    .unwrap()
    .value
}

#[track_caller]
fn area_of(body: &Brep) -> f64 {
    assert!(violations(&body.edit(), Tolerance::default()).is_empty());
    let mut budget = Budget::unlimited();
    area(
        body,
        within(),
        &mut Scratch::new(),
        &mut budget,
        &Stop::new(),
    )
    .unwrap()
    .value
}

#[track_caller]
fn is(got: f64, expected: f64) {
    assert!(
        (got / expected - 1.0).abs() < 1e-9,
        "{got}, expected {expected}"
    );
}

fn circle([x, y, r]: [f64; 3], z: f64) -> Section {
    let round = Segment::circle(Point2::new(x, y), r, Sense::Forward);
    Section::new(level(z), vec![round])
}

/// Three lines round a rectangle of half sides `w` and `h` about (`x`, `y`) and an arc of half
/// angle `b` over its top: four corners, and an arc of another weight for every `b`.
fn arched([x, y, w, h, b]: [f64; 5], z: f64, by: [f64; 2]) -> Section {
    let (x, y) = (x + by[0], y + by[1]);
    let corner = |i: f64, j: f64| Point2::new(x + i * w, y + j * h);
    let middle = Point2::new(x, y + h - w / fmath::tan(b));
    Section::new(
        level(z),
        vec![
            Segment::line(corner(-1.0, -1.0), corner(1.0, -1.0)),
            Segment::line(corner(1.0, -1.0), corner(1.0, 1.0)),
            Segment::arc(middle, corner(1.0, 1.0), corner(-1.0, 1.0), Sense::Forward),
            Segment::line(corner(-1.0, 1.0), corner(-1.0, -1.0)),
        ],
    )
}

fn arches(by: [f64; 2]) -> [Section; 3] {
    [
        arched([50.0, 20.0, 10.0, 8.0, 0.5], 0.0, by),
        arched([53.0, 21.0, 7.0, 9.0, 0.75], 20.0, by),
        arched([49.0, 22.0, 12.0, 6.0, 0.4], 50.0, by),
    ]
}

fn solid(sections: &[Section], ends: [LoftEnd; 2], rules: LoftRules) -> f64 {
    let doc = Document::default();
    let how = Loft::new(LoftRules::as_saved())
        .with_ends(ends[0], ends[1])
        .with_rules(rules);
    let made = loft(sections, &how, &mut PlainCx::new().cx(&doc)).unwrap();
    volume_of(&made.body)
}

fn square(order: usize) -> LoftEnd {
    LoftEnd::Square { weight: 1.0, order }
}

const FREE: [LoftEnd; 2] = [LoftEnd::Free; 2];

/// Arcs that turn by different angles weigh their control points differently: the sections are
/// spaced by those weights when asked, and so by where the origin is. Without it they are not.
#[test]
fn weighted_spacing_is_by_the_weighted_points() {
    let (near, far) = (arches([0.0; 2]), arches([300.0, -200.0]));
    is(solid(&near, FREE, SPACED), 15_106.217_333_567_025);
    is(solid(&far, FREE, SPACED), 15_124.978_792_080_223);
    is(solid(&far, FREE, PLAIN), solid(&near, FREE, PLAIN));
}

/// Two circles beside each other with both ends square: each control point's own distance, for
/// every order of the end; with three sections and arcs, together with the weighted spacing.
#[test]
fn square_ends_leave_by_their_own_distances() {
    let circles = [circle([0.0, 0.0, 10.0], 0.0), circle([5.0, 2.0, 6.0], 20.0)];
    for (order, own) in [
        (1, 4_146.885_226_406_237),
        (2, 4_183.958_353_341_901),
        (3, 4_198.121_257_063_402),
    ] {
        let ends = [square(order); 2];
        is(solid(&circles, ends, OWN), own);
        assert!((solid(&circles, ends, PLAIN) / own - 1.0).abs() > 1e-5);
    }
    let both = OWN.with_weighted_spacing(true);
    is(
        solid(&arches([0.0; 2]), [square(2), square(1)], both),
        15_578.173_556_198_297,
    );
}

/// The sheet of two circles, both ends square.
#[test]
fn a_sheet_takes_the_rules() {
    let doc = Document::default();
    let sides = [([10.0, 5.0, 10.0], 0.0), ([14.0, 5.0, 6.0], 20.0)].map(|([x, y, r], z)| {
        let at = Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap();
        let round = Circle::new(at, Length::from_mm(r), Sense::Forward).unwrap();
        let whole = Extent1d::new(0.0, TAU).unwrap();
        vec![PatchSide::new(Curve::Circle(round), whole)]
    });
    let sheet = |rules| {
        let mut run = PlainCx::new();
        let ends = [square(1); 2];
        loft_sheet_with_ends_by(&sides, ends, rules, &mut run.cx(&doc)).unwrap()
    };
    is(area_of(&sheet(OWN).body), 1_040.502_979_468_229);
    assert!((area_of(&sheet(PLAIN).body) / 1_040.502_979_468_229 - 1.0).abs() > 1e-6);
}

/// The end frames are those of the loft made by the same rules: spaced otherwise, the loft
/// leaves its first section at another speed.
#[test]
fn end_frames_are_of_the_loft_made_by_the_rules() {
    let doc = Document::default();
    let at = [SectionPoint {
        segment: 2,
        fraction: 0.5,
    }; 2];
    let speed = |rules| {
        let how = Loft::new(LoftRules::as_saved()).with_rules(rules);
        let mut run = PlainCx::new();
        let frames = loft_end_frames(&arches([0.0; 2]), &how, at, &mut run.cx(&doc)).unwrap();
        frames[0].speed
    };
    assert!((speed(SPACED) / speed(PLAIN) - 1.0).abs() > 1e-5);
}

/// Along a quarter circle, sections square to it.
#[test]
fn a_centreline_loft_takes_the_spacing() {
    let doc = Document::default();
    let bend = Piece::Arc {
        centre: Point3::new(60.0, 0.0, 0.0),
        axis: Vec3::Y.normalized().unwrap(),
        start: Point3::ORIGIN,
        angle: FRAC_PI_2,
    };
    let on = |angle: f64, [w, h, b]: [f64; 3]| {
        let (s, c) = (fmath::sin(angle), fmath::cos(angle));
        let at = Point3::new(60.0 - 60.0 * c, 0.0, 60.0 * s);
        let frame = Frame::new(at, Vec3::new(s, 0.0, c), Vec3::new(c, 0.0, -s)).unwrap();
        Section::new(frame, arched([0.0, 0.0, w, h, b], 0.0, [0.0; 2]).segments)
    };
    let sections = [on(0.0, [6.0, 4.0, 0.5]), on(FRAC_PI_2, [8.0, 3.0, 0.7])];
    let path = Path::new(&[bend], doc.resolution()).unwrap();
    let made = |rules| {
        let mut run = PlainCx::new();
        let made = loft_centerline_by(&sections, path.clone(), rules, &mut run.cx(&doc));
        volume_of(&made.unwrap().body)
    };
    is(made(SPACED), 11_201.355_321_401_85);
}

fn bezier(points: &[[f64; 3]]) -> NurbsCurve<3> {
    let degree = points.len() - 1;
    let mut knots = vec![0.0; degree + 1];
    knots.extend(vec![1.0; degree + 1]);
    let knots = KnotVector::new(degree, knots).unwrap();
    NurbsCurve::new(knots, points.to_vec(), None).unwrap()
}

/// From `a` to `b`, its middle off the chord by `by`.
fn bowed(a: [f64; 3], b: [f64; 3], by: [f64; 3]) -> NurbsCurve<3> {
    let middle = core::array::from_fn(|i| (a[i] + b[i]) / 2.0 + 2.0 * by[i]);
    bezier(&[a, middle, b])
}

fn tolerance() -> Accuracy {
    Accuracy::new(Length::from_mm(1e-4)).unwrap()
}

/// A square lofted along three bowed rails to one on a plane that leans: its stations' planes turn,
/// so that a station that may lean does.
#[test]
fn stations_along_three_rails_lean_when_asked() {
    let doc = Document::default();
    let (s, c) = (fmath::sin(0.35), fmath::cos(0.35));
    let tilted = Frame::new(
        Point3::new(0.0, 0.0, 60.0),
        Vec3::new(s, 0.0, c),
        Vec3::new(c, 0.0, -s),
    );
    let corners = [[-1.0, -1.0], [1.0, -1.0], [1.0, 1.0], [-1.0, 1.0]];
    let drawn = |frame, h: f64| {
        let at = |i: usize| Point2::new(h * corners[i % 4][0], h * corners[i % 4][1]);
        Section::new(
            frame,
            (0..4).map(|i| Segment::line(at(i), at(i + 1))).collect(),
        )
    };
    let sections = [drawn(level(0.0), 10.0), drawn(tilted.unwrap(), 8.0)];
    let bows = [[-4.0, -1.0, 0.0], [5.0, 0.0, 0.0], [3.0, 4.0, 0.0]];
    let rails: Vec<_> = (0..3)
        .map(|i| {
            let [x, y] = corners[i];
            let end = [8.0 * x * c, 8.0 * y, 60.0 - 8.0 * x * s];
            bowed([10.0 * x, 10.0 * y, 0.0], end, bows[i])
        })
        .collect();
    let made = |rules| {
        let how = Loft::new(LoftRules::as_saved()).with_rules(rules);
        let mut run = PlainCx::new();
        let cx = &mut run.cx(&doc);
        let made = loft_rails(&sections, &how, &rails, RailFit::Scale, tolerance(), cx);
        volume_of(&made.unwrap().body)
    };
    is(made(SPACED), 29_675.636_041_420_16);
    // Both are held to the rails within 1e-4 mm, not to each other's stations.
    let leaning = made(LEANING.with_weighted_spacing(true));
    let recorded = 29_680.661_567_753_01;
    assert!((leaning / recorded - 1.0).abs() < 1e-8, "{leaning}");
}

/// The point at `u` of the Bézier curve of `points`.
fn on(points: &[[f64; 3]], u: f64) -> [f64; 3] {
    let mut p = points.to_vec();
    while p.len() > 1 {
        let between = |w: &[[f64; 3]]| core::array::from_fn(|i| (1.0 - u) * w[0][i] + u * w[1][i]);
        p = p.windows(2).map(between).collect();
    }
    p[0]
}

/// A tube between two rings in space along three rails, spaced by the rule and leaning.
#[test]
fn a_tube_in_space_takes_the_rules() {
    let doc = Document::default();
    let ring = |k: f64, z: f64| -> Vec<[f64; 3]> {
        let p = [
            [20.0, 0.0, 0.0],
            [26.0, 18.0, 4.0],
            [0.0, 30.0, 12.0],
            [-26.0, 14.0, -6.0],
            [-24.0, -16.0, 5.0],
            [0.0, -28.0, 0.0],
            [22.0, -16.0, -4.0],
            [20.0, 0.0, 0.0],
        ];
        p.iter().map(|[x, y, h]| [x * k, y * k, z + h]).collect()
    };
    let (low, high) = (ring(1.0, 0.0), ring(0.8, 60.0));
    let rails = [0.1, 0.4, 0.8].map(|u| {
        let by = [5.0 * fmath::cos(TAU * u), 4.0 * fmath::sin(TAU * u), 1.0];
        bowed(on(&low, u), on(&high, u), by)
    });
    let sections = [&low, &high].map(|p| CurveSection {
        curve: bezier(p),
        plane: None,
    });
    let made = |rules| {
        let mut run = PlainCx::new();
        let (cx, ends) = (&mut run.cx(&doc), SpaceEnds::Open);
        let fit = RailFit::Scale;
        let made = loft_rails_space_by(&sections, &rails, fit, tolerance(), ends, rules, cx);
        area_of(&made.unwrap().body)
    };
    is(made(SPACED), 6_606.302_485_077_158);
    is(
        made(LEANING.with_weighted_spacing(true)),
        6_606.166_842_314_255,
    );
}
