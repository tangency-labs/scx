// Written for solidcorex. Apache-2.0.
//! `raise_band` and `rim_band` (`PT27`) judged against closed forms: a ring's band is an
//! annulus of the given width and height, a polygon rim's band the area between the rim and
//! its mitred inset. Every expected number is a formula of the sizes given.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::too_many_lines
)]

use core::f64::consts::PI;
use scx_brep::op::PlainCx;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_make::{Span, extrude};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_plastic::{Caused, FeatureError, Lip, LipCause, Rim, raise_band, rim_band};

fn doc() -> Document {
    Document::default()
}

fn base() -> Frame {
    Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn volume(b: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-12).unwrap()).with_about(Point3::ORIGIN);
    let m = mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert!(m.error.volume <= 1e-9 * m.volume.abs());
    m.volume
}

fn near(got: f64, want: f64, what: &str) {
    assert!(
        (got - want).abs() <= 1e-8 * want.abs().max(1.0),
        "{what}: got {got}, want {want}"
    );
}

fn circle(r: f64, c: (f64, f64)) -> Vec<Segment> {
    vec![Segment::circle(Point2::new(c.0, c.1), r, Sense::Forward)]
}

fn polygon(c: &[(f64, f64)]) -> Vec<Segment> {
    (0..c.len())
        .map(|i| {
            let (a, b) = (c[i], c[(i + 1) % c.len()]);
            Segment::line(Point2::new(a.0, a.1), Point2::new(b.0, b.1))
        })
        .collect()
}

/// `outer` with one hole, extruded `h` up from the z = 0 plane.
fn rim(outer: Vec<Segment>, hole: Vec<Segment>, h: f64) -> Brep {
    let region = Region::new(outer, vec![hole], doc().resolution()).unwrap();
    extrude(
        &region,
        &base(),
        Span::new(Length::from_mm(0.0), Length::from_mm(h)),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body
}

fn run<T>(f: impl Fn(&mut Cx<'_>) -> T) -> T {
    let doc = doc();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn lip(at: (f64, f64, f64), width: f64, height: f64, rim: Rim) -> Lip {
    Lip {
        at: Point3::new(at.0, at.1, at.2),
        width,
        height,
        rim,
    }
}

/// The band raised, the same twice, the input unchanged.
fn raised(body: &Brep, l: &Lip) -> Result<Brep, FeatureError<LipCause>> {
    let before = body.clone();
    let a = run(|cx| raise_band(body, l, cx));
    let b = run(|cx| raise_band(body, l, cx));
    assert!(body.same_content(&before), "input unchanged");
    match (&a, &b) {
        (Ok(a), Ok(b)) => assert!(a.body.body().same_content(b.body.body()), "same twice"),
        (Err(a), Err(b)) => assert_eq!(a.to_string(), b.to_string()),
        _ => panic!("one run failed and the other did not"),
    }
    a.map(|f| f.body.body().clone())
}

fn cause(e: FeatureError<LipCause>) -> LipCause {
    match e {
        FeatureError::Op { cause, .. } => cause,
        e => panic!("not an op failure: {e}"),
    }
}

const R: f64 = 10.0;
const RI: f64 = 6.0;
const H: f64 = 5.0;

fn ring() -> Brep {
    rim(circle(R, (0.0, 0.0)), circle(RI, (0.0, 0.0)), H)
}

#[test]
fn a_band_along_the_outer_circle_adds_an_annulus() {
    let (w, h) = (2.0, 3.0);
    let out = raised(&ring(), &lip((8.0, 0.0, H), w, h, Rim::Outer)).unwrap();
    near(
        volume(&out),
        PI * (R * R - RI * RI) * H + PI * (R * R - (R - w) * (R - w)) * h,
        "ring + band",
    );
    // The rest of the rim, the top, one wall each side of the band and the ring's other faces.
    assert_eq!(
        out.faces().len(),
        ring().faces().len() + 3,
        "rest and top and two walls, face replaced"
    );
}

#[test]
fn a_band_along_the_inner_circle_adds_an_annulus() {
    let (w, h) = (1.5, 2.0);
    let out = raised(&ring(), &lip((8.0, 0.0, H), w, h, Rim::Inner)).unwrap();
    near(
        volume(&out),
        PI * (R * R - RI * RI) * H + PI * ((RI + w) * (RI + w) - RI * RI) * h,
        "ring + inner band",
    );
}

#[test]
fn a_band_wider_than_the_ring_overhangs_the_hole() {
    // The far edge, radius 5, lies inside the hole (radius 6): the band reaches past the other
    // loop and the face left is the underside of the overhang.
    let (w, h) = (5.0, 2.0);
    let out = raised(&ring(), &lip((8.0, 0.0, H), w, h, Rim::Outer)).unwrap();
    near(
        volume(&out),
        PI * (R * R - RI * RI) * H + PI * (R * R - (R - w) * (R - w)) * h,
        "overhanging band",
    );
}

#[test]
fn a_band_as_wide_as_the_ring_is_refused() {
    let c = cause(raised(&ring(), &lip((8.0, 0.0, H), R - RI, 1.0, Rim::Outer)).unwrap_err());
    assert_eq!(c, LipCause::BandFillsRim);
}

#[test]
fn a_band_crossing_the_other_loop_in_part_is_refused() {
    // A hole off the axis: the far edge (radius 6 about the origin) crosses it.
    let body = rim(circle(R, (0.0, 0.0)), circle(3.0, (4.0, 0.0)), H);
    let c = cause(raised(&body, &lip((-8.0, 0.0, H), 4.0, 1.0, Rim::Outer)).unwrap_err());
    assert_eq!(c, LipCause::BandCrossesRim);
}

#[test]
fn a_rectangle_rim_is_mitred() {
    let body = rim(
        polygon(&[(-10.0, -10.0), (10.0, -10.0), (10.0, 10.0), (-10.0, 10.0)]),
        polygon(&[(-4.0, -4.0), (-4.0, 4.0), (4.0, 4.0), (4.0, -4.0)]),
        4.0,
    );
    let out = raised(&body, &lip((7.0, 0.0, 4.0), 2.0, 3.0, Rim::Outer)).unwrap();
    near(
        volume(&out),
        (400.0 - 64.0) * 4.0 + (400.0 - 256.0) * 3.0,
        "rectangle band",
    );
    assert_eq!(
        out.faces().len(),
        10 - 1 + 2 + 8,
        "the rim face replaced by the rest, the top and eight walls"
    );
}

#[test]
fn a_reflex_corner_is_extended_to_the_crossing() {
    // An L: its inset by 2 is the L of the lines moved in, the reflex corner at the crossing.
    let outer = polygon(&[
        (0.0, 0.0),
        (30.0, 0.0),
        (30.0, 10.0),
        (10.0, 10.0),
        (10.0, 30.0),
        (0.0, 30.0),
    ]);
    let hole = polygon(&[(4.0, 4.0), (4.0, 6.0), (6.0, 6.0), (6.0, 4.0)]);
    let body = rim(outer, hole, 4.0);
    let out = raised(&body, &lip((20.0, 5.0, 4.0), 2.0, 1.0, Rim::Outer)).unwrap();
    let inset = 26.0 * 6.0 + 6.0 * 20.0;
    near(
        volume(&out),
        (500.0 - 4.0) * 4.0 + (500.0 - inset),
        "L band",
    );
}

/// The rectangle `2 x` by `2 y` about the origin, its corners cut at 45 degrees `c` along each side.
fn chamfered(x: f64, y: f64, c: f64) -> Vec<(f64, f64)> {
    vec![
        (-x + c, -y),
        (x - c, -y),
        (x, -y + c),
        (x, y - c),
        (x - c, y),
        (-x + c, y),
        (-x, y - c),
        (-x, -y + c),
    ]
}

/// What the lip `w` wide and 3 high on `body`'s rim at `at` adds for each millimetre of its
/// height, and the area of the band's footprint: one number, or one cause.
fn both(body: &Brep, at: (f64, f64, f64), w: f64, rim: Rim) -> Result<f64, String> {
    let up = raised(body, &lip(at, w, 3.0, rim))
        .map(|b| (volume(&b) - volume(body)) / 3.0)
        .map_err(|e| cause(e).name().to_owned());
    let at = Point3::new(at.0, at.1, at.2);
    let band = rim_band(body, at, w, 0.0, rim, &doc())
        .map(|b| b.region.area())
        .map_err(|e| e.name().to_owned());
    match (up, band) {
        (Ok(a), Ok(b)) => {
            near(a, b, &format!("{w} wide, raised and drawn"));
            Ok(a)
        }
        (a, b) => {
            assert_eq!(a, b, "{w} wide, raised and drawn");
            a
        }
    }
}

/// A rim's edge shorter than the lip's corners take from it: the band is the closed form's while
/// something of the edge is left, and past that it is refused by name, not made with a far edge
/// that crosses itself. A side of 1 mm at each corner, cut at 45 degrees, is gone at `1.707`; a rib
/// 1 mm wide that stands into the opening at half a millimetre.
#[test]
fn a_band_that_closes_an_edge_is_refused() {
    let opening = polygon(&[(-16.0, -11.0), (-16.0, 11.0), (16.0, 11.0), (16.0, -11.0)]);
    let body = rim(polygon(&chamfered(20.0, 15.0, 1.0)), opening, 4.0);
    let gone = 1.0 / (2.0 - 2.0_f64.sqrt());
    for w in [0.1, 0.5, 1.0, 1.5, 1.7, 1.75, 2.0, 2.5, 3.0, 3.9, 4.5] {
        let got = both(&body, (18.0, 0.0, 4.0), w, Rim::Outer);
        if w < gone {
            // the corners the far edge has still cut, each a right triangle of this side
            let left = 1.0 - w / gone;
            let far = (40.0 - 2.0 * w) * (30.0 - 2.0 * w) - 2.0 * left * left;
            near(
                got.unwrap(),
                1200.0 - 2.0 - far,
                &format!("cut corners, {w} wide"),
            );
        } else {
            assert_eq!(got, Err("offset_closes_edge".to_owned()), "{w} wide");
        }
    }
    let ribbed = polygon(&[
        (-6.0, -6.0),
        (-6.0, 6.0),
        (6.0, 6.0),
        (6.0, 0.5),
        (3.0, 0.5),
        (3.0, -0.5),
        (6.0, -0.5),
        (6.0, -6.0),
    ]);
    let body = rim(polygon(&chamfered(20.0, 15.0, 1.0)), ribbed, 4.0);
    for w in [0.1, 0.4, 0.6, 2.0] {
        let got = both(&body, (-10.0, 0.0, 4.0), w, Rim::Inner);
        if w < 0.5 {
            let far = (12.0 + 2.0 * w) * (12.0 + 2.0 * w) - 3.0 * (1.0 - 2.0 * w);
            near(got.unwrap(), far - (144.0 - 3.0), &format!("rib, {w} wide"));
        } else {
            assert_eq!(got, Err("offset_closes_edge".to_owned()), "{w} wide");
        }
    }
}

/// A lip wider than half its rim's outline has its far edge turned inside out, a sound rectangle
/// again but the wrong one: refused.
#[test]
fn a_band_past_the_middle_of_its_rim_is_refused() {
    let body = rim(
        polygon(&[(-10.0, -10.0), (10.0, -10.0), (10.0, 10.0), (-10.0, 10.0)]),
        polygon(&[(-8.0, -8.0), (-8.0, 8.0), (8.0, 8.0), (8.0, -8.0)]),
        4.0,
    );
    for (w, far) in [(1.0, 18.0), (5.0, 10.0), (9.9, 0.2)] {
        let got = both(&body, (9.0, 0.0, 4.0), w, Rim::Outer).unwrap();
        near(got, 400.0 - far * far, &format!("{w} wide"));
    }
    // at 10 nothing is left of the far edge, and at 20 its first corner cuts a side to nothing
    for w in [10.0, 10.1, 12.0, 19.9, 20.0, 20.1, 25.0] {
        let got = both(&body, (9.0, 0.0, 4.0), w, Rim::Outer);
        assert_eq!(got, Err("offset_closes_edge".to_owned()), "{w} wide");
    }
}

/// Two broad parts of a rim joined by a neck: a lip wider than half the neck closes no edge, but
/// its far edges pass each other there. The neck is 4 mm wide.
#[test]
fn a_band_that_closes_a_neck_is_refused() {
    let outer = polygon(&[
        (0.0, -15.0),
        (30.0, -15.0),
        (30.0, -2.0),
        (50.0, -2.0),
        (50.0, -15.0),
        (80.0, -15.0),
        (80.0, 15.0),
        (50.0, 15.0),
        (50.0, 2.0),
        (30.0, 2.0),
        (30.0, 15.0),
        (0.0, 15.0),
    ]);
    let hole = polygon(&[(11.0, -4.0), (11.0, 4.0), (19.0, 4.0), (19.0, -4.0)]);
    let body = rim(outer, hole, 4.0);
    for w in [0.5, 1.5, 1.9, 2.1, 3.0] {
        let got = both(&body, (5.0, 0.0, 4.0), w, Rim::Outer);
        if w < 2.0 {
            let side = 30.0 - 2.0 * w;
            let far = 2.0 * side * side + (20.0 + 2.0 * w) * (4.0 - 2.0 * w);
            near(got.unwrap(), 1880.0 - far, &format!("neck, {w} wide"));
        } else {
            assert_eq!(got, Err("profile".to_owned()), "{w} wide");
        }
    }
}

/// The rectangle `2 x` by `2 y`, its corners rounded by `r`.
fn rounded(x: f64, y: f64, r: f64) -> Vec<Segment> {
    let p = |x: f64, y: f64| Point2::new(x, y);
    let corner =
        |cx: f64, cy: f64, a: Point2, b: Point2| Segment::arc(p(cx, cy), a, b, Sense::Forward);
    let (i, j) = (x - r, y - r);
    vec![
        Segment::line(p(-i, -y), p(i, -y)),
        corner(i, -j, p(i, -y), p(x, -j)),
        Segment::line(p(x, -j), p(x, j)),
        corner(i, j, p(x, j), p(i, y)),
        Segment::line(p(i, y), p(-i, y)),
        corner(-i, j, p(-i, y), p(-x, j)),
        Segment::line(p(-x, j), p(-x, -j)),
        corner(-i, -j, p(-x, -j), p(-i, -y)),
    ]
}

/// Rounded corners: the band is the closed form's while the lip is narrower than their radius, and
/// refused by name past it. Round the opening the corners grow, and any width does.
#[test]
fn a_band_round_rounded_corners_is_refused_past_their_radius() {
    let area = |x: f64, y: f64, r: f64| 4.0 * x * y - (4.0 - PI) * r * r;
    let body = rim(rounded(20.0, 15.0, 1.0), rounded(14.0, 9.0, 1.0), 4.0);
    for w in [0.5, 0.9, 1.1, 1.5, 3.0] {
        let got = both(&body, (17.0, 0.0, 4.0), w, Rim::Outer);
        if w < 1.0 {
            let far = area(20.0 - w, 15.0 - w, 1.0 - w);
            near(
                got.unwrap(),
                area(20.0, 15.0, 1.0) - far,
                &format!("{w} wide"),
            );
        } else {
            assert_eq!(got, Err("offset_closes_arc".to_owned()), "{w} wide");
        }
        let got = both(&body, (17.0, 0.0, 4.0), w, Rim::Inner).unwrap();
        let far = area(14.0 + w, 9.0 + w, 1.0 + w);
        near(
            got,
            far - area(14.0, 9.0, 1.0),
            &format!("opening, {w} wide"),
        );
    }
}

#[test]
fn an_arc_meeting_a_line_at_a_corner_is_refused_by_name() {
    // A half disc: the arc meets the diameter at right angles.
    let half = vec![
        Segment::line(Point2::new(-10.0, 0.0), Point2::new(10.0, 0.0)),
        Segment::arc(
            Point2::new(0.0, 0.0),
            Point2::new(10.0, 0.0),
            Point2::new(-10.0, 0.0),
            Sense::Forward,
        ),
    ];
    let body = rim(half, circle(2.0, (0.0, 4.0)), 3.0);
    let c = cause(raised(&body, &lip((0.0, 8.0, 3.0), 1.0, 1.0, Rim::Outer)).unwrap_err());
    assert_eq!(c, LipCause::ArcAtCorner);
    assert_eq!(c.name(), "arc_at_corner");
}

#[test]
fn sizes_and_places_are_refused_by_cause() {
    let b = ring();
    assert_eq!(
        cause(raised(&b, &lip((8.0, 0.0, H), 0.0, 1.0, Rim::Outer)).unwrap_err()),
        LipCause::Size
    );
    assert_eq!(
        cause(raised(&b, &lip((8.0, 0.0, H), 1.0, f64::NAN, Rim::Outer)).unwrap_err()),
        LipCause::Size
    );
    // The hole's floor: there is no face of the ring there.
    assert_eq!(
        cause(raised(&b, &lip((0.0, 0.0, H), 1.0, 1.0, Rim::Outer)).unwrap_err()),
        LipCause::NoFace
    );
    // A side wall is a face but not a plane.
    assert_eq!(
        cause(raised(&b, &lip((R, 0.0, 2.0), 1.0, 1.0, Rim::Outer)).unwrap_err()),
        LipCause::NoFace
    );
}

#[test]
fn a_rim_band_is_the_exact_footprint() {
    let (w, free) = (2.0, 1.0);
    let band = rim_band(
        &ring(),
        Point3::new(8.0, 0.0, H),
        w,
        free,
        Rim::Outer,
        &doc(),
    )
    .unwrap();
    near(
        band.region.area(),
        PI * ((R + free) * (R + free) - (R - w) * (R - w)),
        "outer band area",
    );
    assert!(
        (band.plane.z().as_vec().dot(Vec3::new(0.0, 0.0, 1.0)) - 1.0).abs() < 1e-12,
        "up"
    );
    let inner = rim_band(
        &ring(),
        Point3::new(8.0, 0.0, H),
        w,
        free,
        Rim::Inner,
        &doc(),
    )
    .unwrap();
    near(
        inner.region.area(),
        PI * ((RI + w) * (RI + w) - (RI - free) * (RI - free)),
        "inner band area",
    );
    assert_eq!(
        rim_band(
            &ring(),
            Point3::new(8.0, 0.0, H),
            -1.0,
            0.0,
            Rim::Outer,
            &doc()
        )
        .unwrap_err(),
        LipCause::Size
    );
}

/// A side of the rim too short to be told from nothing at the body's size is not closed by an
/// offset that does not move it: the band drawn up to the rim itself is there, with the short
/// side in a corner that stands into the face or out of it.
#[test]
fn a_band_up_to_the_rim_keeps_its_short_sides() {
    let c = 1e-4;
    let opening = polygon(&[(-5.0, -5.0), (-5.0, 0.0), (0.0, 0.0), (0.0, -5.0)]);
    // an L, the corner at (5, 5) cut across by 0.00014
    let outer = polygon(&[
        (-20.0, -20.0),
        (20.0, -20.0),
        (20.0, 5.0),
        (5.0 + c, 5.0),
        (5.0, 5.0 + c),
        (5.0, 20.0),
        (-20.0, 20.0),
    ]);
    let body = rim(outer, opening, 4.0);
    let at = Point3::new(-10.0, -10.0, 4.0);
    let band = |free| rim_band(&body, at, 1.0, free, Rim::Outer, &doc());
    // its length along the rim, five corners it is mitred at, and the two half ones it goes round
    let round = 160.0 - 2.0 * c + c * 2.0_f64.sqrt();
    let area = round - 5.0 + 2.0 * (2.0_f64.sqrt() - 1.0);
    near(
        band(0.0).unwrap().region.area(),
        area,
        "the band up to the rim",
    );
    // moved out by more than the short side holds, that side is closed
    assert_eq!(band(1.0).unwrap_err(), LipCause::OffsetClosesEdge);
}

/// A short side between two round corners is moved as a whole: a band goes round it at any width
/// under their radius, whether the side can be told from nothing at the body's size or not.
#[test]
fn a_band_keeps_a_short_side_between_round_corners() {
    let area = |x: f64, y: f64, r: f64| 4.0 * x * y - (4.0 - PI) * r * r;
    let opening = polygon(&[(-5.0, -0.2), (5.0, -0.2), (5.0, 0.2), (-5.0, 0.2)]);
    for y in [1.001, 1.000_05] {
        let body = rim(rounded(20.0, y, 1.0), opening.clone(), 4.0);
        for w in [0.1, 0.5] {
            let at = Point3::new(-10.0, 0.0, 4.0);
            let band = rim_band(&body, at, w, 0.0, Rim::Outer, &doc()).unwrap();
            let want = area(20.0, y, 1.0) - area(20.0 - w, y - w, 1.0 - w);
            near(band.region.area(), want, &format!("{y}, {w} wide"));
        }
    }
}
