// Written for solidcorex. Apache-2.0.
//! `scx_taper::extrude` (research 78 TA2) against closed-form truth: frusta of square and
//! circular profiles both ways, a square with a round hole, the triangle's apex, the
//! strip's ridge, the corner rules on a half disc (the pin's 6555.9139, derived here), a
//! quarter disc's apex, a line-arc corner's seam on both walls, and walls that meet below
//! the end refused at the exact height. Every body is checked as a closed solid.
//!
//! The pin's taper tests (`issue_1449_taper_corner_rules.rs`) as outcomes here:
//! - `the_corner_rules_differ_on_a_half_disc`: [`half_disc_extend_has_four_faces`] and
//!   [`half_disc_tangent_matches_its_integral`] (its volume 6555.9139 from the integral,
//!   not copied).
//! - `a_ridge_on_the_far_end_is_still_refused`: changed on purpose. The section closing
//!   to a segment exactly at the span's end is the same solid as one closing at its
//!   height, and is built ([`a_strip_closes_to_its_ridge`]); research 78 §5.6.
//! - The degree-limit cases (`PI/2 - 1e-6`, 90° to 180° read as a tangent) are one rule
//!   here: [`angles_at_or_past_ninety_degrees_are_refused`].

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use core::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI};
use scx_brep::op::PlainCx;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape};
use scx_check::{Class, Scope};
use scx_curve::Curve;
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, UnitVec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_taper::{
    Corner, SQUARE_COS, Span, Taper, TaperError, TaperFaces, TaperRefusal, TaperUnsupported,
    extrude, span_along,
};

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn plain() -> Frame {
    Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn tilted() -> Frame {
    Frame::new(
        Point3::new(1250.0, -2125.0, 600.0),
        Vec3::new(1.0, 2.0, 3.0),
        Vec3::new(-3.0, 0.5, 1.0),
    )
    .unwrap()
}

fn polygon(pts: &[Point2]) -> Vec<Segment> {
    pts.iter()
        .zip(pts.iter().cycle().skip(1))
        .map(|(&a, &b)| Segment::line(a, b))
        .collect()
}

fn region(outer: Vec<Segment>, holes: Vec<Vec<Segment>>) -> Region {
    Region::new(outer, holes, Document::default().resolution()).unwrap()
}

fn taper(
    r: &Region,
    frame: &Frame,
    span: [f64; 2],
    deg: f64,
    corner: Corner,
) -> Result<(Brep, TaperFaces), TaperError> {
    let doc = Document::default();
    extrude(
        r,
        frame,
        Span::new(mm(span[0]), mm(span[1])),
        Taper::new(deg.to_radians(), corner),
        &mut PlainCx::new().cx(&doc),
    )
    .map(|m| (m.body, m.faces))
}

fn built(
    r: &Region,
    frame: &Frame,
    span: [f64; 2],
    deg: f64,
    corner: Corner,
) -> (Brep, TaperFaces) {
    let (b, f) = taper(r, frame, span, deg, corner).unwrap();
    assert_solid(&b);
    (b, f)
}

fn assert_solid(b: &Brep) {
    for e in b.edges() {
        let f: Vec<_> = e.fins().collect();
        if matches!(e.shape(), EdgeShape::Collapsed) {
            // A cone's apex: one use, by the face round it.
            assert_eq!(f.len(), 1, "{:?}", e.id());
            continue;
        }
        assert_eq!(f.len(), 2, "{:?}", e.id());
        assert_ne!(f[0].sense, f[1].sense, "{:?}", e.id());
    }
    let doc = Document::default();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let class = scx_check::check(b, &mut cx, Scope::Import).unwrap().class;
    assert_eq!(class, Class::Solid);
}

fn volume(b: &Brep, about: Point3) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-9).unwrap()).with_about(about);
    mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .volume
}

/// `got` within `rel` of `want`, relative (to `|want|`, at least 1).
fn close(got: f64, want: f64, rel: f64) {
    assert!(
        (got - want).abs() <= rel * want.abs().max(1.0),
        "got {got}, want {want}"
    );
}

fn counts(b: &Brep) -> (usize, usize, usize) {
    (b.faces().len(), b.edges().len(), b.vertices().len())
}

/// A rectangle `a × b` whose sides move in by `z t`: `∫ (a - 2zt)(b - 2zt) dz`.
fn rectangle_volume(a: f64, b: f64, h: f64, t: f64) -> f64 {
    let o = h * t;
    h * (a * b - o * (a + b) + 4.0 * o * o / 3.0)
}

fn square(a: f64) -> Vec<Segment> {
    polygon(&[p(0.0, 0.0), p(a, 0.0), p(a, a), p(0.0, a)])
}

#[test]
fn a_square_frustum_narrows_for_a_positive_angle_and_widens_for_a_negative() {
    let r = region(square(10.0), vec![]);
    for deg in [10.0, -10.0, 30.0] {
        let (b, f) = built(&r, &plain(), [0.0, 4.0], deg, Corner::Extend);
        assert_eq!(counts(&b), (6, 12, 8), "{deg}");
        assert!(!f.ends.is_empty());
        assert_eq!(f.walls[0].len(), 4);
        let t = fmath::tan(deg.to_radians());
        close(
            volume(&b, Point3::new(5.0, 5.0, 2.0)),
            rectangle_volume(10.0, 10.0, 4.0, t),
            1e-9,
        );
    }
    // Positive narrows: less than the prism; negative widens: more.
    let (bn, _) = built(&r, &plain(), [0.0, 4.0], 10.0, Corner::Extend);
    let (bw, _) = built(&r, &plain(), [0.0, 4.0], -10.0, Corner::Extend);
    assert!(volume(&bn, Point3::ORIGIN) < 400.0);
    assert!(volume(&bw, Point3::ORIGIN) > 400.0);
}

#[test]
fn a_rectangle_at_ten_degrees_either_way_has_six_faces() {
    let r = region(
        polygon(&[p(0.0, 0.0), p(6.0, 0.0), p(6.0, 3.0), p(0.0, 3.0)]),
        vec![],
    );
    for deg in [10.0, -10.0] {
        for corner in [Corner::Extend, Corner::Tangent, Corner::Round] {
            let (b, _) = built(&r, &plain(), [0.0, 2.0], deg, corner);
            if deg > 0.0 || corner != Corner::Round {
                assert_eq!(b.faces().len(), 6, "{deg} {corner:?}");
            } else {
                // Rounded outward: a cone at each of the four corners.
                assert_eq!(b.faces().len(), 10, "{deg} {corner:?}");
            }
        }
    }
}

#[test]
fn a_descending_span_and_a_tilted_frame_give_the_same_volume() {
    let r = region(square(10.0), vec![]);
    let want = rectangle_volume(10.0, 10.0, 4.0, fmath::tan(10.0_f64.to_radians()));
    let (b, _) = built(&r, &plain(), [3.0, -1.0], 10.0, Corner::Extend);
    close(volume(&b, Point3::new(5.0, 5.0, 1.0)), want, 1e-9);
    let (b, _) = built(&r, &tilted(), [0.0, 4.0], 10.0, Corner::Extend);
    close(volume(&b, tilted().origin()), want, 1e-8);
    let (b, _) = built(&r, &tilted(), [4.0, 0.0], 10.0, Corner::Extend);
    close(volume(&b, tilted().origin()), want, 1e-8);
}

#[test]
fn a_circular_frustum_matches_its_closed_form() {
    let r = region(
        vec![Segment::circle(p(1.0, -2.0), 5.0, Sense::Forward)],
        vec![],
    );
    for deg in [15.0, -15.0, 0.0] {
        let (b, f) = built(&r, &plain(), [0.0, 3.0], deg, Corner::Extend);
        assert_eq!(b.faces().len(), 3);
        assert!(!f.ends.is_empty());
        let top = 5.0 - 3.0 * fmath::tan(f64::to_radians(deg));
        let want = PI * 3.0 / 3.0 * (25.0 + 5.0 * top + top * top);
        close(volume(&b, Point3::new(1.0, -2.0, 1.5)), want, 1e-9);
    }
}

#[test]
fn a_circle_closes_to_its_apex() {
    let r = region(
        vec![Segment::circle(p(0.0, 0.0), 2.0, Sense::Forward)],
        vec![],
    );
    let (b, f) = built(&r, &plain(), [0.0, 10.0], 45.0, Corner::Extend);
    assert!(f.ends.is_empty());
    assert_eq!(b.faces().len(), 2);
    close(
        volume(&b, Point3::new(0.0, 0.0, 0.5)),
        PI * 4.0 * 2.0 / 3.0,
        1e-9,
    );
}

#[test]
fn a_square_with_a_round_hole_matches_its_integral() {
    let hole = vec![Segment::circle(p(5.0, 5.0), 2.0, Sense::Reversed)];
    let r = region(square(10.0), vec![hole]);
    let (h, t) = (2.0, fmath::tan(10.0_f64.to_radians()));
    let (b, f) = built(&r, &plain(), [0.0, h], 10.0, Corner::Extend);
    assert_eq!(b.faces().len(), 7);
    assert_eq!(f.walls.len(), 2);
    // (10 - 2d)^2 - pi (2 + d)^2, d = z t.
    let hole_v = PI * (4.0 * h + 2.0 * t * h * h + t * t * h * h * h / 3.0);
    close(
        volume(&b, Point3::new(5.0, 5.0, 1.0)),
        rectangle_volume(10.0, 10.0, h, t) - hole_v,
        1e-9,
    );
}

#[test]
fn a_triangle_closes_to_its_apex_with_volume_two() {
    let r = region(polygon(&[p(0.0, 0.0), p(4.0, 0.0), p(0.0, 3.0)]), vec![]);
    let (b, f) = built(&r, &plain(), [0.0, 5.0], 45.0, Corner::Extend);
    assert!(f.ends.is_empty());
    assert_eq!((b.faces().len(), b.vertices().len()), (4, 4));
    let apex = b
        .vertices()
        .map(scx_brep::Vertex::point)
        .find(|q| q.z > 0.5)
        .unwrap();
    assert!(
        (apex - Point3::new(1.0, 1.0, 1.0)).length() < 1e-9,
        "{apex:?}"
    );
    close(volume(&b, Point3::new(1.0, 1.0, 0.25)), 2.0, 1e-9);
}

#[test]
fn a_strip_closes_to_its_ridge() {
    // A 2 × (2 + d) rectangle at 45 degrees closes at height 1 to a ridge of length d.
    let strip = |d: f64| {
        region(
            polygon(&[p(0.0, 0.0), p(2.0 + d, 0.0), p(2.0 + d, 2.0), p(0.0, 2.0)]),
            vec![],
        )
    };
    let (b, f) = built(&strip(1e-3), &plain(), [0.0, 10.0], 45.0, Corner::Extend);
    assert!(f.ends.is_empty());
    assert_eq!((b.faces().len(), b.vertices().len()), (5, 6));
    // V = b^2 (3a - b) / (12 t), a = 2 + d, b = 2, t = 1.
    close(
        volume(&b, Point3::new(1.0, 1.0, 0.25)),
        4.0 * (3.0 * 2.001 - 2.0) / 12.0,
        1e-9,
    );
    // The ridge exactly at the span's end is built, not refused.
    let (b, _) = built(&strip(1e-3), &plain(), [0.0, 1.0], 45.0, Corner::Extend);
    assert_eq!(b.faces().len(), 5);
    // A ridge shorter than the resolution is an apex.
    let (b, _) = built(&strip(1e-12), &plain(), [0.0, 10.0], 45.0, Corner::Extend);
    assert_eq!((b.faces().len(), b.vertices().len()), (5, 5));
}

/// The pin's half disc: radius 20, centre at the origin, the line along its diameter.
fn half_disc() -> Region {
    region(
        vec![
            Segment::line(p(-20.0, 0.0), p(20.0, 0.0)),
            Segment::arc(p(0.0, 0.0), p(20.0, 0.0), p(-20.0, 0.0), Sense::Forward),
        ],
        vec![],
    )
}

/// `∫_0^h f(z) dz` by Gauss-Legendre on 64 panels of 5 points: a numerical reference,
/// not a closed form. Where a test's section has an analytic integral, the reference is
/// checked against that value (t2's, 1220zzJC, 60-digit arithmetic) as well.
fn integral(h: f64, f: impl Fn(f64) -> f64) -> f64 {
    let x = [0.0, 0.538_469_310_105_683_1, 0.906_179_845_938_664_0];
    let w = [
        0.568_888_888_888_888_9,
        0.478_628_670_499_366_5,
        0.236_926_885_056_189_1,
    ];
    let n = 64;
    let dz = h / f64::from(n);
    let mut s = 0.0;
    for i in 0..n {
        let m = (f64::from(i) + 0.5) * dz;
        s += w[0] * f(m);
        for k in 1..3 {
            s += w[k] * (f(m - 0.5 * dz * x[k]) + f(m + 0.5 * dz * x[k]));
        }
    }
    s * 0.5 * dz
}

#[test]
fn half_disc_extend_has_four_faces() {
    let k = fmath::tan(3.0_f64.to_radians());
    let (b, _) = built(&half_disc(), &plain(), [0.0, 10.0], -3.0, Corner::Extend);
    assert_eq!(b.faces().len(), 4);
    // The line moves out to y = -d, the arc to radius 20 + d; d = k z.
    let want = integral(10.0, |z| {
        let (r, d) = (20.0 + k * z, k * z);
        PI * r * r / 2.0
            + d * (r * r - d * d).sqrt()
            + r * r * fmath::atan2(d, (r * r - d * d).sqrt())
    });
    close(volume(&b, Point3::new(0.0, 5.0, 5.0)), want, 1e-9);
}

#[test]
fn half_disc_tangent_matches_its_integral() {
    let k = fmath::tan(3.0_f64.to_radians());
    let (b, f) = built(&half_disc(), &plain(), [0.0, 10.0], -3.0, Corner::Tangent);
    assert_eq!(b.faces().len(), 6);
    assert_eq!(f.corners.len(), 2);
    // A half disc of radius 20 + kz on a 2 (20 + kz) × kz strip.
    let want = integral(10.0, |z| {
        let r = 20.0 + k * z;
        PI * r * r / 2.0 + 2.0 * r * k * z
    });
    close(want, 6555.9139, 1e-8);
    close(volume(&b, Point3::new(0.0, 5.0, 5.0)), want, 1e-9);
}

#[test]
fn half_disc_round_has_corner_cones() {
    let (b, f) = built(&half_disc(), &plain(), [0.0, 10.0], -3.0, Corner::Round);
    assert_eq!(b.faces().len(), 6);
    assert_eq!(f.corners.len(), 2);
}

/// The pin's #32786 (`a_tapered_face_with_a_hole_and_arc_line_corners_is_the_outline_less_the_hole`):
/// a half disc of radius 10 round a 4 x 4 hole, its walls leaning out by 4 degrees up to 10. The
/// hole's walls are planes apart from the outer ones, so the solid is the half disc's less the
/// hole's frustum, under each corner rule. With `d = z tan 4` and `r = 10 + d` the outer section is
/// the half disc of radius `r` and, below its diameter, a strip `d` deep: cut by the circle
/// (Extend), `2 r` wide (Tangent), or 20 wide between two quarter discs of radius `d` (Round).
#[test]
fn a_half_disc_with_a_square_hole_is_its_outline_less_the_hole() {
    /// The strip's area from `r` and `d`.
    type Strip = fn(f64, f64) -> f64;
    let outer = vec![
        Segment::line(p(-10.0, 0.0), p(10.0, 0.0)),
        Segment::arc(p(0.0, 0.0), p(10.0, 0.0), p(-10.0, 0.0), Sense::Forward),
    ];
    let hole = polygon(&[p(-2.0, 3.0), p(-2.0, 7.0), p(2.0, 7.0), p(2.0, 3.0)]);
    let r = region(outer, vec![hole]);
    let (h, k) = (10.0, fmath::tan(4.0_f64.to_radians()));
    let side = 4.0 - 2.0 * h * k;
    let frustum = h / 3.0 * (16.0 + side * side + 4.0 * side);
    let below: [(Corner, usize, Strip); 3] = [
        (Corner::Extend, 8, |r, d| {
            let half = (r * r - d * d).sqrt();
            d * half + r * r * fmath::atan2(d, half)
        }),
        (Corner::Tangent, 10, |r, d| 2.0 * r * d),
        (Corner::Round, 10, |_, d| 20.0 * d + PI * d * d / 2.0),
    ];
    for (corner, faces, strip) in below {
        let (b, _) = built(&r, &plain(), [0.0, h], -4.0, corner);
        assert_eq!(b.faces().len(), faces, "{corner:?}");
        let outline = integral(h, |z| {
            let (r, d) = (10.0 + k * z, k * z);
            PI * r * r / 2.0 + strip(r, d)
        });
        close(
            volume(&b, Point3::new(0.0, 5.0, 5.0)),
            outline - frustum,
            1e-9,
        );
    }
}

#[test]
fn a_quarter_disc_closes_to_its_apex() {
    let r = region(
        vec![
            Segment::line(p(0.0, 0.0), p(10.0, 0.0)),
            Segment::arc(p(0.0, 0.0), p(10.0, 0.0), p(0.0, 10.0), Sense::Forward),
            Segment::line(p(0.0, 10.0), p(0.0, 0.0)),
        ],
        vec![],
    );
    let (b, f) = built(&r, &plain(), [0.0, 20.0], 45.0, Corner::Extend);
    assert!(f.ends.is_empty());
    // The incircle touches both lines and the arc: centre (s, s), radius s, with
    // s sqrt2 + s = 10.
    let s = 10.0 / (1.0 + 2.0_f64.sqrt());
    let apex = b
        .vertices()
        .map(scx_brep::Vertex::point)
        .max_by(|a, b| a.z.total_cmp(&b.z))
        .unwrap();
    assert!((apex - Point3::new(s, s, s)).length() < 1e-9, "{apex:?}");
}

#[test]
fn a_line_arc_seam_lies_on_both_walls() {
    // The half disc drafted inward: the seam where y = d (the line's plane) meets the
    // cone r = 20 - d, d = z tan 5°.
    let t = fmath::tan(5.0_f64.to_radians());
    let (b, _) = built(&half_disc(), &plain(), [0.0, 6.0], 5.0, Corner::Extend);
    let mut seams = 0;
    for e in b.edges() {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        if matches!(curve, Curve::Line(_) | Curve::Circle(_)) {
            continue;
        }
        seams += 1;
        for i in 0..=16 {
            let s = interval.min() + (interval.max() - interval.min()) * f64::from(i) / 16.0;
            let q = curve.point(s);
            let d = q.z * t;
            assert!((q.y - d).abs() < 1e-9, "{q:?} off the plane");
            assert!(
                (fmath::hypot(q.x, q.y) - (20.0 - d)).abs() < 1e-9,
                "{q:?} off the cone"
            );
        }
    }
    assert_eq!(seams, 2);
}

/// Two 4 × 4 squares joined by a neck 1 wide: at 45 degrees the neck closes at 0.5.
fn dumbbell() -> Region {
    region(
        polygon(&[
            p(0.0, 0.0),
            p(4.0, 0.0),
            p(4.0, 1.5),
            p(6.0, 1.5),
            p(6.0, 0.0),
            p(10.0, 0.0),
            p(10.0, 4.0),
            p(6.0, 4.0),
            p(6.0, 2.5),
            p(4.0, 2.5),
            p(4.0, 4.0),
            p(0.0, 4.0),
        ]),
        vec![],
    )
}

/// The dumbbell's volume to height `h` at 45 degrees: below the neck's closing at 0.5,
/// `A0 h - P h^2 / 2 + 4 h^3 / 3` for this rectilinear polygon's eight convex and four
/// concave corners (net four convex), `A0 = 34`, `P = 34`; above it, two squares of side
/// `s = 3 - 2 (h - 0.5)` shrinking to apexes at 2, each `(27 - s^3) / 6`.
fn dumbbell_volume(h: f64) -> f64 {
    let below = |h: f64| 34.0 * h - 34.0 * h * h / 2.0 + 4.0 * h * h * h / 3.0;
    if h <= 0.5 {
        return below(h);
    }
    let s = 3.0 - 2.0 * (h - 0.5);
    below(0.5) + 2.0 * (27.0 - s * s * s) / 6.0
}

/// Where walls meet and the section goes on, the build goes on in stages (research 88,
/// make-primitives slice 3): the dumbbell's neck closes at 0.5, and each square goes on to
/// its apex at 2. The bulbs' sides by the neck, two profile segments below the event and one
/// wall above it, are one face on the first segment's plane.
#[test]
fn walls_that_meet_go_on_in_stages() {
    for (hh, ends) in [(0.4, 1), (0.5, 2), (1.2, 2), (2.0, 0), (3.0, 0)] {
        let (b, f) = built(&dumbbell(), &plain(), [0.0, hh], 45.0, Corner::Extend);
        close(
            volume(&b, Point3::new(5.0, 2.0, 0.2)),
            dumbbell_volume(hh.min(2.0)),
            1e-9,
        );
        assert_eq!(f.ends.len(), ends, "{hh}");
        if hh > 0.5 {
            // Segments 1 and 9 (x = 4, below and above the neck) and 3 and 7 (x = 6).
            assert_eq!(f.walls[0][1], f.walls[0][9], "{hh}");
            assert_eq!(f.walls[0][3], f.walls[0][7], "{hh}");
            assert_ne!(f.walls[0][1], f.walls[0][3], "{hh}");
            // The joined face is on the exact plane the build below the event gives that
            // wall.
            let (b0, f0) = built(&dumbbell(), &plain(), [0.0, 0.4], 45.0, Corner::Extend);
            for k in [1, 3] {
                let s = b.face(f.walls[0][k][0]).unwrap().surface().clone();
                let s0 = b0.face(f0.walls[0][k][0]).unwrap().surface().clone();
                assert_eq!(s, s0, "{hh} {k}");
            }
            // 12 walls less the 2 joined, the start cap and the end caps.
            assert_eq!(b.faces().count(), 10 + 1 + ends, "{hh}");
        }
    }
    // The record reads back to the same bytes.
    let (b, _) = built(&dumbbell(), &plain(), [0.0, 1.2], 45.0, Corner::Extend);
    let bytes = scx_record::encode(&b).unwrap();
    let back =
        scx_record::decode(&bytes, &Document::default(), scx_record::Limits::default()).unwrap();
    assert!(back.same_content(&b));
    assert_eq!(scx_record::encode(&back).unwrap(), bytes);
    // Tilted, the same solid.
    let (bt, _) = built(&dumbbell(), &tilted(), [0.0, 1.2], 45.0, Corner::Extend);
    close(
        volume(&bt, Point3::new(1250.0, -2125.0, 600.0)),
        dumbbell_volume(1.2),
        1e-8,
    );
}

/// A wall whose length reaches 0 (a 10 × 4 rectangle's chamfered corner), a vertex reaching
/// the far side (a V notch's tip), an arc's radius reaching 0, and two events in one span.
#[test]
fn the_shape_changes_on_the_way_up() {
    // The chamfer 0.5 at (10, 4) closes at d0 = (0.5 √2) / (2 tan 22.5°); above it the
    // rectangle's hip roof closes along its ridge at 2. The section at d is the rectangle
    // (10 - 2d) × (4 - 2d) less the cut corner, whose legs shrink linearly to 0 at d0:
    // c(d) = 0.5 (1 - d / d0). Its integral is a cubic on each side of d0 (Simpson exact).
    let chamfer = region(
        polygon(&[
            p(0.0, 0.0),
            p(10.0, 0.0),
            p(10.0, 3.5),
            p(9.5, 4.0),
            p(0.0, 4.0),
        ]),
        vec![],
    );
    let d0 = 0.5 * 2f64.sqrt() / (2.0 * fmath::tan(22.5_f64.to_radians()));
    let area = |d: f64| {
        let c = if d < d0 { 0.5 * (1.0 - d / d0) } else { 0.0 };
        (10.0 - 2.0 * d) * (4.0 - 2.0 * d) - c * c / 2.0
    };
    let simpson = |a: f64, b: f64| {
        let n = 2;
        let hstep = (b - a) / f64::from(n);
        (0..=n)
            .map(|i| {
                let w = if i == 0 || i == n {
                    1.0
                } else if i % 2 == 1 {
                    4.0
                } else {
                    2.0
                };
                w * area(a + hstep * f64::from(i))
            })
            .sum::<f64>()
            * hstep
            / 3.0
    };
    let (b, f) = built(&chamfer, &plain(), [0.0, 2.0], 45.0, Corner::Extend);
    close(
        volume(&b, Point3::new(5.0, 2.0, 0.5)),
        simpson(0.0, d0) + simpson(d0, 2.0),
        1e-9,
    );
    assert!(f.ends.is_empty());
    // A V notch from the top whose tip, 1 above the base, meets it at d = 1 / (1 + √10):
    // two parts go on, each closing on its own ridge.
    let notch = region(
        polygon(&[
            p(0.0, 0.0),
            p(10.0, 0.0),
            p(10.0, 4.0),
            p(6.0, 4.0),
            p(5.0, 1.0),
            p(4.0, 4.0),
            p(0.0, 4.0),
        ]),
        vec![],
    );
    let (b, f) = built(&notch, &plain(), [0.0, 1.0], 45.0, Corner::Extend);
    assert_eq!(f.ends.len(), 2);
    // The base is one face, below the split and on both sides above it.
    let base = b.face(f.walls[0][0][0]).unwrap();
    assert_eq!(base.loops().count(), 1);
    // A rounded corner whose arc reaches 0 at 1, then a ridge at 2 (two events).
    let rounded = region(
        vec![
            Segment::line(p(0.0, 0.0), p(10.0, 0.0)),
            Segment::line(p(10.0, 0.0), p(10.0, 3.0)),
            Segment::arc(p(9.0, 3.0), p(10.0, 3.0), p(9.0, 4.0), Sense::Forward),
            Segment::line(p(9.0, 4.0), p(0.0, 4.0)),
            Segment::line(p(0.0, 4.0), p(0.0, 0.0)),
        ],
        vec![],
    );
    let (b, f) = built(&rounded, &plain(), [0.0, 2.0], 45.0, Corner::Extend);
    assert!(f.ends.is_empty());
    // The rectangle's roof less the rounded corner's missing area (1 - π/4)(1 - d)^2 below 1.
    let rect_roof = |h: f64| 40.0 * h - 14.0 * h * h + 4.0 * h * h * h / 3.0;
    let corner = (1.0 - PI / 4.0) / 3.0;
    close(
        volume(&b, Point3::new(5.0, 2.0, 0.5)),
        rect_roof(2.0) - corner,
        1e-9,
    );
}

#[test]
fn angles_at_or_past_ninety_degrees_are_refused() {
    let r = region(square(1.0), vec![]);
    for a in [FRAC_PI_2, -FRAC_PI_2, 2.0, f64::NAN] {
        let e = extrude(
            &r,
            &plain(),
            Span::new(mm(0.0), mm(1.0)),
            Taper::new(a, Corner::Extend),
            &mut PlainCx::new().cx(&Document::default()),
        )
        .unwrap_err();
        assert!(
            matches!(e, TaperError::Refused(TaperRefusal::AngleOutOfRange { .. })),
            "{e:?}"
        );
    }
    let ok = extrude(
        &r,
        &plain(),
        Span::new(mm(0.0), mm(0.1)),
        Taper::new(-FRAC_PI_4, Corner::Extend),
        &mut PlainCx::new().cx(&Document::default()),
    );
    assert!(ok.is_ok());
}

/// The pin's #23074 (exact pcurves kept on drafted walls): the half disc drafted 10 degrees
/// in over a height of 10. Every edge of the cone wall lies on the cone `rho = 20 - z tan 10`
/// to rounding, and each of the wall's pcurves lifts onto its edge to rounding.
#[test]
fn a_drafted_half_discs_cone_wall_keeps_exact_edges_and_pcurves() {
    use scx_brep::UseGeom;
    use scx_surface::Surface;
    let t = fmath::tan(10.0_f64.to_radians());
    let (b, _) = built(&half_disc(), &plain(), [0.0, 10.0], 10.0, Corner::Extend);
    let wall = b
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cone(_)))
        .expect("a cone wall");
    let (mut worst_on, mut worst_lift, mut uses) = (0.0_f64, 0.0_f64, 0);
    for u in wall.uses() {
        let e = u.edge();
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        let UseGeom::Pcurve {
            curve: pc,
            interval: pi,
        } = u.geom()
        else {
            panic!("{:?}", u.geom());
        };
        assert_eq!(pi, interval);
        uses += 1;
        for i in 0..=32 {
            let s = interval.min() + (interval.max() - interval.min()) * f64::from(i) / 32.0;
            let q = curve.point(s);
            worst_on = worst_on.max((fmath::hypot(q.x, q.y) - (20.0 - q.z * t)).abs());
            worst_lift = worst_lift.max(wall.surface().point(pc.point(s)).distance(q));
        }
    }
    assert_eq!(uses, 4);
    assert!(worst_on < 1e-13 * 20.0, "off the cone by {worst_on}");
    assert!(
        worst_lift < 1e-12 * 20.0,
        "pcurve off its edge by {worst_lift}"
    );
}

/// A horn: the arc of the circle about the origin (radius 10) from its tip (10, 0) up to
/// (0, 10), a line to (5, 5) and the arc of the circle about (5, 0) (radius 5) back down to the
/// tip. The two circles touch at the tip, so the horn narrows to a cusp there.
fn horn() -> Region {
    region(
        vec![
            Segment::arc(p(0.0, 0.0), p(10.0, 0.0), p(0.0, 10.0), Sense::Forward),
            Segment::line(p(0.0, 10.0), p(5.0, 5.0)),
            Segment::arc(p(5.0, 0.0), p(5.0, 5.0), p(10.0, 0.0), Sense::Reversed),
        ],
        vec![],
    )
}

/// PF1059 (#24053): the horn drafted outward from its touching tip. The two circles touch at
/// the tip, and outward the first grows while the second shrinks, so the continued carriers part
/// at once: `Extend` and `Tangent` refuse at the tip (height 0), where the cusp used to be a
/// `Defect(SeamMissing)`; `Round` closes it with a half turn about the tip, and the solid is the
/// horn's area `A0 = 18.75 pi - 37.5`, its length `L0 = 7.5 pi + 5 sqrt 2` and the offset's
/// `A(z) = A0 + L0 t z + pi t^2 z^2` (the total turning of the outline is a whole turn).
#[test]
fn a_horn_drafted_outward_is_rounded_at_its_tip_or_refused_there() {
    let (a0, l0) = (18.75 * PI - 37.5, 7.5 * PI + 5.0 * 2f64.sqrt());
    for deg in [-1.0_f64, -15.0] {
        for corner in [Corner::Extend, Corner::Tangent] {
            match taper(&horn(), &plain(), [0.0, 4.0], deg, corner) {
                Err(TaperError::Unsupported(TaperUnsupported::CornerParts {
                    at,
                    point,
                    between,
                })) => {
                    assert_eq!(at.mm(), 0.0, "{deg} {corner:?}");
                    assert!(
                        (point.x - 10.0).abs() < 1e-9 && point.y.abs() < 1e-9,
                        "{point:?}"
                    );
                    assert_eq!(between[0].segment, 2);
                    assert_eq!(between[1].segment, 0);
                }
                other => panic!("{deg} {corner:?}: {:?}", other.map(|_| ())),
            }
        }
        let (b, _) = built(&horn(), &plain(), [0.0, 4.0], deg, Corner::Round);
        let (t, h) = (fmath::tan(deg.abs().to_radians()), 4.0);
        let want = a0 * h + l0 * t * h * h / 2.0 + PI * t * t * h * h * h / 3.0;
        close(volume(&b, Point3::ORIGIN), want, 1e-8);
    }
}

/// Inward the horn's tip is eaten as the draft grows: built as before.
#[test]
fn a_horn_drafted_inward_still_builds() {
    for corner in [Corner::Extend, Corner::Tangent, Corner::Round] {
        built(&horn(), &plain(), [0.0, 0.5], 3.0, corner);
    }
}

/// The pin's capi rule for a drafted `smlib_extrude` ([`span_along`]): a direction along the
/// profile's normal extrudes up, against it down; a direction off the normal by more than
/// the pin's cosine margin, of no length or not finite is refused by name.
#[test]
fn a_drafted_extrusions_direction_only_picks_its_side() {
    let f = Frame::WORLD;
    let d = Length::from_mm(4.0);
    assert_eq!(
        span_along(&f, Vec3::new(0.0, 0.0, 2.0), d).unwrap(),
        Span::new(Length::ZERO, Length::from_mm(4.0))
    );
    assert_eq!(
        span_along(&f, Vec3::new(0.0, 0.0, -1.0), d).unwrap(),
        Span::new(Length::ZERO, Length::from_mm(-4.0))
    );
    // within the margin: a tilt of 1e-6 rad has cosine 1 - 5e-13
    assert!(span_along(&f, Vec3::new(1e-6, 0.0, 1.0), d).is_ok());
    let oblique = |v: Vec3| match span_along(&f, v, d) {
        Err(TaperError::Refused(TaperRefusal::Oblique { cos })) => cos,
        other => panic!("{other:?}"),
    };
    let tilt = 1e-3_f64;
    let cos = oblique(Vec3::new(fmath::sin(tilt), 0.0, fmath::cos(tilt)));
    assert!(cos < SQUARE_COS && (cos - fmath::cos(tilt)).abs() < 1e-12);
    assert!(oblique(Vec3::ZERO).is_nan());
    assert!(oblique(Vec3::new(f64::NAN, 0.0, 1.0)).is_nan());
    assert!(oblique(Vec3::X).abs() < 1e-15);
}

/// The body passes the full check with nothing found.
fn full_clean(b: &Brep) {
    let doc = Document::default();
    let r = scx_check::check(b, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    assert!(r.is_clean() && r.class == Class::Solid, "{r:?}");
}

/// A whole circle seamed at `deg` degrees: its seam at `centre + radius (cos, sin)`.
fn seamed_circle(centre: Point2, radius: f64, deg: f64, sense: Sense) -> Segment {
    let seam = UnitVec2::from_angle(deg.to_radians()).unwrap();
    Segment::circle_from(centre, radius, seam, sense)
}

/// PF5640 (Brett's user case `extrude_fail`): a whole circle's wall is seamed where the
/// circle is, its top vertex too. The disc of radius 10 tapered in at 5 degrees over 20 is
/// the frustum `pi h / 3 (R^2 + R r + r^2)`, `r = 10 - 20 tan 5°` = 8.2502, 5247.894567706,
/// whatever the seam: three faces, and the wall's seam edge runs from `centre + R seam` at
/// the base to `centre + r seam` at the top, on the cone.
#[test]
fn a_tapered_circle_is_the_same_frustum_wherever_its_seam() {
    let (big, h) = (10.0, 20.0);
    let top = big - h * fmath::tan(5.0_f64.to_radians());
    let want = PI * h / 3.0 * (big * big + big * top + top * top);
    close(want, 5_247.894_567_706, 1e-12);
    for deg in [0.0, 45.0, 90.0, 180.0, 270.0] {
        let r = region(
            vec![seamed_circle(p(0.0, 0.0), big, deg, Sense::Forward)],
            vec![],
        );
        let (b, _) = built(&r, &plain(), [0.0, h], 5.0, Corner::Extend);
        full_clean(&b);
        assert_eq!(b.faces().len(), 3, "seam {deg}");
        close(volume(&b, Point3::new(0.0, 0.0, h / 2.0)), want, 1e-9);
        let (c, s) = (fmath::cos(deg.to_radians()), fmath::sin(deg.to_radians()));
        let mut seen = [false; 2];
        for v in b.vertices() {
            let at = v.point();
            let rho = if at.z.abs() < 1e-9 { big } else { top };
            let k = usize::from(at.z.abs() >= 1e-9);
            assert!(
                (at.x - rho * c).abs() < 1e-9 && (at.y - rho * s).abs() < 1e-9,
                "seam {deg}: vertex {at:?} off the seam"
            );
            seen[k] = true;
        }
        assert_eq!(seen, [true, true], "seam {deg}");
    }
}

/// PF5640, the user case as drawn: a circle of radius 10 about the origin with a sketch line
/// tangent to it at `(0, 10)`, which splits the circle there, so the profile is the disc
/// seamed at 90 degrees. Extruded 20 with a 5 degree taper inward (SolidCraft's -5) it is the
/// frustum of [`a_tapered_circle_is_the_same_frustum_wherever_its_seam`]; drawn clockwise, and
/// tapered outward, it is the same disc and the frustum widening to `10 + 20 tan 5°`.
#[test]
fn the_disc_split_by_a_tangent_line_tapers_both_ways() {
    let (big, h) = (10.0, 20.0);
    for (sense, deg) in [
        (Sense::Forward, 5.0),
        (Sense::Reversed, 5.0),
        (Sense::Forward, -5.0),
    ] {
        let disc = seamed_circle(p(0.0, 0.0), big, 90.0, sense);
        let r = region(vec![disc], vec![]);
        let (b, _) = built(&r, &plain(), [0.0, h], deg, Corner::Extend);
        full_clean(&b);
        assert_eq!(b.faces().len(), 3);
        let top = big - h * fmath::tan(f64::to_radians(deg));
        let want = PI * h / 3.0 * (big * big + big * top + top * top);
        close(volume(&b, Point3::new(0.0, 0.0, h / 2.0)), want, 1e-9);
    }
}

/// PF5640: a round hole seamed off angle 0 in a square, tapered both ways and on a tilted
/// frame: the hole's frustum comes off the square's.
#[test]
fn a_seamed_round_hole_tapers_as_its_frustum() {
    let (a, rho, h) = (20.0, 4.0, 5.0);
    for deg in [45.0, 90.0, 180.0, 270.0] {
        let hole = vec![seamed_circle(p(10.0, 10.0), rho, deg, Sense::Reversed)];
        let r = region(square(a), vec![hole]);
        for t in [10.0, -10.0] {
            let s = fmath::tan(f64::to_radians(t));
            // the hole widens by `z s`: `pi ∫ (rho + z s)^2 dz` comes off
            let frustum = PI * (rho * rho * h + rho * s * h * h + s * s * h * h * h / 3.0);
            let want = rectangle_volume(a, a, h, s) - frustum;
            let (b, _) = built(&r, &plain(), [0.0, h], t, Corner::Extend);
            full_clean(&b);
            close(volume(&b, Point3::new(10.0, 10.0, h / 2.0)), want, 1e-9);
            let (b, _) = built(&r, &tilted(), [0.0, h], t, Corner::Extend);
            close(volume(&b, tilted().origin()), want, 1e-8);
        }
    }
}

/// A drafted rounded rectangle keeps plane and cone walls on any sketch plane, a hair off XY
/// included (the pin's #30493 `a_draft_off_xy_keeps_plane_and_cone_walls_and_the_closed_form_volume`):
/// 80 x 60 with corners of radius 6, drafted 2 degrees either way over a height of 30, on XY
/// and on XY turned by 1e-6, 1e-4, 1e-2 and 0.7 about x and about (1, 2, 3). Each body is
/// a solid of 6 planes and 4 cones whose volume is the closed form: its section, the
/// rectangle less its corners `(4 - π) r^2`, moved out by `g z` (`g = -tan(angle)`), is
/// `(a + 2gz)(b + 2gz) - (4 - π)(r + gz)^2`, integrated over the height.
#[test]
fn a_draft_off_xy_keeps_plane_and_cone_walls_and_the_closed_form_volume() {
    let (a, b, r, h) = (80.0, 60.0, 6.0, 30.0);
    let rounded = region(
        vec![
            Segment::line(p(r, 0.0), p(a - r, 0.0)),
            Segment::arc(p(a - r, r), p(a - r, 0.0), p(a, r), Sense::Forward),
            Segment::line(p(a, r), p(a, b - r)),
            Segment::arc(p(a - r, b - r), p(a, b - r), p(a - r, b), Sense::Forward),
            Segment::line(p(a - r, b), p(r, b)),
            Segment::arc(p(r, b - r), p(r, b), p(0.0, b - r), Sense::Forward),
            Segment::line(p(0.0, b - r), p(0.0, r)),
            Segment::arc(p(r, r), p(0.0, r), p(r, 0.0), Sense::Forward),
        ],
        vec![],
    );
    // Rodrigues: x and y turned `angle` about the unit `axis`.
    let turned = |axis: Vec3, angle: f64| {
        let n = axis * (1.0 / axis.length());
        let (s, c) = (fmath::sin(angle), fmath::cos(angle));
        let turn = |q: Vec3| q * c + n.cross(q) * s + n * (n.dot(q) * (1.0 - c));
        (
            turn(Vec3::new(1.0, 0.0, 0.0)),
            turn(Vec3::new(0.0, 1.0, 0.0)),
        )
    };
    let mut frames = vec![plain()];
    for axis in [Vec3::new(1.0, 0.0, 0.0), Vec3::new(1.0, 2.0, 3.0)] {
        for eps in [1e-6, 1e-4, 1e-2, 0.7] {
            let (u, v) = turned(axis, eps);
            frames.push(Frame::new(Point3::new(5.0, -3.0, 2.0), u.cross(v), u).unwrap());
        }
    }
    for deg in [-2.0_f64, 2.0] {
        let g = -fmath::tan(deg.to_radians());
        let exact = a * b * h + (a + b) * g * h * h + 4.0 / 3.0 * g * g * h * h * h
            - (4.0 - PI) * (r * r * h + r * g * h * h + g * g * h * h * h / 3.0);
        for frame in &frames {
            let (body, _) = built(&rounded, frame, [0.0, h], deg, Corner::Extend);
            let (mut planes, mut cones, mut others) = (0, 0, 0);
            for f in body.faces() {
                match f.surface() {
                    scx_surface::Surface::Plane(_) => planes += 1,
                    scx_surface::Surface::Cone(_) => cones += 1,
                    _ => others += 1,
                }
            }
            assert_eq!((planes, cones, others), (6, 4, 0), "{deg} on {frame:?}");
            close(volume(&body, frame.origin()), exact, 1e-9);
        }
    }
}

/// PF5996: the waist, the stadium of circles radius `r` about `(0, 0)` and `(l, 0)` without its
/// discs: the lines `y = -r` and `y = r` and the near halves of both circles, clockwise (the
/// region outside them). Each line leaves its arc tangent to it, at a cusp whose region is the
/// horn between them (SolidCraft's tapered stadium drawn as three regions, the middle one).
fn waist(r: f64, l: f64) -> Region {
    region(
        vec![
            Segment::line(p(0.0, -r), p(l, -r)),
            Segment::arc(p(l, 0.0), p(l, -r), p(l, r), Sense::Reversed),
            Segment::line(p(l, r), p(0.0, r)),
            Segment::arc(p(0.0, 0.0), p(0.0, r), p(0.0, -r), Sense::Reversed),
        ],
        vec![],
    )
}

/// The waist's volume from 0 to `h` with its walls moving in by `z t`. At `z` the lines are at
/// `±w`, `w = r - z t`, and the circles' radius is `rho = r + z t`; the section is the strip
/// `l × 2w` less the two discs' parts in it, each `∫_{-w}^{w} sqrt(rho^2 - y^2) dy = w q +
/// rho^2 asin(w / rho)`, with `q = sqrt(rho^2 - w^2) = sqrt(4 r t z)` (the cusp moved to `x = q`
/// off each centre). With `z = s^2` the integrand is smooth in `s` (`asin(w / rho) = π/2 -
/// atan(q / w)`, `q = 2 s sqrt(r t)`), so [`integral`] over `s` is an accurate numerical reference (checked
/// against the analytic value, 2424.850979364753 at 5° over 10).
fn waist_volume(r: f64, l: f64, h: f64, t: f64) -> f64 {
    let area = |s: f64| {
        let z = s * s;
        let (w, rho, q) = (r - z * t, r + z * t, 2.0 * s * (r * t).sqrt());
        2.0 * l * w - 2.0 * (w * q + rho * rho * (FRAC_PI_2 - fmath::atan2(q, w)))
    };
    integral(h.sqrt(), |s| area(s) * 2.0 * s)
}

/// PF5996: the waist drafted inward. Each wall leans about its own edge and the line's plane
/// meets the arc's cone along a parabola (`x^2 = 4 r t z` in the plane) that starts at the
/// cusp, so the solid is the waist's section at every height: six faces, Full clean, the
/// volume of [`waist_volume`] (lab-tapered-1's 2424.851 at 5° over 10). The cusp's two moved
/// carriers meet on both sides of it; the vertex takes the side inside the horn (the planar
/// offset's `meet_kind`), where it used to take the side the rounding gave, the walls crossing
/// (`FacesCross`, `LoopsCross`, 2313.07). Undrafted it is the prism, `(2 r l - π r^2) h`.
#[test]
fn a_waists_cusp_corners_taper_inward_to_its_section() {
    let (r, l, h) = (10.0, 30.0, 10.0);
    for deg in [5.0, 0.5, 20.0] {
        let (b, f) = built(&waist(r, l), &plain(), [0.0, h], deg, Corner::Extend);
        full_clean(&b);
        assert_eq!(b.faces().len(), 6, "{deg}");
        assert!(f.corners.is_empty() && f.ends.len() == 1, "{deg}");
        let t = fmath::tan(deg.to_radians());
        let want = waist_volume(r, l, h, t);
        close(volume(&b, Point3::new(15.0, 0.0, 5.0)), want, 1e-9);
        if deg == 5.0 {
            close(want, 2424.850979364753, 1e-12);
        }
    }
    let (b, _) = built(&waist(r, l), &plain(), [0.0, h], 0.0, Corner::Extend);
    full_clean(&b);
    close(
        volume(&b, Point3::ORIGIN),
        (2.0 * r * l - PI * r * r) * h,
        1e-12,
    );
}

/// PF5996: the waist drafted outward. The lines move out and the circles in, so at each cusp
/// the continued carriers part at once: `Extend` refuses at the cusp at height 0 (as the
/// horn's tip, [`a_horn_drafted_outward_is_rounded_at_its_tip_or_refused_there`]); `Round`
/// fills each cusp with a half turn, and the section is the waist's outer offset,
/// `A0 + P0 d + π d^2` (Steiner: the outline's turning is one whole turn, the arcs' `-2π`
/// and four cusps' `+4π`), `P0 = 2 l + 2 π r`.
#[test]
fn a_waists_cusp_corners_drafted_outward_round_or_refuse() {
    let (r, l, h) = (10.0, 30.0, 10.0);
    let deg = -5.0_f64;
    match taper(&waist(r, l), &plain(), [0.0, h], deg, Corner::Extend) {
        Err(TaperError::Unsupported(TaperUnsupported::CornerParts { at, point, .. })) => {
            assert_eq!(at.mm(), 0.0);
            assert!(
                point.x.abs() < 1e-9 || (point.x - l).abs() < 1e-9,
                "{point:?}"
            );
            assert!((point.y.abs() - r).abs() < 1e-9, "{point:?}");
        }
        other => panic!("{:?}", other.map(|_| ())),
    }
    let (b, _) = built(&waist(r, l), &plain(), [0.0, h], deg, Corner::Round);
    full_clean(&b);
    let t = fmath::tan(deg.abs().to_radians());
    let (a0, p0) = (2.0 * r * l - PI * r * r, 2.0 * l + 2.0 * PI * r);
    let want = a0 * h + p0 * t * h * h / 2.0 + PI * t * t * h * h * h / 3.0;
    close(want, 3403.742608461960, 1e-12);
    close(volume(&b, Point3::new(15.0, 0.0, 5.0)), want, 1e-9);
}

/// PF5996, SolidCraft's tapered stadium drawn as its three regions (lab-tapered-1's `pieces`,
/// offset 0, rise 10): the waist 10 high and both discs 20 high, each tapered inward 5° and
/// joined. The discs' frusta lean in and the waist's arc walls lean out, so the union keeps a
/// groove between them that closes at the base: its volume is the waist's and both frusta's,
/// `π H/3 (R^2 + R ρ + ρ^2)`, `ρ = R - H t` (12920.640115).
#[test]
fn the_stadium_as_three_tapered_regions_joins_to_its_closed_form() {
    let (r, l, h, high) = (10.0, 30.0, 10.0, 20.0);
    let deg = 5.0_f64;
    let doc = Document::default();
    let mut body = built(&waist(r, l), &plain(), [0.0, h], deg, Corner::Extend).0;
    for c in [0.0, l] {
        let disc = region(vec![Segment::circle(p(c, 0.0), r, Sense::Forward)], vec![]);
        let (cone, _) = built(&disc, &plain(), [0.0, high], deg, Corner::Extend);
        body = scx_boolean::boolean(
            &body,
            &cone,
            scx_boolean::BooleanOp::Union,
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body;
    }
    full_clean(&body);
    let t = fmath::tan(deg.to_radians());
    let rho = r - high * t;
    let frustum = PI * high / 3.0 * (r * r + r * rho + rho * rho);
    let want = waist_volume(r, l, h, t) + 2.0 * frustum;
    // the analytic value: 12920.640114777256
    close(want, 12920.640114777256, 1e-12);
    close(volume(&body, Point3::new(15.0, 0.0, 5.0)), want, 1e-9);
}

/// PF5996: a square of side 20 with a round hole of radius 4 at its centre, drafted 30° inward
/// over 10: the hole grows until it touches the four sides at `z0 = 6 / (2t)`, the section
/// parts into four corner pieces, each two lines meeting an arc at cusps, and those close to
/// apexes at `zc` (where `sqrt 2 (10 - z t) = 4 + z t`). The hole's wall is one face whatever
/// the circle's seam: seamed off the touch points it is seamed again at the first of them, so
/// its seam runs from rim to rim. Volume by the section, `(20 - 2zt)^2 - π ρ^2` and past `z0`
/// plus the four segments of the disc beyond the sides: a numerical reference, checked
/// against the segments integrated analytically (1037.989864094752).
#[test]
fn a_round_hole_grown_to_touch_its_square_parts_it_at_cusps_wherever_its_seam() {
    let sq = polygon(&[p(0.0, 0.0), p(20.0, 0.0), p(20.0, 20.0), p(0.0, 20.0)]);
    let t = fmath::tan(30f64.to_radians());
    let area = |z: f64| {
        let (half, rho) = (10.0 - z * t, 4.0 + z * t);
        let seg = if rho > half {
            rho * rho * fmath::acos(half / rho) - half * (rho * rho - half * half).sqrt()
        } else {
            0.0
        };
        4.0 * half * half - PI * rho * rho + 4.0 * seg
    };
    let z0 = 6.0 / (2.0 * t);
    let zc = (10.0 * 2f64.sqrt() - 4.0) / ((2f64.sqrt() + 1.0) * t);
    // past `z0` the segments grow as `(z - z0)^(3/2)`: with `z = z0 + u^2` the sum is smooth
    let want = integral(z0, area) + integral((zc - z0).sqrt(), |u| area(z0 + u * u) * 2.0 * u);
    close(want, 1037.989864094752, 1e-12);
    for deg in [0.0, 10.0, 45.0, 200.0] {
        let hole = vec![seamed_circle(p(10.0, 10.0), 4.0, deg, Sense::Reversed)];
        let r = region(sq.clone(), vec![hole]);
        let (b, f) = built(&r, &plain(), [0.0, 10.0], 30.0, Corner::Extend);
        full_clean(&b);
        assert_eq!(counts(&b), (6, 22, 17), "{deg}");
        assert!(f.ends.is_empty(), "{deg}");
        close(volume(&b, Point3::new(10.0, 10.0, 3.0)), want, 1e-9);
    }
}

/// `∫_a^b f`, with `z = a + u^2` taking out a `(z - a)^(1/2)` or `^(3/2)` start.
fn integral_from(a: f64, b: f64, f: impl Fn(f64) -> f64) -> f64 {
    integral((b - a).sqrt(), |u| f(a + u * u) * 2.0 * u)
}

/// The section of a `w × h` rectangle with its corner at the origin cut off by legs
/// `clips[0]` and the opposite corner by legs `clips[1]` (0: not cut), less a disc of radius 4 at its centre, at height `z` of a 30° inward taper, and its
/// volume up to `top`: the sides move in by `d = z tan 30°`, the cut corner's legs shrink
/// to `clip - (2 - √2) d`, the disc grows to `4 + d`, and once it passes a side
/// (`4 + d > w/2 - d` or `h/2 - d`) the circular segments beyond the side are added back,
/// two per pair of sides, until it reaches the corners (`(4 + d)^2 = (w/2 - d)^2 +
/// (h/2 - d)^2`) and the section is gone. Integrated in pieces between those heights, each
/// started with `z = a + u^2`.
fn clipped_ring_volume(w: f64, h: f64, clips: [f64; 2], top: f64) -> f64 {
    let t = fmath::tan(30f64.to_radians());
    let s2 = 2f64.sqrt();
    let area = |z: f64| {
        let d = z * t;
        let (hx, hy, rho) = (0.5 * w - d, 0.5 * h - d, 4.0 + d);
        let seg = |half: f64| {
            if rho > half {
                rho * rho * fmath::acos(half / rho) - half * (rho * rho - half * half).sqrt()
            } else {
                0.0
            }
        };
        let cut: f64 = clips
            .iter()
            .map(|c| {
                let leg = (c - (2.0 - s2) * d).max(0.0);
                0.5 * leg * leg
            })
            .sum();
        (w - 2.0 * d) * (h - 2.0 * d) - cut - PI * rho * rho + 2.0 * seg(hx) + 2.0 * seg(hy)
    };
    // the corners reached: d^2 - 2 (w/2 + h/2 + 4) d + (w/2)^2 + (h/2)^2 - 16 = 0
    let (a, b) = (0.5 * w, 0.5 * h);
    let k = a + b + 4.0;
    let end = (k - (k * k - (a * a + b * b - 16.0)).sqrt()) / t;
    let stop = top.min(end);
    let mut at = vec![0.0, (b - 4.0) / (2.0 * t), (a - 4.0) / (2.0 * t)];
    at.extend(clips.iter().map(|c| c / ((2.0 - s2) * t)));
    at.retain(|&z| z < stop);
    at.sort_by(f64::total_cmp);
    at.dedup();
    at.push(stop);
    at.windows(2).map(|p| integral_from(p[0], p[1], area)).sum()
}

/// PF5996 round 2 (t2's 1220zzJC item 2): the hole grows whole past an earlier event (the
/// cut corner of the 22 × 20 rectangle vanishes at z = 1/((2 - √2) tan 30°) = 2.957) and
/// only then meets the long sides (z = 3/tan 30° = 5.196), parting into arcs. Its bands
/// join into one face, so its seam is planned for all of them at the first vertex of the
/// later event, carried down through the earlier one: the solid builds Full clean, its
/// volume the section integral, at any seam given, for a cut corner of 1 or 1.5 and up to
/// 5.5 or 10 (where the section is gone at the corners). Controls: below the contact (5),
/// the rectangle uncut, and the cut 20 × 20 square, where the hole meets all four sides
/// at once and the +X seam is a contact.
#[test]
fn a_round_hole_parted_after_an_earlier_event_is_seamed_where_it_parts() {
    // t2's values, from the circular segments integrated analytically
    close(
        clipped_ring_volume(22.0, 20.0, [1.0, 0.0], 5.5),
        1206.175341197497,
        1e-12,
    );
    close(
        clipped_ring_volume(22.0, 20.0, [1.0, 0.0], 10.0),
        1244.597051042682,
        1e-12,
    );
    let cut = |w: f64, h: f64, clip: f64| {
        if clip > 0.0 {
            polygon(&[p(clip, 0.0), p(w, 0.0), p(w, h), p(0.0, h), p(0.0, clip)])
        } else {
            polygon(&[p(0.0, 0.0), p(w, 0.0), p(w, h), p(0.0, h)])
        }
    };
    // faces: the walls (the cut corner's too), the start and each end; at 5.5 the
    // section is two pieces, each with its end; at 10 it is gone at the corners, no end
    let cases = [
        (22.0, 20.0, 1.0, 5.5, (9, 33, 25)),
        (22.0, 20.0, 1.0, 10.0, (7, 37, 31)),
        (22.0, 20.0, 1.5, 10.0, (7, 37, 31)),
        (22.0, 20.0, 1.0, 5.0, (8, 22, 16)),
        (22.0, 20.0, 0.0, 10.0, (6, 30, 25)),
        (20.0, 20.0, 1.0, 10.0, (7, 29, 23)),
    ];
    for (w, h, clip, top, n) in cases {
        let want = clipped_ring_volume(w, h, [clip, 0.0], top);
        for deg in [0.0, 10.0, 45.0, 90.0, 200.0] {
            let centre = p(0.5 * w, 0.5 * h);
            let hole = vec![seamed_circle(centre, 4.0, deg, Sense::Reversed)];
            let r = region(cut(w, h, clip), vec![hole]);
            let (b, f) = built(&r, &plain(), [0.0, top], 30.0, Corner::Extend);
            let at = format!("{w} x {h} cut {clip} to {top}, seam {deg}");
            full_clean(&b);
            assert_eq!(counts(&b), n, "{at}");
            assert_eq!(f.walls.get(1).map(Vec::len), Some(1), "{at}");
            close(volume(&b, Point3::new(centre.x, centre.y, 2.0)), want, 1e-9);
        }
    }
}

/// PF5996 round 2 (t2's 1220zzJW): the span ends at the cut corner's event itself,
/// `z = 1/((2 - √2) tan 30°)`, where the hole is still whole. The stage there is only a
/// cap, its circle seamed afresh (+X); the hole's wall below is seamed where the cap is, so
/// the wall's top rim and the cap's are the same whole edge at any seam given. With a
/// second corner cut (legs 0.5, opposite) one event precedes the end; and the span ending
/// a hair either side of the event. Full clean, one hole wall, volume by the section.
#[test]
fn a_round_hole_whole_at_the_span_end_event_is_seamed_as_its_cap() {
    let t = fmath::tan(30f64.to_radians());
    let at_event = 1.0 / ((2.0 - 2f64.sqrt()) * t);
    close(at_event, 2.956795678960467, 1e-14);
    close(
        clipped_ring_volume(22.0, 20.0, [1.0, 0.0], at_event),
        878.9107395201715,
        1e-12,
    );
    let one = polygon(&[
        p(1.0, 0.0),
        p(22.0, 0.0),
        p(22.0, 20.0),
        p(0.0, 20.0),
        p(0.0, 1.0),
    ]);
    let two = polygon(&[
        p(1.0, 0.0),
        p(22.0, 0.0),
        p(22.0, 19.5),
        p(21.5, 20.0),
        p(0.0, 20.0),
        p(0.0, 1.0),
    ]);
    for (outer, clips) in [(one, [1.0, 0.0]), (two, [1.0, 0.5])] {
        for top in [at_event, at_event - 2e-6, at_event + 2e-6] {
            let want = clipped_ring_volume(22.0, 20.0, clips, top);
            for deg in [0.0, 10.0, 45.0, 90.0, 200.0, 270.0] {
                let hole = vec![seamed_circle(p(11.0, 10.0), 4.0, deg, Sense::Reversed)];
                let r = region(outer.clone(), vec![hole]);
                let (b, f) = built(&r, &plain(), [0.0, top], 30.0, Corner::Extend);
                let at = format!("cuts {clips:?} to {top}, seam {deg}");
                full_clean(&b);
                if clips[1] == 0.0 && top == at_event {
                    assert_eq!(counts(&b), (8, 17, 11), "{at}");
                }
                assert_eq!(f.walls.get(1).map(Vec::len), Some(1), "{at}");
                // an end within the resolution of the event is taken at the event: the
                // volume differs from the section integral to `top` by that slab, at most
                // 2e-6 x the section there (about 205 mm²), 5e-7 relative
                let rel = if top == at_event { 1e-9 } else { 1e-6 };
                close(volume(&b, Point3::new(11.0, 10.0, 1.0)), want, rel);
            }
        }
    }
}

/// PF5937 (the tapered stadium's offset line): a `D` of radius 10 and length 30 whose lower
/// line starts `o` along itself past the circle's tangent point, at `(o, -sqrt(100 - o^2))`,
/// so it leaves the circle at a corner of about `o / 10` radians, as a sketch line snapped to
/// the circle a little off the tangent point does. Pieces, counter-clockwise: the arc from
/// `(0, 10)` round to that point, the line to `(30, -10)`, up to `(30, 10)`, back to `(0, 10)`
/// (tangent to the arc there).
fn offset_d(o: f64) -> (Region, Point2) {
    let (r, l) = (10.0, 30.0);
    let at = p(o, -(r * r - o * o).sqrt());
    let d = region(
        vec![
            Segment::arc(p(0.0, 0.0), p(0.0, r), at, Sense::Forward),
            Segment::line(at, p(l, -r)),
            Segment::line(p(l, -r), p(l, r)),
            Segment::line(p(l, r), p(0.0, r)),
        ],
        vec![],
    );
    (d, at)
}

/// The section of [`offset_d`] moved in by `d`, independently of the build: the lower line
/// moved `d` to its left, the arc's radius `10 - d`, the right line to `x = 30 - d`, the top
/// to `y = 10 - d`. The corner where the line meets the circle is the root of
/// `|foot + s u|^2 = (10 - d)^2` on the side of the start (`s` of the start's sign); the area
/// is the polygon through the four corners plus the circular segment over the chord from
/// `(0, 10 - d)` counter-clockwise to that corner.
fn offset_d_area(o: f64, d: f64) -> f64 {
    let (r, l) = (10.0, 30.0);
    let start = [o, -(r * r - o * o).sqrt()];
    let (dx, dy) = (l - start[0], -r - start[1]);
    let len = fmath::hypot(dx, dy);
    let u = [dx / len, dy / len];
    let n = [-u[1], u[0]];
    let c = n[0] * start[0] + n[1] * start[1] + d;
    let rho = r - d;
    let s0 = u[0] * start[0] + u[1] * start[1];
    let s = s0.signum() * (rho * rho - c * c).sqrt();
    let j = [c * n[0] + s * u[0], c * n[1] + s * u[1]];
    // the moved line meets x = 30 - d
    let x = l - d;
    let q = [x, (c - n[0] * x) / n[1]];
    let pts = [[0.0, rho], j, q, [x, rho]];
    let mut poly = 0.0;
    for k in 0..4 {
        let (a, b) = (pts[k], pts[(k + 1) % 4]);
        poly += a[0] * b[1] - b[0] * a[1];
    }
    let theta = fmath::atan2(j[1], j[0]) + 2.0 * PI - FRAC_PI_2;
    0.5 * poly + 0.5 * rho * rho * (theta - fmath::sin(theta))
}

/// PF5937: the `D` with its line `o` off the tangent point drafts at 5 degrees over 10 for
/// every offset, from the tangent itself to a corner of 0.01 radians: six faces (the cone,
/// three planes, two caps), the full check clean, the volume within 1e-11 of the section's
/// integral, and the seam up the corner (a parabola, or its chord where the parabola is too
/// narrow to hold: an offset below about 2e-5) through the corner at the base and on both
/// walls to 1e-9. An offset below the resolution is read as the tangent `D`, so its seam goes up
/// from the tangent point. At 1e-3 the volume is below the tangent `D`'s by about `30 o^2 h / 40` =
/// 7.5e-6 (the sliver the line cuts off, to 10%), which the tolerance resolves.
#[test]
fn a_line_leaving_a_circle_off_its_tangent_point_drafts_at_any_offset() {
    let (h, t) = (10.0, fmath::tan(5.0_f64.to_radians()));
    let tangent = integral(h, |z| offset_d_area(0.0, z * t));
    for o in [0.0, 1e-6, 1e-5, 7.461_253_125_413_648e-5, 1e-4, 1e-3, 1e-2] {
        let (d, at) = offset_d(o);
        let (b, _) = built(&d, &plain(), [0.0, h], 5.0, Corner::Extend);
        full_clean(&b);
        assert_eq!(b.faces().len(), 6, "offset {o}");
        let want = integral(h, |z| offset_d_area(o, z * t));
        let got = volume(&b, Point3::new(15.0, 0.0, h / 2.0));
        assert!(
            (got - want).abs() <= 1e-11 * want,
            "offset {o}: {got} vs {want}"
        );
        if o == 1e-3 {
            let sliver = 30.0 * o * o * h / 40.0;
            assert!(
                (tangent - want - sliver).abs() < 0.1 * sliver,
                "{tangent} {want}"
            );
        }
        // the seam from the corner: on the line's plane and on the cone
        let at = if o < 1e-5 { p(0.0, -10.0) } else { at };
        let base = Point3::new(at.x, at.y, 0.0);
        let (u, v) = (30.0 - at.x, -10.0 - at.y);
        let len = fmath::hypot(u, v);
        let n = [-v / len, u / len];
        let mut seams = 0;
        for e in b.edges() {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                continue;
            };
            let ends = [curve.point(interval.min()), curve.point(interval.max())];
            if !ends.iter().any(|q| (*q - base).length() < 1e-9)
                || ends.iter().all(|q| q.z.abs() < 1e-9)
            {
                continue;
            }
            seams += 1;
            for i in 0..=16 {
                let s = interval.min() + (interval.max() - interval.min()) * f64::from(i) / 16.0;
                let q = curve.point(s);
                let dz = q.z * t;
                let off = n[0] * (q.x - at.x) + n[1] * (q.y - at.y) - dz;
                assert!(off.abs() < 1e-9, "offset {o}: {q:?} off the plane by {off}");
                let gap = fmath::hypot(q.x, q.y) - (10.0 - dz);
                assert!(gap.abs() < 1e-9, "offset {o}: {q:?} off the cone by {gap}");
            }
        }
        assert_eq!(seams, 1, "offset {o}");
    }
}

/// `a + b` exactly, as the rounded sum and its error.
fn two_sum(a: f64, b: f64) -> (f64, f64) {
    let s = a + b;
    let bb = s - a;
    (s, (a - (s - bb)) + (b - bb))
}

/// A double-double `(hi, lo)` sum.
fn dd_add(x: (f64, f64), y: (f64, f64)) -> (f64, f64) {
    let (s, e) = two_sum(x.0, y.0);
    two_sum(s, e + x.1 + y.1)
}

/// A double-double product.
fn dd_mul(x: (f64, f64), y: (f64, f64)) -> (f64, f64) {
    let (p, e) = scx_num::eft::two_prod(x.0, y.0);
    two_sum(p, e + x.0 * y.1 + x.1 * y.0)
}

/// The point a seam's stored curve holds at `t`, evaluated from its stored binary64 numbers
/// in double-double, not by `Curve::point` (which repeats the cancellation of a far frame):
/// a line `origin + t direction`, a parabola `V + F t^2 x + 2 F t y` (the `y` term signed by
/// its sense).
fn stored_point(curve: &Curve, t: f64) -> [f64; 3] {
    let d = |v: f64| (v, 0.0);
    match curve {
        Curve::Line(l) => {
            let (o, v) = (l.origin(), l.direction());
            let c = |o: f64, v: f64| dd_add(d(o), dd_mul(d(v), d(t))).0;
            [c(o.x, v.x), c(o.y, v.y), c(o.z, v.z)]
        }
        Curve::Parabola(p) => {
            let fr = p.frame();
            let (v, x, y) = (fr.origin(), *fr.x(), *fr.y());
            let f = p.focal().mm();
            let sy = if p.sense() == Sense::Forward {
                1.0
            } else {
                -1.0
            };
            let ft2 = dd_mul(dd_mul(d(f), d(t)), d(t));
            let ft = dd_mul(d(2.0 * f * sy), d(t));
            let c = |v: f64, x: f64, y: f64| {
                dd_add(d(v), dd_add(dd_mul(ft2, d(x)), dd_mul(ft, d(y)))).0
            };
            [c(v.x, x.x, y.x), c(v.y, x.y, y.y), c(v.z, x.z, y.z)]
        }
        other => panic!("a line-arc seam stored as {other:?}"),
    }
}

/// The seams of a drafted body from `frame`'s plane (edges whose two ends differ in height
/// along the frame's z), each checked from its stored numbers ([`stored_point`]) in the
/// frame's coordinates: its ends on its vertices to the zone, and 17 points on the line's
/// wall `on_plane` and the cone `on_cone` (each a signed distance in the frame) to the zone.
/// Returns the seams' kinds: `(lines, parabolas)` among the seams that leave the line.
fn check_seams(
    b: &Brep,
    frame: &Frame,
    on_plane: impl Fn([f64; 3]) -> f64,
    on_cone: impl Fn([f64; 3]) -> f64,
) -> (usize, usize) {
    const ZONE: f64 = 1e-5;
    let local = |p: [f64; 3]| {
        let o = frame.origin();
        let q = Vec3::new(p[0] - o.x, p[1] - o.y, p[2] - o.z);
        [q.dot(*frame.x()), q.dot(*frame.y()), q.dot(*frame.z())]
    };
    let (mut lines, mut parabolas) = (0, 0);
    for e in b.edges() {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        if matches!(curve, Curve::Circle(_)) {
            continue;
        }
        let ends = [interval.min(), interval.max()].map(|t| local(stored_point(curve, t)));
        if (ends[0][2] - ends[1][2]).abs() < 1e-3 {
            continue;
        }
        // only the seams on a cone and the line's plane
        if on_cone(ends[0]).abs() > 1e-3 || on_plane(ends[0]).abs() > 1e-3 {
            continue;
        }
        let verts = [e.start().point(), e.end().point()].map(|v| local([v.x, v.y, v.z]));
        for (k, end) in ends.iter().enumerate() {
            let gap = |v: &[f64; 3]| {
                (0..3)
                    .map(|i| end[i] - v[i])
                    .fold(0.0_f64, |m, x| m.max(x.abs()))
            };
            let miss = gap(&verts[0]).min(gap(&verts[1]));
            assert!(
                miss <= ZONE,
                "{curve:?}: end {k} at {end:?}, vertices {verts:?}"
            );
        }
        for i in 0..=16 {
            let t = interval.min() + (interval.max() - interval.min()) * f64::from(i) / 16.0;
            let q = local(stored_point(curve, t));
            assert!(
                on_plane(q).abs() <= ZONE,
                "{q:?} off the plane by {}",
                on_plane(q)
            );
            assert!(
                on_cone(q).abs() <= ZONE,
                "{q:?} off the cone by {}",
                on_cone(q)
            );
        }
        match curve {
            Curve::Line(_) => lines += 1,
            _ => parabolas += 1,
        }
    }
    (lines, parabolas)
}

/// t2's review of PF5937 (1220zzLA, zzLZ): the half disc of radius 20 drafted 1.5e-10 degrees
/// over 10. The seams' parabola has its vertex `R / (2 tan)` = 3.819718634e12 mm out, where
/// binary64 holds the ends' heights only to about 2e-4 mm; each seam is one branch whose
/// chord is within 1e-18 mm of it, so it is written as that chord. Checked from the stored
/// numbers, not `Curve::point`: both seams on the line's plane `y = z t` and the cone
/// `r = 20 - z t`, ends on their vertices, to the zone. The top's rim from the stored circle
/// and cone in the frame's coordinates (not the cone's apex, 7.6e12 mm out): at height 10,
/// radius `20 - 10 t`, on the cone's own radius there. A solid, nothing found, the full
/// check clean on the plain frame; on the tilted frame (the control) clean or the one pair
/// PF6120 is open for left undecided, the cone against its top cap: they meet in the rim
/// alone, and the crossing reported there had no witness on both faces (PF6943).
#[test]
fn a_tiny_draft_on_a_half_disc_keeps_its_seams_on_their_walls() {
    let t = fmath::tan(1.5e-10_f64.to_radians());
    for (k, frame) in [plain(), tilted()].into_iter().enumerate() {
        let (b, _) = built(&half_disc(), &frame, [0.0, 10.0], 1.5e-10, Corner::Extend);
        let local = |p: Point3| {
            let q = p - frame.origin();
            [q.dot(*frame.x()), q.dot(*frame.y()), q.dot(*frame.z())]
        };
        // the cone, and the top cap: the plane face at height 10 sharing its rim
        let cones: Vec<_> = b
            .faces()
            .filter_map(|f| match f.surface() {
                scx_surface::Surface::Cone(c) => Some((f, *c)),
                _ => None,
            })
            .collect();
        assert_eq!(cones.len(), 1, "{frame:?}");
        let (cone_face, cone) = cones[0];
        let rim_of = |f: scx_brep::Face<'_, scx_brep::Finished>| {
            f.uses().find_map(|u| {
                let e = u.edge();
                let EdgeShape::Curve {
                    curve: Curve::Circle(c),
                    ..
                } = e.shape()
                else {
                    return None;
                };
                cone_face
                    .uses()
                    .any(|v| v.edge().id() == e.id())
                    .then_some(*c)
            })
        };
        let caps: Vec<_> = b
            .faces()
            .filter(|f| match f.surface() {
                scx_surface::Surface::Plane(p) => {
                    (local(p.frame().origin())[2] - 10.0).abs() < 1e-9
                }
                _ => false,
            })
            .filter_map(|f| rim_of(f).map(|c| (f.id(), c)))
            .collect();
        assert_eq!(caps.len(), 1, "{frame:?}");
        let (cap, rim) = caps[0];
        let centre = local(rim.frame().origin());
        assert!(
            centre[0].abs() < 1e-9 && centre[1].abs() < 1e-9,
            "{centre:?}"
        );
        assert!((centre[2] - 10.0).abs() < 1e-12, "{centre:?}");
        let want = 20.0 - 10.0 * t;
        assert!(
            (rim.radius().mm() - want).abs() < 1e-12,
            "{} vs {want}",
            rim.radius().mm()
        );
        let base = local(cone.frame().origin());
        assert!(base[0].abs() < 1e-9 && base[1].abs() < 1e-9 && base[2].abs() < 1e-12);
        assert!(cone.frame().z().dot(*frame.z()) > 1.0 - 1e-15);
        let on_cone = cone.radius().mm() + cone.slope() * (centre[2] - base[2]);
        assert!(
            (rim.radius().mm() - on_cone).abs() < 1e-12,
            "{on_cone} vs {}",
            rim.radius().mm()
        );
        // the full check
        let doc = Document::default();
        let r = scx_check::check(&b, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
        assert_eq!(r.class, Class::Solid);
        let pf6120 = |u: &scx_check::Undecided| match u {
            scx_check::Undecided::FacesCross { a, b, .. } => {
                (*a, *b) == (cone_face.id(), cap) || (*a, *b) == (cap, cone_face.id())
            }
            _ => false,
        };
        assert!(r.list.is_empty(), "{r:?}");
        assert!(
            r.is_clean() || (k == 1 && r.undecided.len() == 1 && r.undecided.iter().all(pf6120)),
            "{r:?}"
        );
        let (lines, parabolas) = check_seams(
            &b,
            &frame,
            |q| q[1] - q[2] * t,
            |q| fmath::hypot(q[0], q[1]) - (20.0 - q[2] * t),
        );
        assert_eq!((lines, parabolas), (2, 0), "{frame:?}");
    }
}

/// PF5937, both sides of the parabola's focal floor (`EFF_ZERO`, 1e-12) on the `D` of
/// [`offset_d`] at 5 degrees over 10, on the plain and the tilted frame: the focal is about
/// `t o^2 / (4 R |w|)`, 4.9e-13 at `o` = 1.5e-5 (the chord, within 1e-9 of the parabola) and
/// 2.0e-12 at 3e-5 (the parabola). Each seam from the stored numbers on both walls to the
/// zone, the full check clean, the volume to 1e-11 of the section's integral.
#[test]
fn the_offset_seam_is_its_chord_below_the_focal_floor_and_its_parabola_above() {
    let (h, t) = (10.0, fmath::tan(5.0_f64.to_radians()));
    for (o, want) in [(1.5e-5, (1, 0)), (3e-5, (0, 1))] {
        for frame in [plain(), tilted()] {
            let (d, at) = offset_d(o);
            let (b, _) = built(&d, &frame, [0.0, h], 5.0, Corner::Extend);
            full_clean(&b);
            let (u, v) = (30.0 - at.x, -10.0 - at.y);
            let len = fmath::hypot(u, v);
            let n = [-v / len, u / len];
            let kinds = check_seams(
                &b,
                &frame,
                |q| n[0] * (q[0] - at.x) + n[1] * (q[1] - at.y) - q[2] * t,
                |q| fmath::hypot(q[0], q[1]) - (10.0 - q[2] * t),
            );
            assert_eq!(kinds, want, "offset {o}, {frame:?}");
            let o3 = frame.origin() + *frame.x() * 15.0 + *frame.z() * (h / 2.0);
            let got = volume(&b, o3);
            let exact = integral(h, |z| offset_d_area(o, z * t));
            assert!(
                (got - exact).abs() <= 1e-11 * exact,
                "offset {o}: {got} vs {exact}"
            );
        }
    }
}

/// t2's sweep (1220zzLA): at tiny drafts a line-arc profile builds or is refused by a typed
/// unsupported or refusal, never a defect: the half disc and the `D` at offsets 0 and 1e-3,
/// from 1e-12 to 1e-3 degrees, on the plain and the tilted frame. What builds is a solid.
#[test]
fn tiny_drafts_on_line_arc_profiles_build_or_are_refused_but_never_fail() {
    let profiles = [half_disc(), offset_d(0.0).0, offset_d(1e-3).0];
    for deg in [
        1e-12, 1e-11, 1.5e-10, 1e-9, 1e-8, 1e-7, 1e-6, 1e-5, 1e-4, 1e-3,
    ] {
        for frame in [plain(), tilted()] {
            for (k, r) in profiles.iter().enumerate() {
                match taper(r, &frame, [0.0, 10.0], deg, Corner::Extend) {
                    Ok((b, _)) => assert_solid(&b),
                    Err(TaperError::Unsupported(_) | TaperError::Refused(_)) => {}
                    Err(e) => panic!("profile {k} at {deg} degrees: {e:?}"),
                }
            }
        }
    }
}
