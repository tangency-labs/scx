// Written for solidcorex. Apache-2.0.
//! A face that is a very thin part of a ball between two circles, in one loop: a full turn of a
//! short arc (the two circles joined by the seam), and the wedge of a ball between two planes
//! almost the same. The arcs of such a loop turn no way in all, as the arcs of no loop do, and
//! the enclosure took the face for the whole ball.
//!
//! **Truth.** The volumes in closed form: a cylinder and a zone of a ball, a bar under a zone,
//! and `2/3 rho^3 tan a` for the wedge of half a ball's section of radius `rho`.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]
// The closed forms the test checks against, not code under test.
#![allow(clippy::disallowed_methods)]

use core::f64::consts::PI;

use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeShape, EdgeUse, FaceRecord, LoopRecord, RegionId,
    ShellRecord, UseGeom, VertexRecord,
};
use scx_check::Contacts;
use scx_curve::{Circle, Curve, Line};
use scx_make::{Turn, revolve};
use scx_mass::{Sign, enclose_volume, volume_signed};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::{Plane, Sphere, Surface};

/// The profile's second axis along `z`, and a turned placing away from the origin.
fn placings() -> [Frame; 2] {
    [
        Frame::new(Point3::ORIGIN, Vec3::new(0.0, -1.0, 0.0), Vec3::X).unwrap(),
        Frame::new(
            Point3::new(1.0, 2.0, 3.0),
            Vec3::new(0.2, -0.5, 0.9),
            Vec3::X,
        )
        .unwrap(),
    ]
}

/// The outline through `pts`, closed on the axis, its third side an arc about `centre`.
fn turned(pts: [Point2; 5], centre: Point2, sense: Sense, place: &Frame) -> Brep {
    let doc = Document::default();
    let [a, b, c, d, e] = pts;
    let outline = vec![
        Segment::line(a, b),
        Segment::line(b, c),
        Segment::arc(centre, c, d, sense),
        Segment::line(d, e),
        Segment::line(e, a),
    ];
    let region = Region::new(outline, vec![], doc.resolution()).unwrap();
    revolve(&region, place, Turn::Full, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// The enclosures hold `want`, for the body and for each shell with its sign.
fn holds(b: &Brep, want: f64, what: &str) {
    let (stop, slack) = (Stop::new(), 1e-9 * want);
    let e = enclose_volume(b, 1e-6 * want, &mut Budget::unlimited(), &stop).unwrap();
    assert!(
        e.lo - slack <= want && want <= e.hi + slack,
        "{what}: [{}, {}] does not hold {want}",
        e.lo,
        e.hi
    );
    for r in b.regions() {
        let t = if r.is_outside() { -want } else { want };
        for s in r.shells() {
            let v = volume_signed(
                b,
                s.id(),
                &mut Scratch::new(),
                &mut Budget::unlimited(),
                &stop,
            )
            .unwrap();
            assert!(
                v.lo - slack <= t && t <= v.hi + slack,
                "{what}: [{}, {}] does not hold {t}",
                v.lo,
                v.hi
            );
            assert_eq!(v.sign == Sign::Positive, t > 0.0, "{what}");
        }
    }
    let doc = Document::default();
    scx_check::contract(b, &mut PlainCx::new().cx(&doc), Contacts::Refused)
        .unwrap_or_else(|e| panic!("{what}: contract {e:?}"));
}

#[test]
fn a_bar_with_a_thin_ball_band_at_its_top_edge_holds_its_closed_form() {
    for place in &placings() {
        for (r, step) in [(100.0_f64, 1e-7), (100.0, 4e-7), (1e3, 1e-7), (100.0, 1e-6)] {
            let (z1, z2) = (0.3 * r, (0.3 + step) * r);
            let (r1, r2) = ((r * r - z1 * z1).sqrt(), (r * r - z2 * z2).sqrt());
            let pts = [(0.0, -r), (r1, -r), (r1, z1), (r2, z2), (0.0, z2)]
                .map(|(x, y)| Point2::new(x, y));
            let b = turned(pts, Point2::ORIGIN, Sense::Forward, place);
            let zone = |z: f64| PI * (r * r * z - z * z * z / 3.0);
            let want = PI * r1 * r1 * (z1 + r) + zone(z2) - zone(z1);
            holds(&b, want, &format!("R {r} step {step}"));
        }
    }
}

#[test]
fn a_bar_with_a_thin_hollow_ball_band_is_not_inside_out() {
    for place in &placings() {
        for (r, rim, step) in [
            (100.0, 10.0, 4e-7),
            (100.0, 50.0, 1e-7),
            (1e3, 10.0, 1e-7),
            (100.0, 10.0, 1e-5),
        ] {
            let (r1, r2) = (rim, rim - r * step);
            let low = |x: f64| rim + r - (r * r - x * x).sqrt();
            let (z1, z2) = (low(r1), low(r2));
            let pts = [(0.0, 0.0), (r1, 0.0), (r1, z1), (r2, z2), (0.0, z2)]
                .map(|(x, y)| Point2::new(x, y));
            let b = turned(pts, Point2::new(0.0, rim + r), Sense::Reversed, place);
            // The band is flat to `step^2`, so the ring under it is its mean height.
            let want = PI * (r2 * r2 * z2 + (r1 * r1 - r2 * r2) * 0.5 * (z1 + z2));
            holds(&b, want, &format!("R {r} rim {rim} step {step}"));
        }
    }
}

/// The wedge of the ball of radius `r` between two planes `a` apart about the chord at the
/// height `h`, the ball's poles on the chord's direction.
fn wedge(r: f64, h: f64, a: f64) -> Brep {
    let doc = Document::default();
    let rho = (r * r - h * h).sqrt();
    let n = Vec3::new(0.0, -a.sin(), a.cos());
    let mut d = Draft::new();
    let outer = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let solid = d.add_region(true).unwrap();
    let inner = d.add_shell(ShellRecord::new(solid)).unwrap();
    let (p, q) = (Point3::new(rho, 0.0, h), Point3::new(-rho, 0.0, h));
    let ends = [p, q].map(|at| d.add_vertex(VertexRecord::new(at)).unwrap());
    let circle = |o: Point3, z: Vec3, radius: f64| {
        let f = Frame::new(o, z, Vec3::X).unwrap();
        Curve::Circle(Circle::new(f, Length::from_mm(radius), Sense::Forward).unwrap())
    };
    let k = h * a.cos();
    let off = (h * a.sin()).atan2(rho);
    let [ea, eb, el] = [
        (circle(Point3::new(0.0, 0.0, h), Vec3::Z, rho), 0.0, PI),
        (
            circle(Point3::ORIGIN + n * k, n, (r * r - k * k).sqrt()),
            off,
            PI - off,
        ),
        (Curve::Line(Line::new(p, q - p).unwrap()), 0.0, 1.0),
    ]
    .map(|(curve, lo, hi)| {
        let interval = Extent1d::new(lo, hi).unwrap();
        d.add_edge(EdgeGeom::new(EdgeShape::Curve { curve, interval }, ends))
            .unwrap()
    });
    let plane = |z: Vec3| Surface::Plane(Plane::new(Frame::new(p, z, Vec3::X).unwrap()));
    let chart = Frame::new(Point3::ORIGIN, Vec3::X, Vec3::Z).unwrap();
    let ball = Sphere::new(chart, Length::from_mm(r), Sense::Forward).unwrap();
    let (f, b) = (Sense::Forward, Sense::Reversed);
    for (surface, uses) in [
        (plane(Vec3::new(0.0, 0.0, -1.0)), [(el, f), (ea, b)]),
        (plane(n), [(eb, f), (el, b)]),
        (Surface::Sphere(ball), [(ea, f), (eb, b)]),
    ] {
        let uses = uses.map(|(e, s)| EdgeUse::new(e, s, UseGeom::Point(Point2::ORIGIN)));
        let record = FaceRecord::new(
            surface,
            [outer, inner],
            vec![LoopRecord::new(uses.to_vec())],
        );
        let id = d.add_face(record).unwrap();
        d.write_pcurves(id, &doc).unwrap();
    }
    d.finish(&doc).unwrap().0
}

#[test]
fn a_wedge_of_a_ball_between_planes_almost_the_same_is_not_the_ball() {
    let (r, h, a) = (1e3, 300.0, 5e-10);
    let b = wedge(r, h, a);
    let want = 2.0 / 3.0 * (r * r - h * h).powf(1.5) * a.tan();
    // So thin that the cells need not close: a stop is an honest answer, a wrong one is not.
    let e = enclose_volume(&b, 1.0, &mut Budget::unlimited(), &Stop::new()).unwrap();
    assert!(
        e.lo <= want && want <= e.hi,
        "[{}, {}] does not hold {want}",
        e.lo,
        e.hi
    );
}
