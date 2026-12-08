// Written for solidcorex. Apache-2.0.
//! The pin's #24737 test `a_lone_round_between_two_cylinders_rolls_onto_a_sharp_edge_and_ends_on_the_caps`
//! (`tangent_rollover.rs`, row PF2223). Two upright lobes, the disc of radius 41 about
//! (40, 0) and the disc of radius 30 about (-20, 15), 15 tall. The second lobe's wall is cut
//! flat along the chord from 35.128 to 95 degrees about its axis. The concave edge where the
//! lobes cross is rounded. The second lobe's face beside the round is then a sliver: from the
//! crossing to the chord's sharp edge `Q`. Past the radius at which the ball's contact on that
//! wall reaches `Q`, the ball rolls on the sharp edge. The round runs from its foot on the
//! first lobe to `Q` and ends on the caps.
//!
//! Truth: the body is the section extruded, so its volume is 15 times the section's area. The
//! area comes from Green's theorem over the outline's arcs and lines: the lobes less the cut
//! segment, plus the region the ball adds. The ball's centre is `41 + r` from the first lobe's
//! centre and `r` from `Q`, outside the second lobe. The added region is bounded by the first
//! lobe's arc from the crossing to the foot, the ball's arc from the foot to `Q`, and the
//! second lobe's arc from `Q` back to the crossing. The pin's own figures are checked too.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Size, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

const A: ([f64; 2], f64) = ([40.0, 0.0], 41.0);
const B: ([f64; 2], f64) = ([-20.0, 15.0], 30.0);
const HEIGHT: f64 = 15.0;
/// Where the second lobe's chord starts and ends, degrees about its axis (the pin's
/// `LOBE_SEAM`, 0.6131 rad, and 95).
const CHORD: [f64; 2] = [0.6131 * 180.0 / PI, 95.0];

fn p(x: [f64; 2]) -> Point2 {
    Point2::new(x[0], x[1])
}

fn on(c: ([f64; 2], f64), deg: f64) -> [f64; 2] {
    let a = deg.to_radians();
    [c.0[0] + c.1 * fmath::cos(a), c.0[1] + c.1 * fmath::sin(a)]
}

fn angle(c: [f64; 2], q: [f64; 2]) -> f64 {
    fmath::atan2(q[1] - c[1], q[0] - c[0])
}

/// The two points where the circles `a` and `b` cross: left, then right of the way from
/// `a`'s centre to `b`'s.
fn crossings(a: ([f64; 2], f64), b: ([f64; 2], f64)) -> [[f64; 2]; 2] {
    let (d0, d1) = (b.0[0] - a.0[0], b.0[1] - a.0[1]);
    let d = (d0 * d0 + d1 * d1).sqrt();
    let x = (d * d + a.1 * a.1 - b.1 * b.1) / (2.0 * d);
    let h = (a.1 * a.1 - x * x).sqrt();
    let (u0, u1) = (d0 / d, d1 / d);
    let m = [a.0[0] + u0 * x, a.0[1] + u1 * x];
    [
        [m[0] - u1 * h, m[1] + u0 * h],
        [m[0] + u1 * h, m[1] - u0 * h],
    ]
}

/// Green's theorem's `1/2 (x dy - y dx)` over the arc of the circle `c` from angle `from`
/// to `to`.
fn arc_area(c: ([f64; 2], f64), from: f64, to: f64) -> f64 {
    let ([cx, cy], r) = c;
    0.5 * (r * r * (to - from) + cx * r * (fmath::sin(to) - fmath::sin(from))
        - cy * r * (fmath::cos(to) - fmath::cos(from)))
}

fn line_area(a: [f64; 2], b: [f64; 2]) -> f64 {
    0.5 * (a[0] * b[1] - a[1] * b[0])
}

/// `to` moved by whole turns to within half a turn of `from`.
fn short(from: f64, to: f64) -> f64 {
    let mut d = to - from;
    while d > PI {
        d -= 2.0 * PI;
    }
    while d < -PI {
        d += 2.0 * PI;
    }
    from + d
}

/// `to` moved by whole turns to lie after `from` (counter-clockwise).
fn ahead(from: f64, to: f64) -> f64 {
    let mut t = to;
    while t <= from {
        t += 2.0 * PI;
    }
    t
}

/// The outline counter-clockwise: the upper crossing `x1`, the second lobe's arc to `Q`, the
/// chord, the second lobe's arc to the lower crossing `x2`, the first lobe's arc back to
/// `x1`. With its area by Green's theorem.
fn outline() -> (Vec<Segment>, f64, [f64; 2]) {
    let [x1, x2] = crossings(A, B);
    let (x1, x2) = if x1[1] > x2[1] { (x1, x2) } else { (x2, x1) };
    let (q, q2) = (on(B, CHORD[0]), on(B, CHORD[1]));
    let segs = vec![
        Segment::arc(p(B.0), p(x1), p(q), Sense::Forward),
        Segment::line(p(q), p(q2)),
        Segment::arc(p(B.0), p(q2), p(x2), Sense::Forward),
        Segment::arc(p(A.0), p(x2), p(x1), Sense::Forward),
    ];
    let b0 = angle(B.0, x1);
    let area = arc_area(B, b0, ahead(b0, angle(B.0, q)))
        + line_area(q, q2)
        + arc_area(B, angle(B.0, q2), ahead(angle(B.0, q2), angle(B.0, x2)))
        + arc_area(A, angle(A.0, x2), ahead(angle(A.0, x2), angle(A.0, x1)));
    (segs, area, x1)
}

/// The area the round `r` adds, its ball on the sharp edge `Q` (the pin's
/// `lobe_edge_round_area`).
fn round_area(r: f64, x1: [f64; 2]) -> f64 {
    let q = on(B, CHORD[0]);
    let cs = crossings((A.0, A.1 + r), (q, r));
    let outside: Vec<[f64; 2]> = cs
        .into_iter()
        .filter(|c| fmath::hypot(c[0] - B.0[0], c[1] - B.0[1]) > B.1)
        .collect();
    assert_eq!(outside.len(), 1, "r {r}: the ball outside the second lobe");
    let c = outside[0];
    let l = fmath::hypot(c[0] - A.0[0], c[1] - A.0[1]);
    let t1 = [
        A.0[0] + A.1 * (c[0] - A.0[0]) / l,
        A.0[1] + A.1 * (c[1] - A.0[1]) / l,
    ];
    let (q0, q1) = (angle(A.0, x1), angle(A.0, t1));
    let (s1, s2) = (angle(c, t1), angle(c, q));
    let (u1, u2) = (angle(B.0, q), angle(B.0, x1));
    (arc_area(A, q0, short(q0, q1))
        + arc_area((c, r), s1, short(s1, s2))
        + arc_area(B, u1, short(u1, u2)))
    .abs()
}

fn lobes() -> (Brep, EdgeId, [f64; 2], f64) {
    let doc = Document::default();
    let (segs, area, x1) = outline();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let frame = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let body = made::extrude(
        &region,
        &frame,
        Span::new(Length::from_mm(0.0), Length::from_mm(HEIGHT)),
        &doc,
    )
    .unwrap()
    .body;
    let at = Point3::new(x1[0], x1[1], HEIGHT / 2.0);
    let edge = body
        .edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                (curve.point(interval.mid()) - at).length() < 1e-6
            }
            EdgeShape::Collapsed => false,
        })
        .unwrap()
        .id();
    (body, edge, x1, area)
}

fn vol(b: &Brep) -> f64 {
    let (mut s, mut budget) = (Scratch::new(), Budget::unlimited());
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut s,
        &mut budget,
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// Past the reach the ball rolls on the sharp edge: built, Full-check clean, at the closed
/// form and the pin's figures, the round one cylinder, the sliver gone (the pin's 6 faces).
#[test]
fn a_lone_round_between_two_cylinders_rolls_onto_a_sharp_edge_and_ends_on_the_caps() {
    for (r, pin) in [
        (6.1, 117_420.807_576_322_75),
        (8.0, 117_491.865_384_067_47),
        (10.0, 117_544.581_020_668_83),
    ] {
        let (body, e, x1, area) = lobes();
        let expected = HEIGHT * (area + round_area(r, x1));
        assert!(
            (expected - pin).abs() < 1e-6,
            "r {r}: closed form {expected}"
        );
        assert!((vol(&body) - HEIGHT * area).abs() < 1e-9 * HEIGHT * area);
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let asks = [BlendAsk {
            edges: vec![e],
            size: Size::Radius(Length::from_mm(r)),
            section: Section::Circle,
        }];
        let got = blend(&body, &asks, &mut cx).unwrap_or_else(|err| panic!("r {r}: {err:?}"));
        let out = &got.done.body;
        let report = scx_check::check(out, &mut cx, Scope::Full).unwrap();
        assert_eq!(report.class, Class::Solid, "r {r}: {report:?}");
        assert!(
            report.list.is_empty() && report.undecided.is_empty(),
            "r {r}: {report:?}"
        );
        let v = vol(out);
        assert!(
            (v - expected).abs() < 1e-9 * expected,
            "r {r}: volume {v}, expected {expected}"
        );
        assert_eq!(got.made.len(), 1, "r {r}");
        assert!(matches!(
            out.face(got.made[0].face()).unwrap().surface(),
            Surface::Cylinder(_)
        ));
        // the caps, the first lobe, the round, the chord's flat and the second lobe's wall
        // past it: the sliver is gone
        assert_eq!(out.faces().count(), 6, "r {r}");
    }
}
