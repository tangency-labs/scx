// Written for solidcorex. Apache-2.0.
//! A round along an upright edge of a prism whose top is two faces, the round's two rails
//! leaving onto the two (rows `PF8622`, `PF8896`, `angled_corner_block`), and a chamfer or round
//! of an edge between a bulging and a hollow wall there (row `PF8943`).
//!
//! The body is an upright prism cut by a top `z = h` that is a prism the other way, and the
//! round runs on past its ends for the top to cut, so what it takes off is `h` integrated over
//! the section it takes: closed forms and Simpson's rule on smooth integrands, no kernel.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Chamfer, InsertError, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

/// The top's height where it is level.
const H: f64 = 10.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn q(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn prism(segments: Vec<Segment>, frame: &Frame, span: [f64; 2]) -> Brep {
    let doc = Document::default();
    let region = Region::new(segments, vec![], doc.resolution()).unwrap();
    made::extrude(&region, frame, Span::new(mm(span[0]), mm(span[1])), &doc)
        .unwrap()
        .body
}

/// The upright prism on `section`, under the top's own prism.
fn under(section: Vec<Segment>, top: &Brep) -> Brep {
    let upright = prism(section, &Frame::WORLD, [0.0, 2.0 * H]);
    let doc = Document::default();
    boolean(
        &upright,
        top,
        BooleanOp::Intersect,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

/// The upright edge at `(x, y)`.
fn upright_at(body: &Brep, x: f64, y: f64) -> EdgeId {
    let on = |p: Point3| fmath::hypot(p.x - x, p.y - y) < 1e-6;
    let mut found = body.edges().filter(|e| match e.shape() {
        EdgeShape::Curve { curve, interval } => {
            on(curve.point(interval.min())) && on(curve.point(interval.max()))
        }
        EdgeShape::Collapsed => false,
    });
    let e = found.next().unwrap().id();
    assert!(found.next().is_none());
    e
}

fn vol(b: &Brep) -> f64 {
    let (mut s, mut budget) = (Scratch::new(), Budget::unlimited());
    let accuracy = RelAccuracy::new(1e-12).unwrap();
    volume(b, accuracy, &mut s, &mut budget, &Stop::new())
        .unwrap()
        .value
}

/// What the blend takes off, its body a clean solid.
fn taken(body: &Brep, edge: EdgeId, size: Size, section: Section) -> Result<f64, InsertError> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let asks = [BlendAsk {
        edges: vec![edge],
        size,
        section,
    }];
    let out = blend(body, &asks, &mut cx)?.done.body;
    let report = scx_check::check(&out, &mut cx, Scope::Full).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    assert!(report.list.is_empty(), "{report:?}");
    Ok(vol(body) - vol(&out))
}

/// Simpson's rule over `[a, b]`.
fn integral(a: f64, b: f64, f: impl Fn(f64) -> f64) -> f64 {
    let n = 400;
    let h = (b - a) / f64::from(n);
    let weight = |i: i32| match i {
        0 => 1.0,
        _ if i == n => 1.0,
        _ if i % 2 == 1 => 4.0,
        _ => 2.0,
    };
    (0..=n)
        .map(|i| weight(i) * f(a + h * f64::from(i)))
        .sum::<f64>()
        * h
        / 3.0
}

/// PF8622, PF8896: the wall `y = 0` meets the side `x = 0` over an arc r 5 about `(5, 3)`,
/// tangent to the side at `y = 3`; their edge, at `(1, 0)`, is rounded r > 3, so the ball rolls
/// off the arc onto the side. The top is level up to `x = 2.5` and falls from there as a round
/// r 20: the edge ends on the level part, the round's rail on the wall, at `x = r`, on the
/// falling one.
#[test]
fn a_round_rolled_onto_a_side_ends_across_a_rounded_top() {
    let (rim, fall, ball_past, far): (f64, f64, f64, f64) = (5.0, 20.0, 2.5, 15.0);
    let drop = |x: f64| fall - (fall * fall - (x - ball_past) * (x - ball_past)).sqrt();
    let section = vec![
        Segment::arc(q(rim, 3.0), q(0.0, 3.0), q(1.0, 0.0), Sense::Forward),
        Segment::line(q(1.0, 0.0), q(20.0, 0.0)),
        Segment::line(q(20.0, 0.0), q(20.0, 20.0)),
        Segment::line(q(20.0, 20.0), q(0.0, 20.0)),
        Segment::line(q(0.0, 20.0), q(0.0, 3.0)),
    ];
    let end = q(far, H - drop(far));
    let top = vec![
        Segment::line(q(-5.0, -1.0), q(far, -1.0)),
        Segment::line(q(far, -1.0), end),
        Segment::arc(q(ball_past, H - fall), end, q(ball_past, H), Sense::Forward),
        Segment::line(q(ball_past, H), q(-5.0, H)),
        Segment::line(q(-5.0, H), q(-5.0, -1.0)),
    ];
    // seen along y: x as it is, the profile's y the height
    let frame = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let body = under(section, &prism(top, &frame, [-25.0, 5.0]));
    // the square corner's part the arc has taken already
    let gone = 3.0 * rim - (6.0 + 0.5 * rim * rim * fmath::atan2(3.0, 4.0));
    for r in [3.2, 3.4, 3.6] {
        let ball = |x: f64| r - (r * r - (r - x) * (r - x)).sqrt();
        let truth =
            H * (r * r * (1.0 - PI / 4.0) - gone) - integral(ball_past, r, |x| drop(x) * ball(x));
        let edge = upright_at(&body, 1.0, 0.0);
        let got = taken(&body, edge, Size::Radius(mm(r)), Section::Circle)
            .unwrap_or_else(|e| panic!("r {r}: {e:?}"));
        assert!((got - truth).abs() < 1e-6, "r {r}: {got}, not {truth}");
    }
}

/// PF8943: the edge at the origin between a bulging wall r 10 about `(10, 0)` and a hollow one of the
/// same radius about `(0, -10)`, square to each other, under a top level up to 0.1 beside the edge
/// and falling from there at slope 1 along `(1, -1)`. The blend ends on both. The two radii being
/// one, the feet were read from a direction only rounding was left of: the chamfer took 40 for 1.25,
/// 58 for 4.96 and 102 for 19.5 with nothing found, and the round was refused.
///
/// The truth is the top's height over the plan of what is taken, along `u` in the fall's direction
/// and `v` square to it, where both walls and both blends are functions `v(u)`.
#[test]
fn a_blend_between_a_bulging_and_a_hollow_wall_ends_under_a_falling_top() {
    let (r, level, k): (f64, f64, f64) = (10.0, 0.1, 0.5_f64.sqrt());
    let a = r * k;
    let far = r * (3.0_f64.sqrt() / 2.0);
    let section = vec![
        Segment::arc(q(0.0, -r), q(0.0, 0.0), q(5.0, far - r), Sense::Reversed),
        Segment::line(q(5.0, far - r), q(5.0, far)),
        Segment::arc(q(r, 0.0), q(5.0, far), q(0.0, 0.0), Sense::Forward),
    ];
    let top = vec![
        Segment::line(q(-30.0, -40.0), q(30.0, -40.0)),
        Segment::line(q(30.0, -40.0), q(30.0, H + level - 30.0)),
        Segment::line(q(30.0, H + level - 30.0), q(level, H)),
        Segment::line(q(level, H), q(-30.0, H)),
        Segment::line(q(-30.0, H), q(-30.0, -40.0)),
    ];
    let frame = Frame::new(
        Point3::ORIGIN,
        Vec3::new(-k, -k, 0.0),
        Vec3::new(k, -k, 0.0),
    )
    .unwrap();
    let body = under(section, &prism(top, &frame, [-30.0, 30.0]));
    let edge = upright_at(&body, 0.0, 0.0);

    let height = |u: f64| H - (u - level).max(0.0);
    let wall = |u: f64| {
        let half = (r * r - (u - a) * (u - a)).sqrt();
        if u < 0.0 { a - half } else { half - a }
    };
    let truth = |[from, to]: [f64; 2], blend: &dyn Fn(f64) -> f64| {
        [[from, 0.0], [0.0, level], [level, to]]
            .map(|[p, q]| integral(p, q, |u| height(u) * (blend(u) - wall(u))))
            .iter()
            .sum::<f64>()
    };
    let got = |size: Size, section: Section, d: f64| {
        taken(&body, edge, size, section).unwrap_or_else(|e| panic!("{d}: {e:?}"))
    };
    for d in [0.5, 1.0, 2.0, 3.0] {
        // `d` along each wall from the edge
        let (s, c) = (fmath::sin(d / r), fmath::cos(d / r));
        let foot = |x: f64, y: f64| [r * k * (x - y), r * k * (x + y)];
        let ([u0, v0], [u1, v1]) = (foot(1.0 - c, s), foot(s, c - 1.0));
        let chord = |u: f64| v0 + (v1 - v0) * (u - u0) / (u1 - u0);
        let want = truth([u0, u1], &chord);
        let took = got(Size::Chamfer(Chamfer::Equal(mm(d))), Section::Chord, d);
        assert!(
            (took - want).abs() < 1e-7,
            "chamfer {d}: {took}, not {want}"
        );

        // the ball's centre `r - d` from the bulging wall's axis, `r + d` from the hollow one's
        let cv = d / k;
        let cu = a - ((r - d) * (r - d) - (cv - a) * (cv - a)).sqrt();
        let feet = [r / (r - d), r / (r + d)].map(|by| a + (cu - a) * by);
        let ball = |u: f64| cv - (d * d - (u - cu) * (u - cu)).max(0.0).sqrt();
        let want = truth(feet, &ball);
        let took = got(Size::Radius(mm(d)), Section::Circle, d);
        assert!((took - want).abs() < 1e-7, "round {d}: {took}, not {want}");
    }
}
