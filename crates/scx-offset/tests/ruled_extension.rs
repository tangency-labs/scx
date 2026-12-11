// Written for solidcorex. Apache-2.0.
//! A NURBS wall's offset continued past a convex corner of a hole along its end tangents
//! (row PF2409): the executive extends every face's surface ruled (the pin's
//! `get_create_extended_surface`, `extended_by_margin` with `Continuity::Ruled`), so where
//! a hole grows and its walls' offsets part at a corner, the cubic wall's offset runs on
//! along its end tangent to the neighbouring wall's offset. The truth is that closed form:
//! the hole grown by `t`, its cubic's parallel curve continued along its end tangents to the
//! walls `x = 10 - t` and `x = 20 + t`.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, offset_faces, shell};
use scx_planar::{Region, Segment};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn class(b: &Brep) -> Class {
    with_cx(|cx| scx_check::check(b, cx, Scope::Import))
        .unwrap()
        .class
}

/// The hole's cubic, from (20, 10) over (18, 14) and (12, 14) to (10, 10).
const CUBIC: [[f64; 2]; 4] = [[20.0, 10.0], [18.0, 14.0], [12.0, 14.0], [10.0, 10.0]];

/// A block 30 x 20 x 10 less a hole through it on the profile (10, 7), (20, 7), (20, 10),
/// the cubic, (10, 10).
fn holed_block() -> Brep {
    let p = |q: [f64; 2]| Point2::new(q[0], q[1]);
    let line = |a: [f64; 2], b: [f64; 2]| Segment::line(p(a), p(b));
    let doc = Document::default();
    let outer = vec![
        line([0.0, 0.0], [30.0, 0.0]),
        line([30.0, 0.0], [30.0, 20.0]),
        line([30.0, 20.0], [0.0, 20.0]),
        line([0.0, 20.0], [0.0, 0.0]),
    ];
    let hole = vec![
        line([10.0, 7.0], [20.0, 7.0]),
        line([20.0, 7.0], [20.0, 10.0]),
        Segment::Cubic {
            start: p(CUBIC[0]),
            c1: p(CUBIC[1]),
            c2: p(CUBIC[2]),
            end: p(CUBIC[3]),
        },
        line([10.0, 10.0], [10.0, 7.0]),
    ];
    let region = Region::new(outer, vec![hole], doc.resolution()).unwrap();
    let frame = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    with_cx(|cx| scx_make::extrude(&region, &frame, scx_make::Span::new(mm(0.0), mm(10.0)), cx))
        .unwrap()
        .body
}

/// The cubic's point and derivative at `s`.
fn cubic(s: f64) -> ([f64; 2], [f64; 2]) {
    let [a, b, c, d] = CUBIC;
    let r = 1.0 - s;
    let w = [r * r * r, 3.0 * r * r * s, 3.0 * r * s * s, s * s * s];
    let dw = [
        -3.0 * r * r,
        3.0 * r * r - 6.0 * r * s,
        6.0 * r * s - 3.0 * s * s,
        3.0 * s * s,
    ];
    let mix = |w: [f64; 4]| {
        [
            w[0] * a[0] + w[1] * b[0] + w[2] * c[0] + w[3] * d[0],
            w[0] * a[1] + w[1] * b[1] + w[2] * c[1] + w[3] * d[1],
        ]
    };
    (mix(w), mix(dw))
}

/// The area of the hole grown by `t` (closed form but for the parallel curve's quadrature):
/// its walls moved out by `t`, its cubic's parallel curve at `t` above it continued along
/// its end tangents to the side walls `x = 20 + t` and `x = 10 - t`. Green's theorem, the
/// parallel curve by composite Simpson's rule over the cubic's parameter (its integrand is
/// a polynomial over a square root, smooth here: the curve has no cusp, its radius of
/// curvature is everywhere above `t` on the outside).
fn grown_hole_area(t: f64) -> f64 {
    hole_area(t, t)
}

/// The area of the hole with its three flat walls moved out by `walls` and its cubic by
/// `curve` (its parallel curve at `curve`), the cubic's ends continued along their tangents
/// to the side walls (as [`grown_hole_area`]).
fn hole_area(walls: f64, curve: f64) -> f64 {
    let t = curve;
    // The parallel curve q = p + t n, n the outward normal (the hole runs counterclockwise,
    // so outward is the tangent turned clockwise).
    let q = |s: f64| {
        let (p, d) = cubic(s);
        let l = (d[0] * d[0] + d[1] * d[1]).sqrt();
        let (tx, ty) = (d[0] / l, d[1] / l);
        ([p[0] + t * ty, p[1] - t * tx], [tx, ty])
    };
    // Its derivative: p' + t n', with n' = -(kappa |p'|) T turned: for q = p + t n,
    // q' = |p'| (1 - t kappa_signed) T; read numerically from the closed form instead.
    let dq = |s: f64| {
        let (_, d) = cubic(s);
        let l2 = d[0] * d[0] + d[1] * d[1];
        let l = l2.sqrt();
        // second derivative of the cubic
        let [a, b, c, e] = CUBIC;
        let r = 1.0 - s;
        let w2 = [6.0 * r, -12.0 * r + 6.0 * s, 6.0 * r - 12.0 * s, 6.0 * s];
        let dd = [
            w2[0] * a[0] + w2[1] * b[0] + w2[2] * c[0] + w2[3] * e[0],
            w2[0] * a[1] + w2[1] * b[1] + w2[2] * c[1] + w2[3] * e[1],
        ];
        // n = (ty, -tx) with T = d / l; dT/ds = (dd - T (T . dd)) / l
        let tdd = (d[0] * dd[0] + d[1] * dd[1]) / l;
        let dt = [(dd[0] - d[0] / l * tdd) / l, (dd[1] - d[1] / l * tdd) / l];
        [d[0] + t * dt[1], d[1] - t * dt[0]]
    };
    // Green: area = 1/2 closed integral of (x dy - y dx), counterclockwise.
    let cross = |a: [f64; 2], b: [f64; 2]| 0.5 * (a[0] * b[1] - a[1] * b[0]);
    let seg = |a: [f64; 2], b: [f64; 2]| cross(a, b);
    let n = 4000;
    let h = 1.0 / f64::from(n);
    let mut curve = 0.0;
    for i in 0..=n {
        let s = f64::from(i) * h;
        let w = if i == 0 || i == n {
            1.0
        } else if i % 2 == 1 {
            4.0
        } else {
            2.0
        };
        curve += w * cross(q(s).0, dq(s));
    }
    curve *= h / 3.0;
    // The ends continued along the tangents to the walls.
    let (q0, t0) = q(0.0);
    let (q1, t1) = q(1.0);
    let right = 20.0 + walls;
    let left = 10.0 - walls;
    // back along -T0 from q0 to x = right; on along T1 from q1 to x = left
    let r = [right, q0[1] + (right - q0[0]) / t0[0] * t0[1]];
    let l = [left, q1[1] + (left - q1[0]) / t1[0] * t1[1]];
    let (bl, br) = ([left, 7.0 - walls], [right, 7.0 - walls]);
    seg(bl, br) + seg(br, r) + seg(r, q0) + curve + seg(q1, l) + seg(l, bl)
}

#[test]
fn the_grown_hole_s_closed_form_holds_the_pin_s_answers() {
    // The pin (ba1011fe0d) builds the closed shell's cavity 2498.3771 / 1761.0125 / 669.2611
    // at t 1.5 / 2 / 3: the block's offset less the grown hole through it.
    for (t, pin) in [(1.5, 2498.3771), (2.0, 1761.0125), (3.0, 669.2611)] {
        let cavity = (30.0 - 2.0 * t) * (20.0 - 2.0 * t) * (10.0 - 2.0 * t)
            - grown_hole_area(t) * (10.0 - 2.0 * t);
        assert!((cavity - pin).abs() < 1e-4, "{t}: {cavity} vs {pin}");
    }
}

#[test]
fn a_cubic_wall_s_offset_runs_on_along_its_end_tangents_in_a_closed_shell() {
    let b = holed_block();
    let outer = 6000.0 - 10.0 * grown_hole_area(0.0);
    assert!((vol(&b) - outer).abs() <= 1e-9 * outer);
    for t in [1.5, 2.0, 3.0] {
        let made = with_cx(|cx| shell(&b, &[], mm(-t), Join::Extend, cx))
            .unwrap_or_else(|e| panic!("{t}: {e:?}"));
        let cavity = (30.0 - 2.0 * t) * (20.0 - 2.0 * t) * (10.0 - 2.0 * t)
            - grown_hole_area(t) * (10.0 - 2.0 * t);
        let got = outer - vol(&made.body);
        // The cubic's offset is a certified net within the body's approximation aim of the
        // exact offset, over a wall at most 20 long (the hole's width and its rise, twice)
        // and `10 - 2t` high: the cavity may move by that much (the mass's own accuracy is
        // far below it).
        let bar = b.resolution().approx().mm() * 20.0 * (10.0 - 2.0 * t);
        assert!(
            (got - cavity).abs() <= bar,
            "{t}: {got} vs {cavity} ({:e})",
            (got - cavity) / cavity
        );
        assert_eq!(class(&made.body), Class::Solid);
    }
}

#[test]
fn a_cubic_wall_s_offset_runs_on_along_its_end_tangents_when_every_face_moves() {
    let b = holed_block();
    let t = 2.0;
    let asks: Vec<(FaceId, Length)> = b.faces().map(|f| (f.id(), mm(-t))).collect();
    let made = with_cx(|cx| offset_faces(&b, &asks, Join::Extend, cx)).unwrap();
    let want = (30.0 - 2.0 * t) * (20.0 - 2.0 * t) * (10.0 - 2.0 * t)
        - grown_hole_area(t) * (10.0 - 2.0 * t);
    let got = vol(&made.body);
    assert!(
        (got - want).abs() <= 1e-9 * want,
        "{got} vs {want} ({:e})",
        (got - want) / want
    );
    assert_eq!(class(&made.body), Class::Solid);
}

/// The holed block with every edge rounded by 1 (row PF2410): the pin (ba1011fe0d) builds it,
/// 24 edges rounded, 5425.8630851739, and its shell inward by 2 a cavity of 1784.6930194884.
#[test]
#[ignore = "PF2410: scx-blend refuses Plan(Trace ContinuesTangentially)"]
fn the_holed_block_rounded_all_round_builds_and_shells() {
    use scx_blend::{BlendAsk, Size, blend};
    use scx_surface::blend::Section;
    let b = holed_block();
    assert_eq!(b.edges().len(), 24);
    let ask = BlendAsk {
        edges: b.edges().map(scx_brep::Edge::id).collect(),
        size: Size::Radius(mm(1.0)),
        section: Section::Circle,
    };
    let round = with_cx(|cx| blend(&b, &[ask], cx))
        .unwrap_or_else(|e| panic!("{e:?}"))
        .done
        .body;
    let v = vol(&round);
    assert!((v - 5_425.863_085_173_9).abs() <= 1e-8 * v, "{v}");
    assert_eq!(class(&round), Class::Solid);
    let made = with_cx(|cx| shell(&round, &[], mm(-2.0), Join::Extend, cx))
        .unwrap_or_else(|e| panic!("{e:?}"));
    let cavity = v - vol(&made.body);
    assert!(
        (cavity - 1_784.693_019_488_4).abs() <= 1e-8 * cavity,
        "{cavity}"
    );
}
