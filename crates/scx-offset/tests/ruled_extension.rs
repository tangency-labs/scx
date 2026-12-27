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

/// The turned wall's profile, distance from the axis and height: from the foot (10, 0) to the
/// top (8, 20).
const TURNED: [[f64; 2]; 4] = [[10.0, 0.0], [13.0, 7.0], [6.0, 14.0], [8.0, 20.0]];

/// A turned wall's profile moved out by `d`, and its derivative by the profile's parameter, at
/// `s` (past 0 and 1 the same cubic's, continued).
fn turned(s: f64, d: f64) -> ([f64; 2], [f64; 2]) {
    let [a, b, c, e] = TURNED;
    let r = 1.0 - s;
    let mix = |w: [f64; 4]| [0, 1].map(|k| w[0] * a[k] + w[1] * b[k] + w[2] * c[k] + w[3] * e[k]);
    let p = mix([r * r * r, 3.0 * r * r * s, 3.0 * r * s * s, s * s * s]);
    let v = mix([
        -3.0 * r * r,
        3.0 * r * r - 6.0 * r * s,
        6.0 * r * s - 3.0 * s * s,
        3.0 * s * s,
    ]);
    let w = mix([6.0 * r, 6.0 * s - 12.0 * r, 6.0 * r - 12.0 * s, 6.0 * s]);
    let l = scx_num::fmath::hypot(v[0], v[1]);
    // the outward normal is (v1, -v0) / l, and it turns with the curvature
    let k = 1.0 + d * (v[0] * w[1] - v[1] * w[0]) / (l * l * l);
    (
        [p[0] + d * v[1] / l, p[1] - d * v[0] / l],
        [k * v[0], k * v[1]],
    )
}

/// The volume inside the turned wall moved out by `d`, between the heights `low` and `high`: the
/// wall trimmed there where it passes them, and where it stops short going on straight along
/// its end tangent (`straight`, a cone's band) or as the same cubic's offset.
fn turned_volume(d: f64, [low, high]: [f64; 2], straight: bool) -> f64 {
    let mut total = 0.0;
    let mut ends = [0.0, 1.0];
    for (end, z, short) in [
        (0, low, turned(0.0, d).0[1] > low),
        (1, high, turned(1.0, d).0[1] < high),
    ] {
        let (p, v) = turned(ends[end], d);
        if short && straight {
            let r = p[0] + (z - p[1]) / v[1] * v[0];
            total += (z - p[1]).abs() * (r * r + r * p[0] + p[0] * p[0]) / 3.0;
        } else {
            for _ in 0..60 {
                let (p, v) = turned(ends[end], d);
                ends[end] -= (p[1] - z) / v[1];
            }
        }
    }
    let n = 4000;
    let h = (ends[1] - ends[0]) / f64::from(n);
    let mut curve = 0.0;
    for i in 0..=n {
        let (p, v) = turned(ends[0] + f64::from(i) * h, d);
        let w = match i {
            0 => 1.0,
            i if i == n => 1.0,
            i if i % 2 == 1 => 4.0,
            _ => 2.0,
        };
        curve += w * p[0] * p[0] * v[1];
    }
    core::f64::consts::PI * (total + curve * h / 3.0)
}

/// The profile turned a whole turn about its axis, z.
fn turned_body() -> Brep {
    let p = |q: [f64; 2]| Point2::new(q[0], q[1]);
    let doc = Document::default();
    let profile = vec![
        Segment::line(p([0.0, 0.0]), p(TURNED[0])),
        Segment::Cubic {
            start: p(TURNED[0]),
            c1: p(TURNED[1]),
            c2: p(TURNED[2]),
            end: p(TURNED[3]),
        },
        Segment::line(p(TURNED[3]), p([0.0, 20.0])),
        Segment::line(p([0.0, 20.0]), p([0.0, 0.0])),
    ];
    let region = Region::new(profile, vec![], doc.resolution()).unwrap();
    // the profile's height is the axis
    let frame = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    with_cx(|cx| scx_make::revolve(&region, &frame, scx_make::Turn::Full, cx))
        .unwrap()
        .body
}

/// Row PF9013: a turned wall follows the rule of every other spline wall. Grown outward with its
/// two caps, its offset stops short of both moved caps and goes on straight along its end
/// tangents. The same cubic going on is told apart from it by far more than the bar.
#[test]
fn a_turned_wall_s_offset_runs_on_along_its_end_tangents_where_its_caps_move_too() {
    let b = turned_body();
    let inner = turned_volume(0.0, [0.0, 20.0], true);
    assert!((vol(&b) - inner).abs() <= 1e-9 * inner);
    for t in [0.3, 1.0, 2.0] {
        let made = with_cx(|cx| shell(&b, &[], mm(t), Join::Extend, cx))
            .unwrap_or_else(|e| panic!("{t}: {e:?}"));
        let grown = |straight| turned_volume(t, [-t, 20.0 + t], straight);
        let got = vol(&made.body) + inner;
        // the offset profile within the body's approximation aim, over the wall's area
        let bar = b.resolution().approx().mm() * 2.0 * core::f64::consts::PI * 14.0 * 26.0;
        assert!(
            (got - grown(true)).abs() <= bar,
            "{t}: {got} vs {}",
            grown(true)
        );
        if t >= 1.0 {
            assert!((grown(true) - grown(false)).abs() > 3.0 * bar, "{t}");
        }
        assert_eq!(class(&made.body), Class::Solid);
    }
}

/// Row PF9013: past an opening the wall goes on as the same curve (Brett, D84: straight only
/// where the neighbour moves too). The foot is open and the wall moves in, short of its plane.
#[test]
fn a_turned_wall_s_offset_goes_on_as_itself_to_an_open_foot() {
    let b = turned_body();
    let foot = b
        .faces()
        .find(|f| f.uses().all(|u| u.edge().start().point().z.abs() < 1e-9))
        .unwrap()
        .id();
    let whole = turned_volume(0.0, [0.0, 20.0], true);
    for t in [1.0, 2.0] {
        let made = with_cx(|cx| shell(&b, &[foot], mm(-t), Join::Extend, cx))
            .unwrap_or_else(|e| panic!("{t}: {e:?}"));
        let cavity = |straight| turned_volume(-t, [0.0, 20.0 - t], straight);
        let got = whole - vol(&made.body);
        let bar = b.resolution().approx().mm() * 2.0 * core::f64::consts::PI * 12.0 * 21.0;
        assert!(
            (got - cavity(false)).abs() <= bar,
            "{t}: {got} vs {} ({} straight)",
            cavity(false),
            cavity(true)
        );
        assert_eq!(class(&made.body), Class::Solid);
    }
}

/// The turned body with a cone of height 5 under its foot in place of the flat cap, the cone's
/// line turned by `bend` from the wall's own tangent there, towards the axis: a neighbour that
/// all but goes on where the wall ends. The body, and the cone line's direction downwards.
fn turned_on_a_cone(bend: f64) -> (Brep, [f64; 2]) {
    let p = |q: [f64; 2]| Point2::new(q[0], q[1]);
    let (_, v) = turned(0.0, 0.0);
    let l = scx_num::fmath::hypot(v[0], v[1]);
    let (c, s) = (scx_num::fmath::cos(bend), scx_num::fmath::sin(bend));
    // downwards along the wall, turned clockwise: towards the axis
    let down = [(-v[0] * c - v[1] * s) / l, (-v[1] * c + v[0] * s) / l];
    let toe = [TURNED[0][0] + 5.0 * down[0] / -down[1], -5.0];
    let doc = Document::default();
    let profile = vec![
        Segment::line(p([0.0, -5.0]), p(toe)),
        Segment::line(p(toe), p(TURNED[0])),
        Segment::Cubic {
            start: p(TURNED[0]),
            c1: p(TURNED[1]),
            c2: p(TURNED[2]),
            end: p(TURNED[3]),
        },
        Segment::line(p(TURNED[3]), p([0.0, 20.0])),
        Segment::line(p([0.0, 20.0]), p([0.0, -5.0])),
    ];
    let region = Region::new(profile, vec![], doc.resolution()).unwrap();
    let frame = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let body = with_cx(|cx| scx_make::revolve(&region, &frame, scx_make::Turn::Full, cx))
        .unwrap()
        .body;
    (body, down)
}

/// Row PF9013: a neighbour nearly in line with the wall still parts from it by more than the
/// zone when both move out (0.02 at a hundredth of a radian, 0.4 at a fifth): the wall goes on
/// straight to it, and nothing is left between.
#[test]
fn a_turned_wall_meets_a_neighbour_nearly_in_line_with_it() {
    let t = 2.0;
    for bend in [0.01, 0.2] {
        let (b, down) = turned_on_a_cone(bend);
        let made = with_cx(|cx| shell(&b, &[], mm(t), Join::Extend, cx))
            .unwrap_or_else(|e| panic!("{bend}: {e:?}"));
        // the cone's line moved out by `t`, and the wall's end going on along its tangent to it
        let on = [TURNED[0][0] - t * down[1], TURNED[0][1] + t * down[0]];
        let (end, v) = turned(0.0, t);
        let across = v[0] * down[1] - v[1] * down[0];
        let k = ((on[0] - end[0]) * down[1] - (on[1] - end[1]) * down[0]) / across;
        let meet = [end[0] + k * v[0], end[1] + k * v[1]];
        assert!(meet[1] < end[1] - 1e-3, "{bend}: the offsets part");
        let floor = -5.0 - t;
        let r = meet[0] + (floor - meet[1]) / down[1] * down[0];
        let cone =
            core::f64::consts::PI * (meet[1] - floor) * (r * r + r * meet[0] + meet[0] * meet[0])
                / 3.0;
        let grown = turned_volume(t, [meet[1], 20.0 + t], true) + cone;
        let got = vol(&made.body) + vol(&b);
        let bar = b.resolution().approx().mm() * 2.0 * core::f64::consts::PI * 14.0 * 31.0;
        assert!((got - grown).abs() <= bar, "{bend}: {got} vs {grown}");
        assert_eq!(class(&made.body), Class::Solid);
        let found = with_cx(|cx| scx_check::check(&made.body, cx, Scope::Full)).unwrap();
        assert!(found.is_clean(), "{bend}: {:?}", found.list);
    }
}
