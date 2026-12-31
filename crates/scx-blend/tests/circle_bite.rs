// Written for solidcorex. Apache-2.0.
//! Row `PF4981` (a SolidCraft user's part, `circle_bite`): a disc `r 50`, 20 high, with a
//! bite `r 10` cut through it about `(49.470973.., -7.254157..)`, a point on the disc's rim;
//! its top rim's big arc, from one corner of the bite to the other, rounded `r 22`. The round is
//! taller than the wall, so it keeps the wall's bottom edge (the default
//! [`EdgeOverflow::KeepEdges`](scx_blend::EdgeOverflow)): in `(rho, z)` the ball is tangent to
//! the top and passes through the bottom rim `(50, 0)`, its centre `(rc, -2)` with
//! `rc = 50 - sqrt 480`. The round is reached in front of the bite too (the bite reaches in to
//! `rho = 40`, the round to `rc`), so it is the round continued until it meets itself, cut by
//! the bite's wall: the top is the whole disc `rho <= rc`, the outer wall is gone, and the bite
//! cuts a hole through the torus band. The pin refuses the part (status 1001, beyond the pin
//! for this case by the owner's ask).
//!
//! The volume is derived here, not read from scx: over the plan, the height is `20` inside
//! `rc` and the ball's arc `-2 + sqrt(484 - (rho - rc)²)` out to 50, less the bite. The disc's
//! part is in closed form; the bite's, `∫ 2 theta(rho) rho h(rho)` over `rho` in `[40, 50]`
//! with `theta` the bite's half-angle at `rho`, is a one-dimensional tanh-sinh quadrature,
//! checked on the bite's plain area against the two-circle lens in closed form.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic,
    clippy::float_cmp
)]

use core::f64::consts::PI;

use scx_blend::{
    BlendAsk, BlendOptions, EdgeOverflow, InsertError, MadeBlend, Size, blend, blend_with,
};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::op::{NotHonoured, WarningKind};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;

/// The bite's centre, as the user's sketch places it (on the disc's rim).
const BITE: [f64; 2] = [49.470_973_348_499_89, -7.254_157_149_663_473];

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    f(&mut PlainCx::new().cx(&Document::default()))
}

fn upright(x: f64, y: f64) -> Frame {
    Frame::new(
        Point3::new(x, y, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn cylinder(x: f64, y: f64, r: f64) -> Brep {
    with_cx(|cx| scx_make::cylinder(&upright(x, y), mm(r), mm(20.0), cx))
        .unwrap()
        .body
}

/// The disc less one bite `r 10` about each of `bites`.
fn part(bites: &[[f64; 2]]) -> Brep {
    part_of(bites, 10.0)
}

/// The disc less one bite of radius `b` about each of `bites`.
fn part_of(bites: &[[f64; 2]], b: f64) -> Brep {
    let mut body = cylinder(0.0, 0.0, 50.0);
    for c in bites {
        let bite = cylinder(c[0], c[1], b);
        body = with_cx(|cx| boolean(&body, &bite, BooleanOp::Subtract, cx))
            .unwrap()
            .body;
    }
    body
}

/// The top rim's arc of the disc's radius through the point at angle `at` (radians).
fn top_arc(body: &Brep, at: f64) -> EdgeId {
    let q = Point3::new(50.0 * fmath::cos(at), 50.0 * fmath::sin(at), 20.0);
    body.edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve {
                curve: scx_curve::Curve::Circle(c),
                ..
            } => {
                (c.radius().mm() - 50.0).abs() < 1e-9
                    && (c.frame().origin().z - 20.0).abs() < 1e-9
                    && on_arc(e, q)
            }
            _ => false,
        })
        .unwrap()
        .id()
}

/// Whether `q` lies on edge `e`'s arc (a sample of a thousand within 0.2 of it).
fn on_arc(e: &scx_brep::Edge<'_>, q: Point3) -> bool {
    let EdgeShape::Curve { curve, interval } = e.shape() else {
        return false;
    };
    (0..=1000).any(|k| {
        let t = interval.min() + interval.length() * f64::from(k) / 1000.0;
        (curve.point(t) - q).length() < 0.2
    })
}

fn rounded(body: &Brep, e: EdgeId, r: f64) -> Result<Brep, InsertError> {
    let asks = [BlendAsk {
        edges: vec![e],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }];
    with_cx(|cx| blend(body, &asks, cx)).map(|d| d.done.body)
}

/// [`rounded`] under the overflow law `law`.
fn blended(body: &Brep, e: EdgeId, r: f64, law: EdgeOverflow) -> Result<Brep, InsertError> {
    let asks = [BlendAsk {
        edges: vec![e],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }];
    let opts = BlendOptions {
        edge_overflow: law,
        ..BlendOptions::default()
    };
    with_cx(|cx| blend_with(body, &asks, &opts, cx)).map(|d| d.done.body)
}

/// [`rounded`] rolling past the wall's bottom rim ([`EdgeOverflow::RollPast`]).
fn rolled_past(body: &Brep, e: EdgeId, r: f64) -> Result<Brep, InsertError> {
    let asks = [BlendAsk {
        edges: vec![e],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }];
    let opts = BlendOptions {
        edge_overflow: EdgeOverflow::RollPast,
        ..BlendOptions::default()
    };
    with_cx(|cx| blend_with(body, &asks, &opts, cx)).map(|d| d.done.body)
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

/// `∫ g` over `[a, b]` by tanh-sinh quadrature, halving the step until two agree to 1e-14.
fn tanh_sinh(g: impl Fn(f64) -> f64, a: f64, b: f64) -> f64 {
    let (c, m) = ((a + b) / 2.0, (b - a) / 2.0);
    let sum = |h: f64| {
        let mut s = 0.0;
        for k in 0..100_000 {
            let t = f64::from(k) * h;
            let u = PI / 2.0 * fmath::sinh(t);
            let w = PI / 2.0 * fmath::cosh(t) / (fmath::cosh(u) * fmath::cosh(u));
            let x = fmath::tanh(u);
            if w < 1e-300 || 1.0 - x.abs() < 1e-17 {
                break;
            }
            s += w * g(c + m * x);
            if k > 0 {
                s += w * g(c - m * x);
            }
        }
        s * h * m
    };
    let (mut h, mut last) = (1.0, f64::NAN);
    for _ in 0..12 {
        let v = sum(h);
        if (v - last).abs() <= 1e-14 * v.abs() {
            return v;
        }
        last = v;
        h /= 2.0;
    }
    last
}

/// The bite's half-angle seen from the axis at radius `rho`.
fn theta(rho: f64, d: f64) -> f64 {
    theta_of(rho, d, 10.0)
}

/// The half-angle of a bite of radius `b` about a centre `d` from the axis, seen from the axis
/// at radius `rho`.
fn theta_of(rho: f64, d: f64, b: f64) -> f64 {
    fmath::acos(((rho * rho + d * d - b * b) / (2.0 * d * rho)).clamp(-1.0, 1.0))
}

/// `2 pi ∫ rho h` over the disc where `h` is `20` inside `rc` and the ball's arc
/// `zc + sqrt(r² - (rho - rc)²)` for `u` past it:
/// `20 rc²/2 + ∫_0^u (w + rc)(zc + sqrt(r² - w²)) dw`.
fn disc_part(rc: f64, zc: f64, r: f64, u: f64) -> f64 {
    let q = (u * (r * r - u * u).sqrt() + r * r * fmath::asin(u / r)) / 2.0;
    let s = (r * r - u * u).sqrt();
    2.0 * PI
        * (10.0 * rc * rc + zc * (u * u / 2.0 + rc * u) + (r * r * r - s * s * s) / 3.0 + rc * q)
}

/// The part's volume after the round `r` keeping the bottom rim (module docs), derived
/// independently of scx.
fn truth(r: f64) -> f64 {
    let d = fmath::hypot(BITE[0], BITE[1]);
    let zc = 20.0 - r;
    let u = (r * r - zc * zc).sqrt();
    let rc = 50.0 - u;
    let h = |rho: f64| {
        if rho <= rc {
            20.0
        } else {
            zc + (r * r - (rho - rc) * (rho - rc)).max(0.0).sqrt()
        }
    };
    let disc = disc_part(rc, zc, r, u);
    let bite = tanh_sinh(
        |x| 2.0 * theta(x, d) * x * h(x),
        d - 10.0,
        50.0_f64.min(d + 10.0),
    );
    disc - bite
}

/// The quadrature on the bite's plain area, against the lens of the two circles.
#[test]
fn the_quadrature_reads_the_bite_s_lens() {
    let d = fmath::hypot(BITE[0], BITE[1]);
    let got = tanh_sinh(|x| 2.0 * theta(x, d) * x, d - 10.0, 50.0_f64.min(d + 10.0));
    let (r1, r2) = (50.0_f64, 10.0_f64);
    let a1 = fmath::acos((d * d + r1 * r1 - r2 * r2) / (2.0 * d * r1));
    let a2 = fmath::acos((d * d + r2 * r2 - r1 * r1) / (2.0 * d * r2));
    let k = ((-d + r1 + r2) * (d + r1 - r2) * (d - r1 + r2) * (d + r1 + r2)).sqrt();
    let lens = r1 * r1 * a1 + r2 * r2 * a2 - k / 2.0;
    assert!((got - lens).abs() <= 1e-11 * lens, "{got} != {lens}");
}

#[test]
fn the_user_s_bite_rounded_past_its_wall_keeps_the_bottom_rim() {
    let body = part(&[BITE]);
    let e = top_arc(&body, PI);
    let out = rounded(&body, e, 22.0).unwrap();
    let report = with_cx(|cx| scx_check::check(&out, cx, Scope::Full)).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    assert!(
        report.list.is_empty() && report.undecided.is_empty(),
        "{report:?}"
    );
    let want = truth(22.0);
    assert!((want - 126_673.163_685_949).abs() <= 1e-6, "{want}");
    let v = vol(&out);
    assert!((v - want).abs() <= 1e-9 * want, "{v} != {want}");
    // the top, the round, the bite's wall and the bottom
    assert_eq!(out.faces().count(), 4);
    let rc = 50.0 - 480.0_f64.sqrt();
    let torus = out
        .faces()
        .find_map(|f| match f.surface() {
            Surface::Torus(t) => Some(*t),
            _ => None,
        })
        .unwrap();
    assert!((torus.major().mm() - rc).abs() <= 1e-9);
    assert!((torus.minor().mm() - 22.0).abs() <= 1e-9);
}

/// Every round from just past the wall's height up to the last one whose torus stays clear of
/// the axis keeps the bottom rim, at the derived volume.
#[test]
fn rounds_past_the_wall_keep_the_bottom_rim_at_the_derived_volume() {
    let body = part(&[BITE]);
    let e = top_arc(&body, PI);
    for r in [20.5, 24.0] {
        let out = rounded(&body, e, r).unwrap();
        let class = with_cx(|cx| scx_check::check(&out, cx, Scope::Full).unwrap().class);
        assert_eq!(class, Class::Solid, "r {r}");
        let (v, want) = (vol(&out), truth(r));
        assert!((v - want).abs() <= 1e-9 * want, "r {r}: {v} != {want}");
    }
}

/// With a second bite on the far side, the arc's ends are on two faces: its region is not
/// turned whole (it would take the other arc's material), so the round is left to the routed
/// path, which refuses it as before.
#[test]
fn an_arc_between_two_bites_is_not_turned_whole() {
    let body = part(&[BITE, [-50.0, 0.0]]);
    let e = top_arc(&body, PI / 2.0);
    assert!(rounded(&body, e, 22.0).is_err());
}

/// Row `PF4988` (the pin's parity): a cylinder `r 25`, `z 0..19`, its top rim rounded `r 20`
/// rolled past ([`EdgeOverflow::RollPast`]). The ball, tangent to the top and to the wall
/// continued, has its centre at `rho 5`, `z -1`: past the wall (it reaches
/// `rho 5 + sqrt(399) < 25` at the bottom) and nearer the axis than its radius, so the round is
/// a spindle torus's apple band from the top disc `r 5` down to the bottom, the wall gone. With
/// `u = z + 1` the section's radius is `5 + sqrt(400 - u^2)`, so the volume is
/// `pi [25 u + 10 (u/2 sqrt(400 - u^2) + 200 asin(u/20)) + 400 u - u^3/3]` from `u 1` to `20`
/// (the pin's 26233.375233737712: 3 faces; the pin builds this body under `keep_edges` too,
/// docs/12 `pin-keep-edges-spindle-rolls-past`).
///
/// Kept (row `PF6105`, [`EdgeOverflow::KeepEdges`], the default) the ball is tangent to the top
/// and passes through the bottom rim: its centre at `rho k = 25 - sqrt(399)`, `z -1`, still a
/// spindle, the region it takes (`rho k` out to the rim) clear of the axis; the section's
/// radius `k + sqrt(400 - u^2)` integrates to
/// `pi [k^2 u + k (u sqrt(400 - u^2) + 400 asin(u/20)) + 400 u - u^3/3]` over the same `u`.
#[test]
fn a_rim_rounded_past_the_wall_and_the_axis_runs_onto_the_bottom() {
    let body = with_cx(|cx| scx_make::cylinder(&upright(0.0, 0.0), mm(25.0), mm(19.0), cx))
        .unwrap()
        .body;
    let e = body
        .edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve {
                curve: scx_curve::Curve::Circle(c),
                ..
            } => (c.frame().origin().z - 19.0).abs() < 1e-9,
            _ => false,
        })
        .unwrap()
        .id();
    let kept = 25.0 - 399f64.sqrt();
    for (law, k) in [
        (EdgeOverflow::RollPast, 5.0),
        (EdgeOverflow::KeepEdges, kept),
    ] {
        let out = blended(&body, e, 20.0, law).unwrap();
        let report = with_cx(|cx| scx_check::check(&out, cx, Scope::Full)).unwrap();
        assert_eq!(report.class, Class::Solid, "{law:?} {report:?}");
        assert!(
            report.list.is_empty() && report.undecided.is_empty(),
            "{law:?} {report:?}"
        );
        let f = |u: f64| {
            let s = (400.0 - u * u).sqrt();
            k * k * u + k * (u * s + 400.0 * fmath::asin(u / 20.0)) + 400.0 * u - u * u * u / 3.0
        };
        let want = PI * (f(20.0) - f(1.0));
        if law == EdgeOverflow::RollPast {
            assert!((want - 26_233.375_233_737_712).abs() <= 1e-6, "{want}");
        }
        let v = vol(&out);
        assert!((v - want).abs() <= 1e-9 * want, "{law:?}: {v} != {want}");
        // the top disc, the round and the bottom
        assert_eq!(out.faces().count(), 3, "{law:?}");
    }
}

/// Row `PF5931`: the part's volume after the round `r` rolled past the wall's bottom rim, with
/// one bite of radius `b` about a centre `d` from the axis, derived independently of scx. In
/// `(rho, z)` the ball is tangent to the top and to the wall continued, its centre
/// `(50 - r, 20 - r)`; the height is `20` inside `rc = 50 - r`, the ball's arc out to where it
/// meets the bottom at `rc + sqrt(r² - zc²)`, and nothing past it. The bite is upright, so the
/// round and the bite commute: the rounded disc less the bite (the peer's `expect/disc.py`).
fn rolled_truth(r: f64, b: f64, d: f64) -> f64 {
    let (rc, zc) = (50.0 - r, 20.0 - r);
    let u = (r * r - zc * zc).sqrt();
    let h = |rho: f64| {
        if rho <= rc {
            20.0
        } else {
            (zc + (r * r - (rho - rc) * (rho - rc)).max(0.0).sqrt()).max(0.0)
        }
    };
    let (lo, hi) = (d - b, 50.0_f64.min(d + b));
    // the bite's part, split where `h` bends (at `rc` and where the arc meets the bottom)
    let mut cuts = vec![lo, hi];
    cuts.extend([rc, rc + u].into_iter().filter(|x| *x > lo && *x < hi));
    cuts.sort_by(f64::total_cmp);
    let bite: f64 = cuts
        .windows(2)
        .map(|w| tanh_sinh(|x| 2.0 * theta_of(x, d, b) * x * h(x), w[0], w[1]))
        .sum();
    disc_part(rc, zc, r, u) - bite
}

/// The round `r` on the big arc of a disc bitten by `b` about `at`, rolled past: Full clean, at
/// the derived volume, its faces the top, the torus `(50 - r, r)`, the bite's wall and the
/// bottom (the outer wall gone).
fn rolls_past(at: [f64; 2], b: f64, r: f64) {
    rolls_past_under(at, b, r, EdgeOverflow::RollPast);
}

/// [`rolls_past`] under the overflow law `law`.
fn rolls_past_under(at: [f64; 2], b: f64, r: f64, law: EdgeOverflow) {
    let body = part_of(&[at], b);
    let e = top_arc(&body, PI);
    let out = blended(&body, e, r, law).unwrap_or_else(|x| panic!("{at:?} b {b} r {r}: {x}"));
    let report = with_cx(|cx| scx_check::check(&out, cx, Scope::Full)).unwrap();
    assert_eq!(report.class, Class::Solid, "{at:?} b {b} r {r}: {report:?}");
    assert!(
        report.list.is_empty() && report.undecided.is_empty(),
        "{at:?} b {b} r {r}: {report:?}"
    );
    let (v, want) = (vol(&out), rolled_truth(r, b, fmath::hypot(at[0], at[1])));
    assert!(
        (v - want).abs() <= 1e-9 * want,
        "{at:?} b {b} r {r}: {v} != {want}"
    );
    assert_eq!(out.faces().count(), 4, "{at:?} b {b} r {r}");
    // the round: the torus `(50 - r, r)`, a spindle torus's apple band past `r 25` (row `PF5959`)
    let (major, minor) = out
        .faces()
        .find_map(|f| match f.surface() {
            Surface::Torus(t) => Some((t.major().mm(), t.minor().mm())),
            Surface::Procedural(p) => match p.definition() {
                scx_surface::Definition::Revolution(rev) => rev
                    .spindle()
                    .filter(|v| v.generator_part() == Some(scx_surface::TorusPart::Apple))
                    .map(|v| (v.major().mm(), v.minor().mm())),
                _ => None,
            },
            _ => None,
        })
        .unwrap_or_else(|| panic!("{at:?} b {b} r {r}: no round"));
    assert!(
        (major - (50.0 - r)).abs() <= 1e-9,
        "{at:?} b {b} r {r}: {major}"
    );
    assert!((minor - r).abs() <= 1e-9, "{at:?} b {b} r {r}: {minor}");
}

/// Row `PF5931` (a regression report of `PF4981`, the peer's `A_disc_bite_r22_roll_past`): the
/// user's bite, its arc rounded `r 22` rolled past the wall's bottom rim. The pin builds the
/// bite at `(50, 0)` at 126185.50208300515 (the peer's quadrature 126185.502088) and refuses
/// the user's (status 1001).
#[test]
fn the_user_s_bite_rounded_past_its_wall_rolls_past_the_bottom_rim() {
    let want = rolled_truth(22.0, 10.0, fmath::hypot(BITE[0], BITE[1]));
    assert!((want - 126_185.502_083).abs() <= 1e-5, "{want}");
    rolls_past(BITE, 10.0, 22.0);
}

/// Rolled past from just past the wall's height to the horn torus (`r 25`, the ball's centre
/// circle through the axis) at the user's bite; and `r 22` with the bite where the peer's repro
/// puts it and square to the axes.
#[test]
fn rounds_rolled_past_the_wall_build_at_the_derived_volume() {
    for r in [20.5, 24.0, 25.0] {
        rolls_past(BITE, 10.0, r);
    }
    for at in [
        [49.471_238_414_780_3, -7.252_349_254_411_682],
        [50.0, 0.0],
        [0.0, 50.0],
    ] {
        rolls_past(at, 10.0, 22.0);
    }
}

/// Row `PF5959` (the peer's `A_disc_bite_r30_roll_past` and `A_disc_bite_r30_keep_edges`, the
/// case lab's `disc_rim_overflow` at `r 30`): rolled past, the ball's centre `(20, -10)` is
/// nearer the axis than its radius, so the round is a spindle torus's apple band (its arc from
/// the top at `rho 20` down to the bottom at `20 + sqrt(800)`, off the axis), at the pin's
/// 105557.40933118832 and the peer's quadrature 105557.409335 (`expect/disc.py`, R50 H20 b10
/// r30); also a bite `r 5` (the peer's `b5`). Kept (row `PF6105`, superseding `PF5959`'s
/// roll-past under `KeepEdges` here) the ball through the bottom rim, centre
/// `(50 - sqrt(800), -10)`, sweeps a spindle torus too, but the arc the round uses (from `rho
/// 21.72` out to the rim) stays clear of the axis, so the rim is kept at the keep law's
/// 114144.152095 (the pin rolls past here as well: docs/12
/// `pin-keep-edges-spindle-rolls-past`). And the horn control `r 26`, just past the horn
/// torus, under each law (kept: centre `rho 50 - sqrt(640)`, 24.70 < 26).
#[test]
fn a_round_whose_ball_crosses_the_axis_is_a_spindle_band_under_each_law() {
    let want = rolled_truth(30.0, 10.0, fmath::hypot(BITE[0], BITE[1]));
    assert!((want - 105_557.409_335).abs() <= 1e-5, "{want}");
    rolls_past(BITE, 10.0, 30.0);
    rolls_past(BITE, 5.0, 30.0);
    rolls_past(BITE, 10.0, 26.0);
    assert!(
        (truth(30.0) - 114_144.152_095).abs() <= 1e-5,
        "{}",
        truth(30.0)
    );
    let body = part(&[BITE]);
    let e = top_arc(&body, PI);
    for r in [30.0, 26.0] {
        let out =
            blended(&body, e, r, EdgeOverflow::KeepEdges).unwrap_or_else(|x| panic!("r {r}: {x}"));
        let class = with_cx(|cx| scx_check::check(&out, cx, Scope::Full).unwrap().class);
        assert_eq!(class, Class::Solid, "r {r}");
        let (v, want) = (vol(&out), truth(r));
        assert!((v - want).abs() <= 1e-9 * want, "r {r}: {v} != {want}");
    }
}

/// Row `PF6105` (review 1221zzPB, superseding `PF5959`'s switch of review 1220zzLM):
/// `KeepEdges` either side of `r 25.27864045`, where the kept ball's centre circle
/// `50 - sqrt(40 r - 400)` equals `r` (`r = 70 - sqrt(2000)`, the root of `r^2 - 140 r + 2900`).
/// Below it the kept round is a ring torus, above it a spindle torus's apple band; the arc the
/// round uses stays clear of the axis either way, so the boundary changes only the torus's form:
/// both sides keep the bottom rim (an on-edge round, the circle `r 50` on the bottom kept, no
/// `EdgeRolledPast` warning) at the keep law's volume, which runs on through the boundary (about
/// 120913.35 there; the rolled-past 118009.10 is not taken).
#[test]
fn keep_edges_keeps_the_rim_across_the_spindle_boundary() {
    let switch = 70.0 - 2000.0_f64.sqrt();
    assert!((switch - 25.278_640_45).abs() <= 1e-8, "{switch}");
    let d = fmath::hypot(BITE[0], BITE[1]);
    assert!(
        (truth(switch) - 120_913.35).abs() <= 0.01,
        "{}",
        truth(switch)
    );
    assert!(
        (rolled_truth(switch, 10.0, d) - 118_009.10).abs() <= 0.01,
        "{}",
        rolled_truth(switch, 10.0, d)
    );
    let body = part(&[BITE]);
    let e = top_arc(&body, PI);
    for (r, kept) in [(switch - 0.02, true), (switch + 0.02, true)] {
        let asks = [BlendAsk {
            edges: vec![e],
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        }];
        let opts = BlendOptions {
            edge_overflow: EdgeOverflow::KeepEdges,
            ..BlendOptions::default()
        };
        let got = with_cx(|cx| blend_with(&body, &asks, &opts, cx))
            .unwrap_or_else(|x| panic!("r {r}: {x}"));
        let out = &got.done.body;
        let report = with_cx(|cx| scx_check::check(out, cx, Scope::Full)).unwrap();
        assert_eq!(report.class, Class::Solid, "r {r}: {report:?}");
        assert!(
            report.list.is_empty() && report.undecided.is_empty(),
            "r {r}: {report:?}"
        );
        // the blend kind of every face made
        assert!(!got.made.is_empty(), "r {r}");
        for m in &got.made {
            assert_eq!(
                matches!(m.blend(), MadeBlend::OnEdge(_)),
                kept,
                "r {r}: {:?}",
                m.blend()
            );
            assert_eq!(matches!(m.blend(), MadeBlend::Rolled(_)), !kept, "r {r}");
        }
        // the rim that survives: the bottom's outer circle
        let outer = out
            .edges()
            .filter_map(|x| match x.shape() {
                EdgeShape::Curve {
                    curve: scx_curve::Curve::Circle(c),
                    ..
                } if c.frame().origin().z.abs() <= 1e-9
                    && c.frame().origin().x.abs() <= 1e-9
                    && c.frame().origin().y.abs() <= 1e-9 =>
                {
                    Some(c.radius().mm())
                }
                _ => None,
            })
            .fold(0.0_f64, f64::max);
        let rim = if kept {
            50.0
        } else {
            50.0 - r + (r * r - (20.0 - r) * (20.0 - r)).sqrt()
        };
        assert!((outer - rim).abs() <= 1e-9, "r {r}: {outer} != {rim}");
        let named = got.done.report.warnings.iter().any(|w| {
            w.kind
                == WarningKind::PickNotHonoured {
                    why: NotHonoured::EdgeRolledPast,
                }
        });
        assert_eq!(named, !kept, "r {r}: {:?}", got.done.report.warnings);
        let (v, want) = (
            vol(out),
            if kept {
                truth(r)
            } else {
                rolled_truth(r, 10.0, d)
            },
        );
        assert!((v - want).abs() <= 1e-9 * want, "r {r}: {v} != {want}");
    }
}

/// Bites of other sizes (the peer's `b2`, `b5`, `b20`): the round reaches in front of a small
/// bite and past a big one's inner wall alike.
#[test]
fn rolled_past_rounds_with_other_bites_build() {
    for b in [2.0, 5.0, 20.0] {
        rolls_past(BITE, b, 22.0);
    }
    // the pin's quadrature (`expect/disc.py`, R50 H20 b20 r22)
    let want = rolled_truth(22.0, 20.0, 50.0);
    assert!((want - 119_931.886_581).abs() <= 1e-5, "{want}");
}

/// The plain disc rolled past (its closed rim, the analytic roll): the pin's 127674.8385056998
/// and the peer's quadrature 127674.838511.
#[test]
fn the_plain_disc_rolled_past_matches_the_closed_form() {
    let body = cylinder(0.0, 0.0, 50.0);
    let e = body
        .edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve {
                curve: scx_curve::Curve::Circle(c),
                ..
            } => (c.frame().origin().z - 20.0).abs() < 1e-9,
            _ => false,
        })
        .unwrap()
        .id();
    let out = rolled_past(&body, e, 22.0).unwrap();
    let class = with_cx(|cx| scx_check::check(&out, cx, Scope::Full).unwrap().class);
    assert_eq!(class, Class::Solid);
    let (rc, zc) = (28.0, -2.0);
    let want = disc_part(rc, zc, 22.0, (484.0_f64 - 4.0).sqrt());
    assert!((want - 127_674.838_505_7).abs() <= 1e-5, "{want}");
    let v = vol(&out);
    assert!((v - want).abs() <= 1e-9 * want, "{v} != {want}");
}

/// Rolled past, an arc between two bites still has its ends on two faces: not turned whole.
#[test]
fn an_arc_between_two_bites_is_not_rolled_past_whole() {
    let body = part(&[BITE, [-50.0, 0.0]]);
    let e = top_arc(&body, PI / 2.0);
    assert!(rolled_past(&body, e, 22.0).is_err());
}

/// Review 1220zzIW: the disc with a tab `r 10` joined on (the bite's cylinder added, not taken
/// away), its big top arc rounded `r 22`. The region turned whole would cut the tab clean off
/// (a gap `50 - (28 + sqrt 480)` wide, two solids); the tab is material carried on past the
/// wall, not a cut into it, so the arc is not turned whole under either law, with the tab
/// square to the axes and at the user's bite: it is left to the routed roll, which refuses it
/// by name (the round runs onto the tab's wall, not a plane).
#[test]
fn an_arc_ending_on_an_outward_tab_is_not_turned_whole() {
    for at in [[50.0, 0.0], BITE] {
        let disc = cylinder(0.0, 0.0, 50.0);
        let tab = cylinder(at[0], at[1], 10.0);
        let body = with_cx(|cx| boolean(&disc, &tab, BooleanOp::Union, cx))
            .unwrap()
            .body;
        let e = top_arc(&body, PI);
        for law in [EdgeOverflow::RollPast, EdgeOverflow::KeepEdges] {
            let out = blended(&body, e, 22.0, law);
            assert!(
                matches!(out, Err(InsertError::Unrolled { .. })),
                "{at:?} {law:?}: {:?}",
                out.map(|b| vol(&b))
            );
        }
    }
}

/// The user's bite at `r 20.0200100025`, where the rolled ball passes `Q` by about the zone
/// (review 1220zzIW): each law gives its own body, the rim kept (row PF8630) or rolled past, the
/// round's torus major radius `50 - r`.
#[test]
fn a_round_past_the_rim_by_the_zone_follows_the_law_asked() {
    let r = 20.020_010_002_5;
    rolls_past_under(BITE, 10.0, r, EdgeOverflow::RollPast);
    let body = part(&[BITE]);
    let out = blended(&body, top_arc(&body, PI), r, EdgeOverflow::KeepEdges).unwrap();
    let report = with_cx(|cx| scx_check::check(&out, cx, Scope::Full)).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    assert!(
        report.list.is_empty() && report.undecided.is_empty(),
        "{report:?}"
    );
    let (v, want) = (vol(&out), truth(r));
    assert!((v - want).abs() <= 1e-10 * want, "{v} != {want}");
}

/// The disc with one bite `r 10` at `(50, 0)` and a separate ball of radius `rb` about `at`,
/// its seam's frame `x` along `seam`, sitting wholly inside the bite (review 1220zzJG).
fn disc_and_ball(at: [f64; 3], rb: f64, seam: f64) -> Brep {
    let disc = part(&[[50.0, 0.0]]);
    let frame = Frame::new(
        Point3::new(at[0], at[1], at[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(seam, 0.0, 0.0),
    )
    .unwrap();
    let ball = with_cx(|cx| scx_make::sphere(&frame, mm(rb), cx))
        .unwrap()
        .body;
    with_cx(|cx| boolean(&disc, &ball, BooleanOp::Union, cx))
        .unwrap()
        .body
}

/// A ball of its own solid in the bite, clear of the bite's wall and of the round itself
/// (`sqrt(26² + 12²) > 22 + 5` in the meridian), but inside the region turned whole past the
/// arc (review 1220zzJG: the region took 14.06034375 mm³ of the `R 5` ball, 11.15080310 of the
/// `R 4`, with its seam along `+x`). The round may only take the disc's material, so the arc
/// is not turned whole with a face of another solid in reach: the routed roll refuses, as with
/// the seam along `-x`, under both laws.
#[test]
fn a_ball_of_another_solid_in_the_bite_is_not_cut() {
    for (at, rb) in [([54.0, 0.0, 10.0], 5.0), ([53.0, 0.0, 10.0], 4.0)] {
        for seam in [1.0, -1.0] {
            let body = disc_and_ball(at, rb, seam);
            let e = top_arc(&body, PI);
            for law in [EdgeOverflow::RollPast, EdgeOverflow::KeepEdges] {
                let out = blended(&body, e, 22.0, law);
                assert!(
                    matches!(out, Err(InsertError::Unrolled { .. })),
                    "{at:?} {rb} {seam} {law:?}: {:?}",
                    out.map(|b| vol(&b))
                );
            }
        }
    }
}

/// Asked to roll past the wall by a hair (row PF8630, r 20.007812 on 20) the region goes 0.0200
/// past the wall. A ball of its own solid in the bite, of radius 0.015, that reaches into that
/// strip alone (at 50.03; at 50.04 only its box does) is not cut: the region is not turned there, and the
/// rim's own blend (`past_opening::rim_past_edge`) takes the rolled round off the disc alone. Clear of
/// the strip (50.06) the region is turned. The volume is the rolled one's, with the ball whole.
#[test]
fn a_ball_in_the_strip_past_the_wall_alone_is_not_cut() {
    let (r, rb) = (20.007_812, 0.015);
    for x in [50.03, 50.04, 50.06] {
        let body = disc_and_ball([x, 0.0, 10.0], rb, 1.0);
        let out = blended(&body, top_arc(&body, PI), r, EdgeOverflow::RollPast).unwrap();
        let report = with_cx(|cx| scx_check::check(&out, cx, Scope::Full)).unwrap();
        assert_eq!(report.class, Class::Solid, "{x}: {report:?}");
        let want = rolled_truth(r, 10.0, 50.0) + 4.0 / 3.0 * PI * rb * rb * rb;
        let v = vol(&out);
        // a tenth of the ball's 1.41e-5
        assert!((v - want).abs() < 1.4e-6, "{x}: {v} != {want}");
        let balls = out.faces().filter(
            |f| matches!(f.surface(), Surface::Sphere(s) if (s.radius().mm() - rb).abs() < 1e-12),
        );
        assert_eq!(balls.count(), 1, "{x}");
    }
}

/// So small a round (0.03 on a disc 0.0295 high, 4.2e-6 past the rim) has a strip of 3e-5, too
/// narrow to build: that route is left, and the rim's own blend (`past_opening::rim_past_edge`)
/// takes the round. The volume is [`rolled_truth`]'s integral at this height, worked outside the kernel.
#[test]
fn a_round_whose_strip_is_too_narrow_to_build_is_the_rims_own() {
    let disc = |x: f64, y: f64, r: f64| {
        with_cx(|cx| scx_make::cylinder(&upright(x, y), mm(r), mm(0.0295), cx))
            .unwrap()
            .body
    };
    let (whole, bite) = (disc(0.0, 0.0, 50.0), disc(50.0, 0.0, 10.0));
    let body = with_cx(|cx| boolean(&whole, &bite, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let e = body
        .edges()
        .find(|e| {
            matches!(e.shape(), EdgeShape::Curve { curve: scx_curve::Curve::Circle(c), .. }
                if (c.radius().mm() - 50.0).abs() < 1e-9
                    && (e.start().point().z - 0.0295).abs() < 1e-9)
        })
        .unwrap()
        .id();
    let out = blended(&body, e, 0.03, EdgeOverflow::RollPast).unwrap();
    let report = with_cx(|cx| scx_check::check(&out, cx, Scope::Full)).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    let (v, want) = (vol(&out), 227.198_673_143);
    assert!((v - want).abs() < 1e-8, "{v} != {want}");
}

/// The disc less a concentric blind pocket 5 deep (z 15 to 25 cut from the 20 thick disc), a
/// regular octagon of corner radius `rp`, beside the bite at `(50, 0)` (review 1220zzKB).
fn pocketed(rp: f64) -> Brep {
    let pts: Vec<[f64; 2]> = (0..8)
        .map(|k| {
            let t = f64::from(k) * PI / 4.0;
            [rp * fmath::cos(t), rp * fmath::sin(t)]
        })
        .collect();
    let pocket = crate::chamfer_apex::prism(&pts, 15.0, 25.0);
    with_cx(|cx| boolean(&part(&[[50.0, 0.0]]), &pocket, BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

/// A pocket inside the turn (its octagon within `rho 21`, the cutter from `rho 28` rolled past
/// and `50 - sqrt(480)` kept) is no face the region reaches, though its floor's box corner
/// `(21, 21)` lies at `rho 29.7` (review 1220zzKB): the floor is cleared from its rim. Both
/// laws build the pocketless disc's round less the pocket, `10 sqrt 2 rp²`; `rp 18`, whose
/// box stays inside the turn, is the control.
#[test]
fn a_pocket_inside_the_turn_is_not_reached() {
    let disc = part(&[[50.0, 0.0]]);
    for law in [EdgeOverflow::RollPast, EdgeOverflow::KeepEdges] {
        let plain = vol(&blended(&disc, top_arc(&disc, PI), 22.0, law).unwrap());
        for rp in [21.0, 18.0] {
            let body = pocketed(rp);
            let out = blended(&body, top_arc(&body, PI), 22.0, law)
                .unwrap_or_else(|e| panic!("{rp} {law:?}: {e:?}"));
            let want = plain - 10.0 * 2.0_f64.sqrt() * rp * rp;
            let v = vol(&out);
            assert!(
                (v - want).abs() <= 1e-9 * want,
                "{rp} {law:?}: {v} against {want}"
            );
            let report = with_cx(|cx| scx_check::check(&out, cx, Scope::Full)).unwrap();
            assert!(
                report.class == Class::Solid && report.list.is_empty(),
                "{rp} {law:?}: {:?}",
                report.class
            );
        }
    }
}

/// Sizes of the bite about 16.3125, the size a released version lost.
const SIZES: [f64; 18] = [
    16.0, 16.05, 16.1, 16.15, 16.2, 16.25, 16.28, 16.3, 16.31, 16.3125, 16.32, 16.33, 16.35, 16.4,
    16.45, 16.5, 16.55, 16.6,
];

/// Row `PF8586`: the disc's top rim rounded `r 20`, as high as its wall, beside a bite of each of
/// [`SIZES`]. The wall is used up exactly where the round meets the bottom rim, and the bite cuts
/// the round there. The round is a quarter of a circle about `(30, 0)` in `(rho, z)`, so both
/// overflow laws give one solid, [`rolled_truth`]'s. b5333a66c7 refused every one of the 13 sizes it
/// was asked from 16 to 16.6 under Sample.
fn as_high_as_the_wall(proofs: Proofs) {
    let at = [49.471_238_414_780_3, -7.252_349_254_411_682];
    for b in SIZES {
        let body = part_of(&[at], b);
        let asks = [BlendAsk {
            edges: vec![top_arc(&body, PI)],
            size: Size::Radius(mm(20.0)),
            section: Section::Circle,
        }];
        let doc = Document::default();
        let (settings, mut scratch, stop) = (
            Settings::new().with_proofs(proofs),
            Scratch::new(),
            Stop::new(),
        );
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let out = blend(&body, &asks, &mut cx)
            .unwrap_or_else(|x| panic!("{proofs:?} b {b}: {x}"))
            .done
            .body;
        let (v, want) = (vol(&out), rolled_truth(20.0, b, fmath::hypot(at[0], at[1])));
        assert!(
            (v - want).abs() <= 1e-9 * want,
            "{proofs:?} b {b}: {v} != {want}"
        );
        // the top, the round, the bite's wall and the bottom
        assert_eq!(out.faces().count(), 4, "{proofs:?} b {b}");
        // The full check costs seconds a body under Prove. There it is run at both ends, at the
        // lost size and at 16.28, whose round once met the bite's wall in an edge that began with
        // a span of 7e-15; under Sample it is run at every size.
        if proofs == Proofs::Prove && ![16.0, 16.28, 16.3125, 16.6].contains(&b) {
            continue;
        }
        let report = scx_check::check(&out, &mut cx, Scope::Full).unwrap();
        assert_eq!(report.class, Class::Solid, "{proofs:?} b {b}: {report:?}");
        assert!(
            report.list.is_empty() && report.undecided.is_empty(),
            "{proofs:?} b {b}: {report:?}"
        );
    }
}

#[test]
fn a_round_as_high_as_the_wall_builds_beside_every_bite_sampled() {
    as_high_as_the_wall(Proofs::Sample);
}

#[test]
fn a_round_as_high_as_the_wall_builds_beside_every_bite_proved() {
    as_high_as_the_wall(Proofs::Prove);
}
