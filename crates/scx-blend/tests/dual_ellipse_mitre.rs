// Written for solidcorex. Apache-2.0.
//! Two extruded ellipses crossed at right angles, the bottom face rounded (row `PF5198`, a
//! user case reduced to plain values). Ellipse A, semi-axes 20 along x and 40 along y,
//! extruded 40; ellipse B, semi-axes 40 along x and 20 along y, extruded 20 and joined. The
//! bottom face is their union: four elliptic arcs meeting at four reflex corners near
//! `(±17.889, ±17.889)`. The walls' tightest radius is `20² / 40 = 10`, at the tips.
//!
//! The rounds of the four bottom edges meet in a mitre at each reflex corner. Under the
//! tightest wall radius each wall's round is the ball rolled along that ellipse alone, so the
//! body's section at height `z` is the union of the two ellipses' inner parallel regions at
//! `d(z) = r - sqrt(r² - (r - z)²)`: the closed form below integrates its area. The pin builds
//! every size here to that closed form (to the 1e-3 it prints); main refused from 9.6 up,
//! the mitre at a reflex corner not traced.
//!
//! The mitre is asked for ([`TurnChoice::Mitre`], the pin's default). Under the default here
//! the ball turns about each reflex corner's upright edge (rows `PF505`, `PF7014`), and the
//! section is the union's own inner parallel region ([`rolled_section`]).
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, PI};

use scx_blend::{
    BlendAsk, BlendOptions, InsertError, PlanError, Size, TraceError, TurnChoice, blend, blend_with,
};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::Scope;
use scx_make::{Span, extrude_joined};
use scx_mass::{RelAccuracy, area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

use crate::x::only_turns_left_open;

/// Ellipse A's semi-axes along x and y (B's are swapped), and the two heights.
const SEMI_X: f64 = 20.0;
const SEMI_Y: f64 = 40.0;
const HEIGHT_A: f64 = 40.0;
const HEIGHT_B: f64 = 20.0;

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    in_mode(Proofs::Prove, f)
}

fn in_mode<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// An ellipse of semi-axes `ax`, `ay` about the origin, drawn as four quarter conics joined
/// into one wall (as SolidCraft's extrusion draws one), extruded from 0 to `h`.
fn prism(ax: f64, ay: f64, h: f64, joined: bool) -> Brep {
    let res = Document::default().resolution();
    // from the major axis's end, as a sketch's ellipse drawn by its centre and major end
    // starts there: the walls' seams lie on the bottom face's outline at both tips
    let c = if ay > ax {
        [[0.0, ay], [-ax, 0.0], [0.0, -ay], [ax, 0.0]]
    } else {
        [[ax, 0.0], [0.0, ay], [-ax, 0.0], [0.0, -ay]]
    }
    .map(|[x, y]| Point2::new(x, y));
    let quarters: Vec<Segment> = (0..4)
        .map(|i| {
            let (a, b) = (c[i], c[(i + 1) % 4]);
            Segment::conic(a, Point2::new(a.x + b.x, a.y + b.y), b, FRAC_1_SQRT_2).unwrap()
        })
        .collect();
    with_cx(|cx| {
        extrude_joined(
            &Region::new(quarters, vec![], res).unwrap(),
            &[vec![joined; 4]],
            &Frame::WORLD,
            Span::new(Length::from_mm(0.0), Length::from_mm(h)),
            cx,
        )
    })
    .unwrap()
    .body
}

fn crossed() -> Brep {
    crossed_as(true)
}

fn crossed_as(joined: bool) -> Brep {
    let a = prism(SEMI_X, SEMI_Y, HEIGHT_A, joined);
    let b = prism(SEMI_Y, SEMI_X, HEIGHT_B, joined);
    with_cx(|cx| boolean(&a, &b, BooleanOp::Union, cx))
        .unwrap()
        .body
}

/// The bottom face's edges: those lying wholly in `z = 0`.
fn bottom_edges(b: &Brep) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            (0..=8).all(|i| {
                let p = curve.point(interval.min() + interval.length() * f64::from(i) / 8.0);
                p.z.abs() < 1e-9
            })
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// Gauss-Legendre nodes and weights on `[-1, 1]`, by Newton's method on `P_n`.
fn gauss(n: u32) -> Vec<(f64, f64)> {
    let nf = f64::from(n);
    (1..=n)
        .map(|i| {
            let mut x = fmath::cos(PI * (f64::from(i) - 0.25) / (nf + 0.5));
            let mut dp = 1.0;
            for _ in 0..100 {
                let (mut p0, mut p1) = (1.0, x);
                for k in 2..=n {
                    let kf = f64::from(k);
                    (p0, p1) = (p1, ((2.0 * kf - 1.0) * x * p1 - (kf - 1.0) * p0) / kf);
                }
                dp = nf * (x * p1 - p0) / (x * x - 1.0);
                let dx = p1 / dp;
                x -= dx;
                if dx.abs() < 1e-16 {
                    break;
                }
            }
            (x, 2.0 / ((1.0 - x * x) * dp * dp))
        })
        .collect()
}

/// Ellipse A's inner parallel curve at `d`, and its derivative, at the ellipse's angle `t`.
fn parallel(t: f64, d: f64) -> ([f64; 2], [f64; 2]) {
    let (s, c) = (fmath::sin(t), fmath::cos(t));
    let (a, b) = (SEMI_X, SEMI_Y);
    let w = fmath::hypot(b * c, a * s);
    let dw = (a * a - b * b) * s * c / w;
    // the inward unit normal -(b c, a s) / w and its derivative
    let n = [-b * c / w, -a * s / w];
    let dn = [
        -(-b * s * w - b * c * dw) / (w * w),
        -(a * c * w - a * s * dw) / (w * w),
    ];
    (
        [a * c + d * n[0], b * s + d * n[1]],
        [-a * s + d * dn[0], b * c + d * dn[1]],
    )
}

/// The area swept from the origin by A's parallel curve at `d` from angle `t0` to `t1`.
fn sector(t0: f64, t1: f64, d: f64, nodes: &[(f64, f64)]) -> f64 {
    let (h, m) = (0.5 * (t1 - t0), 0.5 * (t1 + t0));
    h * nodes
        .iter()
        .map(|&(x, w)| {
            let ([px, py], [dx, dy]) = parallel(h * x + m, d);
            w * 0.5 * (px * dy - py * dx)
        })
        .sum::<f64>()
}

/// The area of the union of A's and B's inner parallel regions at `d` (each a convex region
/// while `d` is under the walls' tightest radius 10). B is A mirrored in `x = y`, so the
/// lens they share is eight times the sector A's curve sweeps from the x axis to the
/// diagonal.
fn section(d: f64, nodes: &[(f64, f64)]) -> f64 {
    let one: f64 = (0..4)
        .map(|k| {
            let t = FRAC_PI_2 * f64::from(k);
            sector(t, t + FRAC_PI_2, d, nodes)
        })
        .sum();
    2.0 * one - 8.0 * sector(0.0, crossing(d), d, nodes)
}

/// The angle of A's crossing with B in the first quadrant, on the diagonal.
fn crossing(d: f64) -> f64 {
    let (mut lo, mut hi) = (0.0, FRAC_PI_2);
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        let ([x, y], _) = parallel(mid, d);
        if x > y {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    0.5 * (lo + hi)
}

/// The area of the points of the union of A and B farther than `d` from its outline: the
/// eight half lobes to the reflex corners themselves, joined there by the arcs of radius `d`
/// about the corners, which the ball turning about each upright edge leaves.
fn rolled_section(d: f64, nodes: &[(f64, f64)]) -> f64 {
    let t = crossing(0.0);
    let (v, _) = parallel(t, 0.0);
    let (p, _) = parallel(t, 1.0);
    // A's inward normal at the corner, and B's, its mirror image in the diagonal
    let n = [p[0] - v[0], p[1] - v[1]];
    let turn = fmath::acos(2.0 * n[0] * n[1]);
    let arc = 0.5 * (d * (v[0] * (n[1] - n[0]) - v[1] * (n[0] - n[1])) - d * d * turn);
    8.0 * sector(t, FRAC_PI_2, d, nodes) + 4.0 * arc
}

/// The rounded body's volume: the joined prisms less, at each height `z = r (1 - cos φ)`
/// under `r`, the section lost to the parallel regions at `d = r (1 - sin φ)`.
fn want(r: f64) -> f64 {
    want_of(r, section)
}

/// A section's area at a depth, by the quadrature nodes given.
type AreaAt = fn(f64, &[(f64, f64)]) -> f64;

/// [`want`] with the section at each depth as `section` gives it.
fn want_of(r: f64, section: AreaAt) -> f64 {
    let nodes = gauss(60);
    let full = section(0.0, &nodes);
    // B adds to A its own area less the lens they share, `full - πab`, up to its height
    let base = PI * SEMI_X * SEMI_Y * HEIGHT_A + (full - PI * SEMI_X * SEMI_Y) * HEIGHT_B;
    let lost: f64 = nodes
        .iter()
        .map(|&(x, w)| {
            let phi = (x + 1.0) * PI / 4.0;
            w * (full - section(r * (1.0 - fmath::sin(phi)), &nodes)) * r * fmath::sin(phi)
        })
        .sum::<f64>()
        * PI
        / 4.0;
    base - lost
}

fn vol(b: &Brep) -> f64 {
    let rel = RelAccuracy::new(1e-10).unwrap();
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    volume(b, rel, &mut scratch, &mut budget, &Stop::new())
        .unwrap()
        .value
}

/// How far `b`'s volume may lie from its closed form: every face within the part's zone of
/// the true boundary moves the volume by at most that times the boundary's area. (The faces'
/// recorded rim accuracy is not used: under Prove a rim here records far more than the body
/// misses by, which would make the bound empty.)
fn reach(b: &Brep) -> f64 {
    let rel = RelAccuracy::new(1e-6).unwrap();
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    let boundary = area(b, rel, &mut scratch, &mut budget, &Stop::new())
        .unwrap()
        .value;
    b.resolution().zone().mm() * boundary
}

/// The round of size `r` builds in both modes to its closed form, the walls drawn joined
/// or as four quarters each; Full-clean where `clean`.
fn rounds_to_its_closed_form(r: f64, clean: bool) {
    for joined in [true, false] {
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let _ = rounds_in(r, joined, proofs, clean);
        }
    }
}

fn rounds_in(r: f64, joined: bool, proofs: Proofs, clean: bool) -> Brep {
    turned_in(r, joined, proofs, clean, TurnChoice::Mitre)
}

fn turned_in(r: f64, joined: bool, proofs: Proofs, clean: bool, turn: TurnChoice) -> Brep {
    let body = crossed_as(joined);
    let edges = bottom_edges(&body);
    // the four arcs, split at each ellipse's seam at a tip (joined) or at all four tips
    assert_eq!(edges.len(), if joined { 6 } else { 8 }, "{edges:?}");
    let ask = BlendAsk {
        edges,
        size: Size::Radius(Length::from_mm(r)),
        section: Section::Circle,
    };
    let opts = BlendOptions {
        turn,
        ..BlendOptions::default()
    };
    let b = in_mode(proofs, |cx| blend_with(&body, &[ask], &opts, cx))
        .unwrap_or_else(|err| panic!("r {r}, {proofs:?}, joined {joined}: {err}"))
        .done
        .body;
    if clean {
        let report = with_cx(|cx| scx_check::check(&b, cx, Scope::Full)).unwrap();
        assert!(
            report.list.is_empty(),
            "r {r}, {proofs:?}, joined {joined}: {report:?}"
        );
        assert!(
            report.undecided.is_empty(),
            "r {r}, {proofs:?}, joined {joined}: {report:?}"
        );
        assert_eq!(
            report.class,
            scx_check::Class::Solid,
            "r {r}, {proofs:?}, joined {joined}"
        );
    }
    let want = if turn == TurnChoice::Auto {
        want_of(r, rolled_section)
    } else {
        want(r)
    };
    let (got, reach) = (vol(&b), reach(&b));
    assert!(
        (got - want).abs() <= reach,
        "r {r}, {proofs:?}, joined {joined}: {got}, not {want} within {reach}"
    );
    b
}

/// The closed form against the base body's volume, and the pin's figures (printed to 1e-3).
#[test]
fn the_crossed_ellipses_closed_form_holds() {
    let base = vol(&crossed());
    assert!(
        (base - want(0.0)).abs() < 1e-9 * base,
        "{base} vs {}",
        want(0.0)
    );
    for (r, pin) in [
        (9.0, 117_098.662),
        (9.6, 116_559.287),
        (9.9, 116_277.613),
        (9.99, 116_191.561),
    ] {
        assert!((want(r) - pin).abs() < 1e-3, "r {r}: {} vs {pin}", want(r));
    }
}

/// Under the tightest wall radius the four mitres at the reflex corners build (row `PF5198`).
#[test]
fn crossed_ellipses_round_at_9() {
    rounds_to_its_closed_form(9.0, true);
}

#[test]
fn crossed_ellipses_round_at_9_6() {
    rounds_to_its_closed_form(9.6, true);
}

#[test]
fn crossed_ellipses_round_at_9_9() {
    rounds_to_its_closed_form(9.9, true);
}

/// A hundredth under the tightest wall radius the mitres build too, to the closed form (row
/// PF5231). The wall rails of the runs that pass a tip inside them (not at a seam) run on a
/// centre-curve spine whose wall contact moves a thousand times as fast as it at the tip:
/// their pcurves bulge up to 7.1e-4 from the rows between nodes 3e-7 apart, and the rows
/// stand up to 1.5e-5 off the wall. Each rail records what it is in both modes (row
/// PF5260): its edge's stand-off past the zone certified, its pcurve's gap enclosed (Prove)
/// or read at the stations with the pin's gain on a sampled gap (Sample), so no
/// `PcurveOffEdge` or `EdgeOffFace`. Full clean in both modes (row PF5247): the bottom
/// face's rails at each tip `(0, +-30.01)`, `(+-30.01, 0)` are the walls' inner parallel
/// curves at 9.99, of radius `10 - 9.99 = 0.01` there, and read it within a tenth (Sample
/// 9.96e-3, Prove 1.0e-2). Before row PF5247 the sampled net's span ends took their
/// derivative by a difference whose step spanned the rail's turn at a tip, the rail bent to
/// a radius of 3.8e-4 there and the check found `TrimShape` and `CurveShape`, and face
/// pairs were left undecided `SsiRefused` (row PF5248).
#[test]
fn crossed_ellipses_round_at_9_99() {
    let least_true = SEMI_X * SEMI_X / SEMI_Y - 9.99;
    let tips = [
        Point2::new(0.0, -SEMI_Y + 9.99),
        Point2::new(0.0, SEMI_Y - 9.99),
        Point2::new(-SEMI_Y + 9.99, 0.0),
        Point2::new(SEMI_Y - 9.99, 0.0),
    ];
    // asked as the mitre, and as `MitreFirst`, SolidCraft's default: its first pass builds, so
    // the corners stay mitred
    for (joined, turn) in [
        (true, TurnChoice::Mitre),
        (false, TurnChoice::Mitre),
        (true, TurnChoice::MitreFirst),
    ] {
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let b = turned_in(9.99, joined, proofs, false, turn);
            let tori = b
                .faces()
                .filter(|f| matches!(f.surface(), scx_surface::Surface::Torus(_)))
                .count();
            assert_eq!(tori, 0, "{turn:?}, {proofs:?}, joined {joined}");
            let report = with_cx(|cx| scx_check::check(&b, cx, Scope::Full)).unwrap();
            let at = format!("{turn:?}, {proofs:?}, joined {joined}: {report:?}");
            assert!(
                report.list.is_empty() && report.undecided.is_empty(),
                "{at}"
            );
            for tip in tips {
                let least = floor_radius_near(&b, tip, 0.05).unwrap();
                assert!(
                    least >= 0.9 * least_true && least.is_finite(),
                    "{proofs:?}, joined {joined}, tip {tip:?}: least radius {least}, true {least_true}"
                );
            }
        }
    }
}

/// Under the default the ball turns about the four reflex corners' upright edges (rows
/// `PF505`, `PF7014`): the walls' rounds are both nets, and the corners were mitred for that
/// alone, 18.5 and 25.6 short of the rolled body. The section is the union's own inner
/// parallel region, and each corner's face a horn torus. The rolled values were evaluated
/// apart from this file too.
#[test]
fn crossed_ellipses_roll_their_reflex_corners_under_auto() {
    for (r, apart) in [(9.0, 117_117.137_418), (9.99, 116_217.134_386)] {
        let form = want_of(r, rolled_section);
        assert!((form - apart).abs() < 1e-5, "r {r}: {form} vs {apart}");
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let b = turned_in(r, true, proofs, false, TurnChoice::Auto);
            let report = with_cx(|cx| scx_check::check(&b, cx, Scope::Full)).unwrap();
            let what = format!("r {r}, {proofs:?}");
            assert!(report.list.is_empty(), "{what}: {report:?}");
            // no clean body: the check leaves pairs of a torus and a face beside it open
            only_turns_left_open((&crossed(), &b), &report, true, &what);
            let tori = b
                .faces()
                .filter(|f| matches!(f.surface(), scx_surface::Surface::Torus(_)))
                .count();
            assert_eq!(tori, 4, "r {r}, {proofs:?}");
        }
    }
}

/// Over the walls' tightest radius 10, at the four tips, the round is refused naming the
/// largest radius that builds, just under 10, and an edge through a tip (row `PF5199`; the
/// pin names 9.99 at the tip `(0, -40)`): the fit is built to be named, and before the
/// mitres at the reflex corners built at it no size was named.
#[test]
fn crossed_ellipses_round_over_the_wall_radius_names_the_size_that_builds() {
    for joined in [true, false] {
        let body = crossed_as(joined);
        let edges = bottom_edges(&body);
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let ask = BlendAsk {
                edges: edges.clone(),
                size: Size::Radius(Length::from_mm(10.0)),
                section: Section::Circle,
            };
            let case = format!("joined {joined}, {proofs:?}");
            let Err(err) = in_mode(proofs, |cx| blend(&body, &[ask], cx)) else {
                panic!("{case}: a ball as wide as the wall's tightest radius built");
            };
            let InsertError::Plan(PlanError::Trace {
                cause: TraceError::OffsetCollapses { edge, fits, .. },
                ..
            }) = err
            else {
                panic!("{case}: {err}");
            };
            assert!(9.98 < fits && fits < 10.0, "{case}: {fits}");
            let e = body.edge(edge).unwrap();
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                panic!("{case}: {edge:?} has no curve");
            };
            let tips = [[0.0, SEMI_Y], [0.0, -SEMI_Y], [SEMI_Y, 0.0], [-SEMI_Y, 0.0]];
            let through = (0..=64).any(|i| {
                let p = curve.point(interval.min() + interval.length() * f64::from(i) / 64.0);
                tips.iter()
                    .any(|t| fmath::hypot(p.x - t[0], p.y - t[1]) < 1.0)
            });
            assert!(through, "{case}: {edge:?} does not run through a tip");
        }
    }
}

/// The point at angle `t` of the ellipse about the origin of semi-axis vectors `u` and `v`.
fn on(u: [f64; 2], v: [f64; 2], t: f64) -> Point2 {
    let (c, s) = (fmath::cos(t), fmath::sin(t));
    Point2::new(u[0] * c + v[0] * s, u[1] * c + v[1] * s)
}

/// The arc of that ellipse from angle `t0` to `t1` (under half a turn apart) as one conic:
/// its middle weight `cos(Δ/2)` and its apex the middle point pushed out by `1 / w`.
fn arc(u: [f64; 2], v: [f64; 2], t0: f64, t1: f64) -> Segment {
    let w = fmath::cos(0.5 * (t1 - t0));
    let m = on(u, v, 0.5 * (t0 + t1));
    Segment::conic(on(u, v, t0), Point2::new(m.x / w, m.y / w), on(u, v, t1), w).unwrap()
}

/// The turned ellipse `e2` of the user's design (row `PF5199`): semi-axes 40 and 20, its
/// 20 mm axis pointing at `(0.465, 19.995)`; its major and minor semi-axis vectors.
fn e2_axes() -> ([f64; 2], [f64; 2]) {
    let n = fmath::hypot(0.465, 19.995);
    let (vx, vy) = (0.465 / n, 19.995 / n);
    ([SEMI_Y * vy, -SEMI_Y * vx], [SEMI_X * vx, SEMI_X * vy])
}

/// Where `e2`'s implicit form reads `p`: negative inside, positive outside.
fn e2_level(p: Point2) -> f64 {
    let (u, v) = e2_axes();
    let a = (p.x * u[0] + p.y * u[1]) / (SEMI_Y * SEMI_Y);
    let b = (p.x * v[0] + p.y * v[1]) / (SEMI_X * SEMI_X);
    a * a + b * b - 1.0
}

/// `e2`'s angle at a point on it.
fn e2_angle(p: Point2) -> f64 {
    let (u, v) = e2_axes();
    let a = (p.x * u[0] + p.y * u[1]) / (SEMI_Y * SEMI_Y);
    let b = (p.x * v[0] + p.y * v[1]) / (SEMI_X * SEMI_X);
    fmath::atan2(b, a).rem_euclid(2.0 * PI)
}

/// The angles on `e1` (semi-axes 20 along x, 40 along y) where it crosses `e2`, one per
/// quadrant, by bisection on `e2`'s implicit form.
fn e1_crossings() -> [f64; 4] {
    let (u, v) = ([SEMI_X, 0.0], [0.0, SEMI_Y]);
    core::array::from_fn(|q| {
        let mut lo = FRAC_PI_2 * q as f64;
        let mut hi = lo + FRAC_PI_2;
        let below = e2_level(on(u, v, lo)) < 0.0;
        for _ in 0..200 {
            let mid = 0.5 * (lo + hi);
            if (e2_level(on(u, v, mid)) < 0.0) == below {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        0.5 * (lo + hi)
    })
}

/// The user's design (row `PF5199`) from plain values: `e1` (20 x 40) extruded whole to 40
/// as drawn in a sketch holding both ellipses (its arcs cut where `e2` crosses it and at its
/// axes, one wall from `(20, 0)`), and only `e2`'s lobe outside `e1` on the `-x` side
/// extruded 20 and joined.
fn turned_lobe() -> Brep {
    let res = Document::default().resolution();
    let (u1, v1) = ([SEMI_X, 0.0], [0.0, SEMI_Y]);
    let x = e1_crossings();
    let stops = [
        0.0,
        x[0],
        FRAC_PI_2,
        x[1],
        PI,
        x[2],
        3.0 * FRAC_PI_2,
        x[3],
        2.0 * PI,
    ];
    let walls: Vec<Segment> = stops.windows(2).map(|w| arc(u1, v1, w[0], w[1])).collect();
    let (u2, v2) = e2_axes();
    let (s2, s3) = (e2_angle(on(u1, v1, x[1])), e2_angle(on(u1, v1, x[2])));
    let lobe = vec![
        arc(u2, v2, s2, PI),
        arc(u2, v2, PI, s3),
        arc(u1, v1, x[2], PI),
        arc(u1, v1, PI, x[1]),
    ];
    let a = with_cx(|cx| {
        extrude_joined(
            &Region::new(walls, vec![], res).unwrap(),
            &[vec![true; 8]],
            &Frame::WORLD,
            Span::new(Length::from_mm(0.0), Length::from_mm(HEIGHT_A)),
            cx,
        )
    })
    .unwrap()
    .body;
    let b = with_cx(|cx| {
        extrude_joined(
            &Region::new(lobe, vec![], res).unwrap(),
            &[vec![false, true, false, true]],
            &Frame::WORLD,
            Span::new(Length::from_mm(0.0), Length::from_mm(HEIGHT_B)),
            cx,
        )
    })
    .unwrap()
    .body;
    with_cx(|cx| boolean(&a, &b, BooleanOp::Union, cx))
        .unwrap()
        .body
}

/// The user's design as drawn (row `PF5199`): `e1` whole to 40 and `e2`'s turned lobe to
/// 20 have the volume of their closed form. A conic arc sweeps from the centre the area
/// `|u x v| / 2` per unit of its angle, so the lobe is `e2`'s sector between the crossings
/// less `e1`'s, each `400` times its angle.
#[test]
fn the_turned_lobe_is_its_closed_form() {
    let body = turned_lobe();
    assert_eq!((body.faces().count(), body.edges().count()), (5, 9));
    let x = e1_crossings();
    let (u1, v1) = ([SEMI_X, 0.0], [0.0, SEMI_Y]);
    let (s2, s3) = (e2_angle(on(u1, v1, x[1])), e2_angle(on(u1, v1, x[2])));
    let lobe = 0.5 * SEMI_X * SEMI_Y * ((s3 - s2) - (x[2] - x[1]));
    let want = PI * SEMI_X * SEMI_Y * HEIGHT_A + lobe * HEIGHT_B;
    let got = vol(&body);
    assert!((got - want).abs() < 1e-9 * want, "{got} vs {want}");
    assert_eq!(bottom_edges(&body).len(), 3);
}

/// At the walls' tightest radius 10 the round of the turned lobe's bottom loop is refused
/// naming the largest radius that builds, just under 10, on an edge through a tip (row
/// `PF5199`; SolidCraft's user design refused it with no size: a station at `e1`'s tip
/// `(0, -40)` has no Newton root). No station of the pin's 17 along that edge lands on the
/// tip, where the wall's radius is the ball's: the face's least radius is read between them.
/// Under Prove the fit is not named: the round at it is refused (the size is named only where
/// it builds).
#[test]
fn turned_lobe_round_at_the_wall_radius_names_the_size_that_builds() {
    let body = turned_lobe();
    let edges = bottom_edges(&body);
    let (u2, _) = e2_axes();
    let tips = [[0.0, SEMI_Y], [0.0, -SEMI_Y], [-u2[0], -u2[1]]];
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let ask = BlendAsk {
            edges: edges.clone(),
            size: Size::Radius(Length::from_mm(10.0)),
            section: Section::Circle,
        };
        let Err(err) = in_mode(proofs, |cx| blend(&body, &[ask], cx)) else {
            panic!("{proofs:?}: a ball as wide as the wall's tightest radius built");
        };
        let InsertError::Plan(PlanError::Trace {
            cause: TraceError::OffsetCollapses { edge, fits, .. },
            ..
        }) = err
        else {
            panic!("{proofs:?}: {err}");
        };
        if proofs == Proofs::Sample {
            assert!(9.98 < fits && fits < 10.0, "{proofs:?}: {fits}");
        } else {
            assert!(
                fits == 0.0 || (9.98 < fits && fits < 10.0),
                "{proofs:?}: {fits}"
            );
        }
        let e = body.edge(edge).unwrap();
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            panic!("{proofs:?}: {edge:?} has no curve");
        };
        let through = (0..=64).any(|i| {
            let p = curve.point(interval.min() + interval.length() * f64::from(i) / 64.0);
            tips.iter()
                .any(|t| fmath::hypot(p.x - t[0], p.y - t[1]) < 1.0)
        });
        assert!(through, "{proofs:?}: {edge:?} does not run through a tip");
    }
}

/// `e`'s inner parallel curve at `d` and its derivative at the angle `t` of the ellipse of
/// semi-axis vectors `u` and `v` (counter-clockwise, `u x v > 0`): the point pushed in along
/// the unit normal by `d`, its speed scaled by `1 - d k` (`k` the curvature).
fn inset(u: [f64; 2], v: [f64; 2], t: f64, d: f64) -> ([f64; 2], [f64; 2]) {
    let (c, s) = (fmath::cos(t), fmath::sin(t));
    let p = [u[0] * c + v[0] * s, u[1] * c + v[1] * s];
    let dp = [-u[0] * s + v[0] * c, -u[1] * s + v[1] * c];
    let len = fmath::hypot(dp[0], dp[1]);
    let k = (u[0] * v[1] - u[1] * v[0]) / (len * len * len);
    let f = 1.0 - d * k;
    (
        [p[0] - d * dp[1] / len, p[1] + d * dp[0] / len],
        [dp[0] * f, dp[1] * f],
    )
}

/// The area swept from the origin by that parallel curve from angle `t0` to `t1`.
fn inset_sector(
    u: [f64; 2],
    v: [f64; 2],
    (t0, t1): (f64, f64),
    d: f64,
    nodes: &[(f64, f64)],
) -> f64 {
    let (h, m) = (0.5 * (t1 - t0), 0.5 * (t1 + t0));
    h * nodes
        .iter()
        .map(|&(x, w)| {
            let ([px, py], [dx, dy]) = inset(u, v, h * x + m, d);
            w * 0.5 * (px * dy - py * dx)
        })
        .sum::<f64>()
}

/// Where `e1`'s and `e2`'s parallel curves at `d` cross, by Newton's method from their
/// angles `(a, s)` at a crossing of the walls: the angle on each.
fn insets_cross(mut a: f64, mut s: f64, d: f64) -> (f64, f64) {
    let (u1, v1) = ([SEMI_X, 0.0], [0.0, SEMI_Y]);
    let (u2, v2) = e2_axes();
    for _ in 0..100 {
        let (p, dp) = inset(u1, v1, a, d);
        let (q, dq) = inset(u2, v2, s, d);
        let f = [p[0] - q[0], p[1] - q[1]];
        let det = dq[0] * dp[1] - dp[0] * dq[1];
        let (da, ds) = (
            (dq[0] * f[1] - f[0] * dq[1]) / det,
            (dp[0] * f[1] - f[0] * dp[1]) / det,
        );
        a -= da;
        s -= ds;
        if da.abs().max(ds.abs()) < 1e-15 {
            break;
        }
    }
    (a, s)
}

/// The turned lobe's section at depth `d` under a mitred round of its bottom loop: `e1`'s
/// inner parallel region, and the lobe `e2`'s parallel curve bounds outside it between
/// their crossings (the mitres: each wall's round is the ball rolled along that wall alone,
/// meeting the other's where they cross).
fn turned_section(d: f64, nodes: &[(f64, f64)]) -> f64 {
    let (u1, v1) = ([SEMI_X, 0.0], [0.0, SEMI_Y]);
    let (u2, v2) = e2_axes();
    let x = e1_crossings();
    let e2_at = |a: f64| e2_angle(on(u1, v1, a));
    let (a1, s1) = insets_cross(x[1], e2_at(x[1]), d);
    let (a2, s2) = insets_cross(x[2], e2_at(x[2]), d);
    let whole: f64 = (0..4)
        .map(|k| {
            let t = FRAC_PI_2 * f64::from(k);
            inset_sector(u1, v1, (t, t + FRAC_PI_2), d, nodes)
        })
        .sum();
    whole + inset_sector(u2, v2, (s1, s2), d, nodes) - inset_sector(u1, v1, (a1, a2), d, nodes)
}

/// The turned lobe's volume rounded at `r` (row PF5260): the body less, at each height
/// `z = r (1 - cos φ)` under `r`, the section lost to the parallel regions at
/// `d = r (1 - sin φ)`, as [`want`] for the crossed ellipses.
fn want_turned(r: f64) -> f64 {
    let nodes = gauss(60);
    let full = turned_section(0.0, &nodes);
    let base = PI * SEMI_X * SEMI_Y * HEIGHT_A + (full - PI * SEMI_X * SEMI_Y) * HEIGHT_B;
    let lost: f64 = nodes
        .iter()
        .map(|&(x, w)| {
            let phi = (x + 1.0) * PI / 4.0;
            w * (full - turned_section(r * (1.0 - fmath::sin(phi)), &nodes)) * r * fmath::sin(phi)
        })
        .sum::<f64>()
        * PI
        / 4.0;
    base - lost
}

/// The turned lobe's closed form: at `r = 0` the body's volume, and at 9 and 9.99 the
/// values an independent evaluation of the same integral (more nodes, crossings found
/// afresh) gives, 107238.525416 and 106434.479001. The pin builds 107239.003 and 106435.217
/// (0.48 and 0.74 over; docs/12 `mitre-at-a-turned-reflex-corner`).
#[test]
fn the_turned_lobe_round_closed_form_holds() {
    let base = vol(&turned_lobe());
    assert!((base - want_turned(0.0)).abs() < 1e-9 * base, "{base}");
    for (r, independent) in [(9.0, 107_238.525_416), (9.99, 106_434.479_001)] {
        let got = want_turned(r);
        assert!((got - independent).abs() < 1e-5, "r {r}: {got}");
    }
}

/// The least radius of curvature of `b`'s NURBS edges on the floor (`z = 0`) over their
/// knot spans that start within `near` of `tip` in the plane, read at 16 points across each
/// such span; `None` where no floor edge comes that close.
fn floor_radius_near(b: &Brep, tip: Point2, near: f64) -> Option<f64> {
    let mut least: Option<f64> = None;
    for e in b.edges() {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        let scx_curve::Curve::Nurbs(c) = curve else {
            continue;
        };
        let at = |s: f64| c.derivs::<3>(s, scx_nurbs::Approach::Above).unwrap();
        let mut knots: Vec<f64> = c
            .knots()
            .iter()
            .copied()
            .filter(|k| (interval.min()..=interval.max()).contains(k))
            .collect();
        knots.dedup();
        for w in knots.windows(2) {
            let [p, ..] = at(w[0]);
            if p[2].abs() > 1e-9 || fmath::hypot(p[0] - tip.x, p[1] - tip.y) > near {
                continue;
            }
            for j in 0..=16_u32 {
                let [_, d1, d2] = at(w[0] + (w[1] - w[0]) * f64::from(j) / 16.0);
                let v = |d: [f64; 3]| Vec3::new(d[0], d[1], d[2]);
                let (d1, d2) = (v(d1), v(d2));
                let r = fmath::powi(d1.length(), 3) / d1.cross(d2).length();
                least = Some(least.map_or(r, |l| l.min(r)));
            }
        }
    }
    least
}

/// A hundredth under the walls' tightest radius the turned lobe's bottom loop rounds under
/// Sample to its closed form (rows PF5260, PF5247; SolidCraft's `dual_ellipses` M2 at r
/// 9.99), Full clean. The round's rail on the floor at `e1`'s tip `(0, -30.01)` (its link
/// mitred at both ends, run on the centre curve) is `e1`'s inner parallel curve at 9.99, of
/// radius `rho - 9.99 >= 10 - 9.99 = 0.01`, least at the tip; it reads 1.04e-2 at its least
/// (the pin's 1.04e-2). Before row PF5247 the sampled net's span ends took their derivative
/// by a difference over `1e-5` of `|t|`, a step that spanned the rail's turn there: the row
/// bent between its knots to a radius of 3.7e-4, which the check found (`TrimShape`,
/// `CurveShape`), and a face pair was left undecided (`SsiRefused`, row PF5248). They now
/// read the station's series, as the pin's do. The rail at the wall's other tip
/// `(0, 30.01)`, on the edge's own spine, reads the same way. The rail at the tip stands
/// 2.6e-5 off the wall, which its edge records certified (row PF5260; the check found
/// `EdgeOffFace`), and the wall rail's pcurve gap read at the stations carries the pin's
/// gain (it was left `PcurveOffEdge` undecided). Prove refuses it (`BL16`, a rail leaving
/// its face early).
#[test]
fn turned_lobe_round_at_9_99_follows_its_tip_radius() {
    let body = turned_lobe();
    let ask = BlendAsk {
        edges: bottom_edges(&body),
        size: Size::Radius(Length::from_mm(9.99)),
        section: Section::Circle,
    };
    let opts = BlendOptions {
        turn: TurnChoice::Mitre,
        ..BlendOptions::default()
    };
    let b = in_mode(Proofs::Sample, |cx| blend_with(&body, &[ask], &opts, cx))
        .unwrap()
        .done
        .body;
    let (got, want, reach) = (vol(&b), want_turned(9.99), reach(&b));
    assert!(
        (got - want).abs() <= reach,
        "{got}, not {want} within {reach}"
    );
    let report = with_cx(|cx| scx_check::check(&b, cx, Scope::Full)).unwrap();
    assert!(
        report.list.is_empty() && report.undecided.is_empty(),
        "{report:?}"
    );
    let (r, truth) = (9.99, SEMI_Y - 9.99);
    let least_true = SEMI_X * SEMI_X / SEMI_Y - r;
    for y in [-truth, truth] {
        let least = floor_radius_near(&b, Point2::new(0.0, y), 0.05).unwrap();
        assert!(
            least >= 0.9 * least_true && least.is_finite(),
            "tip (0, {y}): least radius {least}, true {least_true}"
        );
    }
}

/// One ellipse (A: semi-axes 20 along x and 40 along y, tightest wall radius 10 at its two
/// tips), its bottom edge rounded a hundredth under that (row PF5247). On the floor the
/// round's rail is the ellipse's inner parallel curve at 9.99, of true radius
/// `10 - 9.99 = 0.01` at each tip: far above the check's radius tolerance here (about
/// `5e-4`), so a rail that follows it passes tests 13 and 14, and this one does. The run is on the
/// centre curve, which turns within that hundredth at each tip (row PF5973: its lap began at the
/// wrong tip, was refused, and the edge's own march ran in its place). The volume is the closed form: the section at height `z` is the
/// inner parallel region at `d(z)`, of area `pi a b - P d + pi d²` (Steiner, while `d` is
/// under the least radius 10), so the round removes `P r² (1 - pi/4) - pi r³ (5/3 - pi/2)`
/// from the prism, `P` the ellipse's perimeter. The turned lobe's and the crossed ellipses'
/// tip rails run on a centre-curve spine instead; before row PF5247 they read 3.8e-4 at the
/// tip though within 2.2e-7 of the true rail in position, a kink of their fit that the check
/// found, and now read the true radius as this one does.
#[test]
fn one_ellipse_round_at_9_99_follows_its_tip_radius() {
    let (a, b, h, r) = (SEMI_X, SEMI_Y, HEIGHT_B, 9.99);
    // the perimeter by the midpoint rule, exponentially exact on a smooth periodic integrand
    let n = 4096_u32;
    let perimeter = (0..n)
        .map(|i| {
            let t = 2.0 * PI * (f64::from(i) + 0.5) / f64::from(n);
            fmath::hypot(a * fmath::sin(t), b * fmath::cos(t))
        })
        .sum::<f64>()
        * 2.0
        * PI
        / f64::from(n);
    let want = PI * a * b * h - perimeter * r * r * (1.0 - PI / 4.0)
        + PI * r * r * r * (5.0 / 3.0 - PI / 2.0);
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let body = prism(a, b, h, true);
        let ask = BlendAsk {
            edges: bottom_edges(&body),
            size: Size::Radius(Length::from_mm(r)),
            section: Section::Circle,
        };
        let got = in_mode(proofs, |cx| blend(&body, &[ask], cx))
            .unwrap_or_else(|err| panic!("{proofs:?}: {err}"))
            .done
            .body;
        let report = with_cx(|cx| scx_check::check(&got, cx, Scope::Full)).unwrap();
        assert!(report.list.is_empty(), "{proofs:?}: {report:?}");
        assert!(report.undecided.is_empty(), "{proofs:?}: {report:?}");
        let (v, reach) = (vol(&got), reach(&got));
        assert!(
            (v - want).abs() <= reach,
            "{proofs:?}: {v}, not {want} within {reach}"
        );
    }
}

/// Row PF7425: rounds a hair under the walls' tightest radius 10 turn within 0.001 and 0.0001 at
/// the tips, where a foot passes a knot line of its wall. Each span reads its own side's rate
/// there, so every net comes within its tolerance (none owes `NetOverTolerance`), and the body has
/// its closed-form volume. Before, nets were kept over it: 1.3e-3 off at 9.995, 0.11 at 9.9999.
#[test]
fn rounds_a_hair_under_the_wall_radius_come_within_their_tolerance() {
    use scx_num::cert::Owed;
    for joined in [true, false] {
        for r in [9.995, 9.999, 9.9999] {
            let b = rounds_in(r, joined, Proofs::Sample, false);
            let over = b
                .edges()
                .flat_map(|e| {
                    let uses = e.uses().filter_map(scx_brep::Use::bound);
                    e.accuracy().into_iter().chain(uses).collect::<Vec<_>>()
                })
                .filter(|rec| {
                    rec.basis
                        .debts()
                        .sampled()
                        .any(|o| o == Owed::NetOverTolerance)
                })
                .count();
            assert_eq!(over, 0, "r {r}, joined {joined}");
        }
    }
}
