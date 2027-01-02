// Written for solidcorex. Apache-2.0.
//! A boundary surface runs through its curves by their lengths (#2841), so it does not depend on
//! how a curve is written: in one piece or in several, or with other weights. Sheets are compared
//! with their closed form, `(1 - v) b(u) + v t(u) + (1 - u) l(v) + u r(v)` less the bilinear map of
//! the corners, with `u` and `v` the shares of the sides' lengths.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::FRAC_PI_2;
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape};
use scx_check::Scope;
use scx_curve::{Circle, Curve, Line};
use scx_make::{Bound, EndOrder, Made, PatchError, PatchRefusal, PatchSide, chain_side, face};
use scx_mass::{RelAccuracy, area};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath::{asin, cos, hypot, sin};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_stitch::{Want, open_edges, stitch};
use scx_surface::certificate::SpanBound;
use scx_surface::{Cylinder, Surface};
use scx_surfacing::bridge::{
    BoundaryCurve, BoundaryFace, BridgeError, CurveSource, boundary_surface,
};
use std::sync::Arc;

/// The document's resolution, which a refitted curve stays within.
const ZONE: f64 = 1e-5;
/// The arch 20 wide and 5 high: radius 12.5.
const R: f64 = 12.5;

/// A curve by its share of its length.
type Law = Arc<dyn Fn(f64) -> Point3 + Send + Sync>;

/// A side as written, and what it is.
#[derive(Clone)]
struct Given {
    side: PatchSide,
    law: Law,
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn ext(a: f64, b: f64) -> Extent1d {
    Extent1d::new(a, b).unwrap()
}

fn doc() -> Document {
    Document::default()
}

/// The arc of radius `r` from `-half` to `half` either side of the top, over the chord whose
/// middle is `mid`, running along `way` (X or Y), in pieces that end at the shares `cuts`.
fn arc(mid: Point3, way: Vec3, r: f64, half: f64, cuts: &[f64]) -> Given {
    let o = mid - Vec3::Z * (r * cos(half));
    let frame = Frame::new(o, Vec3::Z.cross(way), Vec3::Z).unwrap();
    let circle = Circle::new(frame, Length::from_mm(r), Sense::Forward).unwrap();
    let mut at = vec![0.0];
    at.extend_from_slice(cuts);
    at.push(1.0);
    // each piece on a parameter of its own from 0 to 1, whatever its length
    let on = |t: f64, r: f64| (o + Vec3::Z * (r * cos(t)) + way * (r * sin(t))).to_array();
    let pieces: Vec<PatchSide> = at
        .windows(2)
        .map(|w| {
            let [a, b] = [w[0], w[1]].map(|s| -half + 2.0 * half * s);
            let c = cos((b - a) / 2.0);
            let kv = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
            let poles = vec![on(a, r), on((a + b) / 2.0, r / c), on(b, r)];
            let n = NurbsCurve::new(kv, poles, Some(vec![1.0, c, 1.0])).unwrap();
            PatchSide::new(Curve::Nurbs(Arc::new(n)), ext(0.0, 1.0))
        })
        .collect();
    let side = if cuts.is_empty() {
        PatchSide::new(Curve::Circle(circle), ext(-half, half))
    } else {
        chain_side(&pieces, &doc()).unwrap()
    };
    let law = move |s: f64| {
        let t = -half + 2.0 * half * s;
        o + Vec3::Z * (r * cos(t)) + way * (r * sin(t))
    };
    Given {
        side,
        law: Arc::new(law),
    }
}

/// The arch along X at `y`.
fn arch(y: f64, cuts: &[f64]) -> Given {
    arc(p(0.0, y, 0.0), Vec3::X, R, asin(0.8), cuts)
}

fn line(a: Point3, b: Point3) -> Given {
    Given {
        side: PatchSide::new(Curve::Line(Line::new(a, b - a).unwrap()), ext(0.0, 1.0)),
        law: Arc::new(move |s| a.lerp(b, s)),
    }
}

/// The cubic of `poles`, its parameter moved by the weights `k^i` (1: none), the same points.
fn cubic(poles: [Point3; 4], k: f64) -> Given {
    const N: usize = 40_000;
    let kv = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let weights = vec![1.0, k, k * k, k * k * k];
    let c = NurbsCurve::new(kv, poles.map(Point3::to_array).to_vec(), Some(weights)).unwrap();
    let at = move |t: f64| {
        let q = |a: Point3, b: Point3| a.lerp(b, t);
        let [a, b, c, d] = poles;
        let (ab, bc, cd) = (q(a, b), q(b, c), q(c, d));
        q(q(ab, bc), q(bc, cd))
    };
    // the lengths of 40,000 chords
    let mut sum = vec![0.0];
    for i in 0..N {
        let step = at(i as f64 / N as f64).distance(at((i + 1) as f64 / N as f64));
        sum.push(sum[i] + step);
    }
    let law = move |s: f64| {
        let want = s * sum[N];
        let i = sum.partition_point(|x| *x <= want).clamp(1, N) - 1;
        at((i as f64 + (want - sum[i]) / (sum[i + 1] - sum[i])) / N as f64)
    };
    Given {
        side: PatchSide::new(Curve::Nurbs(Arc::new(c)), ext(0.0, 1.0)),
        law: Arc::new(law),
    }
}

fn curves(sides: &[&Given]) -> Vec<BoundaryCurve> {
    sides
        .iter()
        .map(|g| BoundaryCurve {
            source: CurveSource::Side(g.side.clone()),
            order: EndOrder::G0,
            strength: None,
        })
        .collect()
}

fn made(u: &[&Given], v: &[&Given]) -> Made<BoundaryFace> {
    let out = boundary_surface(&curves(u), &curves(v), &mut PlainCx::new().cx(&doc()))
        .unwrap_or_else(|e| panic!("boundary surface: {e:?}"));
    let report = scx_check::check(&out.body, &mut PlainCx::new().cx(&doc()), Scope::Full).unwrap();
    assert!(report.is_clean(), "{report:?}");
    // the fit's error is stated, and at most half the resolution
    match out.faces.off {
        Some(SpanBound::Bounded(x)) => assert!(x.mm() <= 0.5 * ZONE, "off by {}", x.mm()),
        other => panic!("no error stated: {other:?}"),
    }
    out
}

fn area_of(b: &Brep) -> f64 {
    let to = RelAccuracy::new(1e-10).unwrap();
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    area(b, to, &mut scratch, &mut budget, &Stop::new())
        .unwrap()
        .value
}

/// The furthest any of 41 by 41 points of the sheet is from the closed form at the same shares.
fn off_closed_form(m: &Made<BoundaryFace>, [b, t]: [&Given; 2], [l, r]: [&Given; 2]) -> f64 {
    let Surface::Nurbs(s) = m.body.face(m.faces.face).unwrap().surface() else {
        panic!("no net");
    };
    let mut worst: f64 = 0.0;
    for i in 0..=40 {
        for j in 0..=40 {
            let (u, v) = (f64::from(i) / 40.0, f64::from(j) / 40.0);
            let rows = (b.law)(u).lerp((t.law)(u), v);
            let cols = (l.law)(v).lerp((r.law)(v), u);
            let ends = (b.law)(0.0)
                .lerp((b.law)(1.0), u)
                .lerp((t.law)(0.0).lerp((t.law)(1.0), u), v);
            let want = rows + (cols - ends);
            let got = Surface::Nurbs(s.clone()).point(Point2::new(u, v));
            worst = worst.max(got.distance(want));
        }
    }
    worst
}

/// The two lines at the arches' ends.
fn feet() -> [Given; 2] {
    [-10.0, 10.0].map(|x| line(p(x, 0.0, 0.0), p(x, 20.0, 0.0)))
}

/// 20 by the arch's length, `25 asin(0.8)`.
fn arches_area() -> f64 {
    500.0 * asin(0.8)
}

#[test]
fn a_sheet_between_two_arches_does_not_depend_on_their_pieces() {
    assert!((arches_area() - 463.647_609).abs() < 1e-6);
    let [l, r] = feet();
    let whole = arch(0.0, &[]);
    for cuts in [
        &[][..],
        &[0.5],
        &[0.3],
        &[0.7],
        &[0.1],
        &[0.02],
        &[0.1, 0.35, 0.9],
    ] {
        let far = arch(20.0, cuts);
        for (b, t) in [(&whole, &far), (&far, &whole)] {
            for (u, v) in [
                (vec![b, t], vec![&l, &r]),
                (vec![&l, &r], vec![b, t]),
                (vec![b, t], vec![]),
            ] {
                let m = made(&u, &v);
                let a = area_of(&m.body);
                // a sheet within the zone of the cylinder, sampled far finer than it waves
                assert!((a - arches_area()).abs() < 1e-3, "{cuts:?}: {a}");
            }
        }
    }
}

#[test]
fn both_arches_in_the_same_pieces_stay_exact() {
    let [l, r] = feet();
    for cuts in [&[][..], &[0.3], &[0.1, 0.35, 0.9]] {
        let (b, t) = (arch(0.0, cuts), arch(20.0, cuts));
        let m = made(&[&b, &t], &[&l, &r]);
        assert!((area_of(&m.body) - arches_area()).abs() < 1e-7);
        let Some(SpanBound::Bounded(off)) = m.faces.off else {
            panic!("no bound");
        };
        assert!(off.mm() < 1e-9, "{}", off.mm());
        let Surface::Nurbs(s) = m.body.face(m.faces.face).unwrap().surface() else {
            panic!("no net");
        };
        assert!(s.weights().is_some(), "the arcs' own rational form");
    }
}

#[test]
fn an_arch_opposite_a_line_runs_by_its_length() {
    let [l, r] = feet();
    let t = line(p(-10.0, 20.0, 0.0), p(10.0, 20.0, 0.0));
    for cuts in [&[][..], &[0.5], &[0.2]] {
        let b = arch(0.0, cuts);
        let m = made(&[&b, &t], &[&l, &r]);
        let off = off_closed_form(&m, [&b, &t], [&l, &r]);
        assert!(off < 2.0 * ZONE, "{cuts:?}: {off}");
    }
}

#[test]
fn four_curved_sides_written_two_ways_are_one_sheet() {
    // arches of radius 12.5 and 26 along X, of radius 14.5 and 26 along Y
    let half = |r: f64| asin(10.0 / r);
    let side = |mid, way, r: f64, cuts: &[f64]| arc(mid, way, r, half(r), cuts);
    let sheet = |c: [&[f64]; 4]| {
        let b = side(p(0.0, 0.0, 0.0), Vec3::X, R, c[0]);
        let t = side(p(0.0, 20.0, 0.0), Vec3::X, 26.0, c[1]);
        let l = side(p(-10.0, 10.0, 0.0), Vec3::Y, 14.5, c[2]);
        let r = side(p(10.0, 10.0, 0.0), Vec3::Y, 26.0, c[3]);
        let m = made(&[&b, &t], &[&l, &r]);
        let off = off_closed_form(&m, [&b, &t], [&l, &r]);
        assert!(off < 3.0 * ZONE, "{c:?}: {off}");
        area_of(&m.body)
    };
    let one = sheet([&[], &[], &[], &[]]);
    for c in [
        [&[0.3][..], &[], &[], &[]],
        [&[0.3], &[0.3], &[], &[]],
        [&[0.1], &[0.6], &[0.25], &[0.9]],
    ] {
        let a = sheet(c);
        assert!((a - one).abs() < 1e-3, "{c:?}: {a} against {one}");
    }
}

#[test]
fn a_cubic_side_with_other_weights_is_the_same_side() {
    // a square of 10 whose one side is a cubic with its inner poles near one end
    let poles = [
        p(0.0, 0.0, 0.0),
        p(0.5, 0.0, 3.0),
        p(1.5, 0.0, 4.0),
        p(10.0, 0.0, 0.0),
    ];
    let t = line(p(0.0, 10.0, 0.0), p(10.0, 10.0, 0.0));
    let l = line(p(0.0, 0.0, 0.0), p(0.0, 10.0, 0.0));
    let r = line(p(10.0, 0.0, 0.0), p(10.0, 10.0, 0.0));
    for k in [1.0, 0.5, 3.0] {
        let b = cubic(poles, k);
        let m = made(&[&b, &t], &[&l, &r]);
        let off = off_closed_form(&m, [&b, &t], [&l, &r]);
        assert!(off < 2.0 * ZONE, "{k}: {off}");
    }
}

#[test]
fn a_network_and_a_curve_across_do_not_depend_on_the_pieces() {
    // three arches of radius 12.5, 20 and 12.5 over 20, and arcs of radius 26 across them
    let row = |y: f64, r: f64, cuts: &[f64]| arc(p(0.0, y, 0.0), Vec3::X, r, asin(10.0 / r), cuts);
    let col = |x: f64, cuts: &[f64]| arc(p(x, 10.0, 0.0), Vec3::Y, 26.0, asin(10.0 / 26.0), cuts);
    let net = |c: [&[f64]; 3], across: bool| {
        // the middle row stands on the columns' tops
        let top = 26.0 - (26.0_f64 * 26.0 - 100.0).sqrt();
        let half = asin(0.5);
        let mid = arc(p(0.0, 10.0, top), Vec3::X, 20.0, half, c[1]);
        let rows = [row(0.0, R, c[0]), mid, row(20.0, R, &[])];
        let cols = [col(-10.0, c[2]), col(10.0, &[])];
        let rows: Vec<&Given> = rows.iter().collect();
        let cols: Vec<&Given> = cols.iter().take(if across { 1 } else { 2 }).collect();
        area_of(&made(&rows, &cols).body)
    };
    for across in [false, true] {
        let one = net([&[], &[], &[]], across);
        for c in [[&[0.3][..], &[], &[]], [&[0.1], &[0.6], &[0.25]]] {
            let a = net(c, across);
            assert!((a - one).abs() < 1e-3, "{across} {c:?}: {a} against {one}");
        }
    }
}

/// Two circles of radius 10 and four arcs across them that bulge 5 outward at the quarters. The
/// arcs' periodic cubic through the unit vectors at the quarters is `0.6875 (1, 1)` between two of
/// them (its slopes there are 0 and 1.5 a quarter), so the tube's radius is 10 + 5 x 0.972 there.
#[test]
fn a_tube_with_bulging_curves_across_runs_by_length() {
    let ring = |z: f64, turn: f64| {
        let from = Vec3::X * cos(turn) + Vec3::Y * sin(turn);
        let f = Frame::new(p(0.0, 0.0, z), Vec3::Z, from).unwrap();
        let c = Circle::new(f, Length::from_mm(10.0), Sense::Forward).unwrap();
        let side = PatchSide::new(Curve::Circle(c), ext(0.0, core::f64::consts::TAU));
        Given {
            side,
            law: Arc::new(|_| Point3::ORIGIN),
        }
    };
    let across = |d: Vec3| {
        let half = asin(0.8);
        let o = p(0.0, 0.0, 10.0) + d * (10.0 - R * cos(half));
        let f = Frame::new(o, d.cross(Vec3::Z), d).unwrap();
        let c = Circle::new(f, Length::from_mm(R), Sense::Forward).unwrap();
        Given {
            side: PatchSide::new(Curve::Circle(c), ext(-half, half)),
            law: Arc::new(|_| Point3::ORIGIN),
        }
    };
    let arcs = [Vec3::X, Vec3::Y, -Vec3::X, -Vec3::Y].map(across);
    // the rings' own starts anywhere round them
    for (low, high) in [(0.0, 0.0), (0.37, 1.37), (0.6131, 0.0), (1.37, 0.6131)] {
        let rings = [ring(0.0, low), ring(20.0, high)];
        let m = made(
            &rings.iter().collect::<Vec<_>>(),
            &arcs.iter().collect::<Vec<_>>(),
        );
        let surface = m.body.face(m.faces.face).unwrap().surface();
        let want = 10.0 + 5.0 * 0.6875 * core::f64::consts::SQRT_2;
        for u in [0.125, 0.375, 0.625, 0.875] {
            let q = surface.point(Point2::new(u, 0.5));
            assert!((hypot(q.x, q.y) - want).abs() < 2.0 * ZONE, "{u}: {q:?}");
        }
    }
}

/// A quarter of a pipe of radius 10, 20 long, its rim held G1 against a line 15 above it: the
/// rim's arc is refitted, and the sheet still joins the pipe at the document's resolution. One
/// body of two faces and one shared edge, clean, whose record covers the sheet's stated error.
#[test]
fn a_refitted_sheet_joins_the_pipe_it_was_held_on() {
    let r = 10.0;
    let up = Frame::new(p(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let wall = Cylinder::new(up, Length::from_mm(r), Sense::Forward).unwrap();
    // the cylinder's `u` is the arc length at every quarter
    let quarter = Extent2d::from_intervals(ext(0.0, r * FRAC_PI_2), ext(0.0, 20.0));
    let pipe = face(
        &Surface::Cylinder(wall),
        &Bound::Box(quarter),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let on_rim = |e: &EdgeShape| {
        let EdgeShape::Curve { curve, interval } = e else {
            return false;
        };
        (0..=20).all(|i| {
            let q = curve
                .point(interval.min() + (interval.max() - interval.min()) * f64::from(i) / 20.0);
            hypot(hypot(q.x, q.y) - r, q.z - 20.0) <= ZONE
        })
    };
    let edge = pipe.edges().find(|e| on_rim(e.shape())).unwrap().id();
    let rim = BoundaryCurve {
        source: CurveSource::Edge {
            body: pipe.clone(),
            edge,
        },
        order: EndOrder::G1,
        strength: None,
    };
    let above = line(p(6.0, 0.0, 35.0), p(0.0, 6.0, 35.0));
    let top = curves(&[&above]).remove(0);
    let sheet = boundary_surface(&[rim, top], &[], &mut PlainCx::new().cx(&doc())).unwrap();
    let Some(SpanBound::Bounded(off)) = sheet.faces.off else {
        panic!("no error stated: {:?}", sheet.faces.off);
    };
    // a fit, and not the arc's own form, which is kept to rounding
    assert!(
        1e-9 < off.mm() && off.mm() <= 0.5 * ZONE,
        "off by {}",
        off.mm()
    );

    let joined = stitch(
        &[&pipe, &sheet.body],
        Want::Sheets,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let body = joined.done.body;
    assert_eq!(body.faces().len(), 2);
    // four edges each, one of them shared
    assert_eq!(body.edges().count(), 7);
    assert_eq!(open_edges(&body).len(), 6);
    let shared = body.edges().find(|e| on_rim(e.shape())).unwrap();
    // no record: within the resolution
    let covers = shared.accuracy().map_or(ZONE, |a| a.acc.length().mm());
    assert!(off.mm() <= covers, "{} against {covers}", off.mm());
    let report = scx_check::check(&body, &mut PlainCx::new().cx(&doc()), Scope::Full).unwrap();
    assert!(report.is_clean(), "{report:?}");
}

/// A side of these homogeneous Bezier poles.
fn bezier(poles: &[[f64; 4]]) -> PatchSide {
    let n = poles.len() - 1;
    let mut knots = vec![0.0; n + 1];
    knots.extend(vec![1.0; n + 1]);
    let points = poles
        .iter()
        .map(|h| [h[0] / h[3], h[1] / h[3], h[2] / h[3]]);
    let weights = poles.iter().map(|h| h[3]).collect();
    let kv = KnotVector::new(n, knots).unwrap();
    let c = NurbsCurve::new(kv, points.collect(), Some(weights)).unwrap();
    PatchSide::new(Curve::Nurbs(Arc::new(c)), ext(0.0, 1.0))
}

/// The line from `a` to `b` as a cubic over `1 + k u (1 - u)`: the line's point at every `u`.
fn weighted(a: Point3, b: Point3, k: f64) -> Given {
    let w = 1.0 + k / 3.0;
    let q = |f: f64, w: f64| {
        let p = a.lerp(b, f);
        [p.x * w, p.y * w, p.z * w, w]
    };
    let f = 1.0 / (3.0 + k);
    Given {
        side: bezier(&[q(0.0, 1.0), q(f, w), q(1.0 - f, w), q(1.0, 1.0)]),
        law: line(a, b).law,
    }
}

/// The arch at `y`, `up` 1 or hanging (-1), as one quadratic times `1 + k u (1 - u)`.
fn one_piece(y: f64, up: f64, k: f64) -> PatchSide {
    let c = 0.6; // the cosine of half its angle
    let arch = [
        [-10.0, y, 0.0, 1.0],
        [0.0, y * c, up * (R / c - 7.5) * c, c],
        [10.0, y, 0.0, 1.0],
    ];
    if k == 0.0 {
        return bezier(&arch);
    }
    let factor = [1.0, 1.0 + 0.5 * k, 1.0];
    let two = [1.0, 2.0, 1.0];
    let mut poles = vec![[0.0; 4]; 5];
    for (i, h) in arch.iter().enumerate() {
        for (j, f) in factor.iter().enumerate() {
            let share = two[i] * two[j] / [1.0, 4.0, 6.0, 4.0, 1.0][i + j];
            for (o, x) in poles[i + j].iter_mut().zip(h) {
                *o += share * f * x;
            }
        }
    }
    bezier(&poles)
}

fn given(side: PatchSide) -> Given {
    Given {
        side,
        law: Arc::new(|_| Point3::ORIGIN),
    }
}

/// The same curve drawn the other way.
fn reversed(g: &Given) -> Given {
    let over = g.side.interval;
    let law = g.law.clone();
    Given {
        side: PatchSide::new(g.side.curve.reversed(), ext(-over.max(), -over.min())),
        law: Arc::new(move |s| law(1.0 - s)),
    }
}

/// The height of the arch over its chord at `x`.
fn height(x: f64) -> f64 {
    (R * R - x * x).sqrt() - 7.5
}

/// The furthest any of 33 by 33 points of the sheet is from the height `z(x, y)`.
fn off_height(m: &Made<BoundaryFace>, z: impl Fn(f64, f64) -> f64) -> f64 {
    let s = m.body.face(m.faces.face).unwrap().surface();
    let mut worst: f64 = 0.0;
    for i in 0..=32 {
        for j in 0..=32 {
            let q = s.point(Point2::new(f64::from(i) / 32.0, f64::from(j) / 32.0));
            worst = worst.max((q.z - z(q.x, q.y)).abs());
        }
    }
    worst
}

#[test]
fn a_line_with_weights_of_its_own_changes_nothing_inside_the_sheet() {
    let (b, t) = (arch(0.0, &[]), arch(20.0, &[]));
    for k in [3.0, 1.0, -0.5] {
        let l = weighted(p(-10.0, 0.0, 0.0), p(-10.0, 20.0, 0.0), k);
        let r = line(p(10.0, 0.0, 0.0), p(10.0, 20.0, 0.0));
        let back = reversed(&l);
        let mid = arch(10.0, &[]);
        for (u, v) in [
            (vec![&b, &t], vec![&l, &r]),
            (vec![&b, &t], vec![&r, &l]),
            (vec![&t, &b], vec![&back, &r]),
            (vec![&l, &r], vec![&b, &t]),
            (vec![&r, &back], vec![&b, &t]),
            // a network, and one line across the arches
            (vec![&b, &mid, &t], vec![&l, &r]),
            (vec![&b, &t], vec![&back]),
        ] {
            let m = made(&u, &v);
            let off = off_height(&m, |x, _| height(x));
            assert!(off < 1e-9, "{k}, {} by {}: {off}", u.len(), v.len());
            assert!((area_of(&m.body) - arches_area()).abs() < 1e-7);
        }
    }
}

#[test]
fn a_line_opposite_an_arch_may_carry_any_weights() {
    let [l, r] = feet();
    let b = arch(0.0, &[]);
    let (from, to) = (p(-10.0, 20.0, 0.0), p(10.0, 20.0, 0.0));
    let plain = area_of(&made(&[&b, &line(from, to)], &[&l, &r]).body);
    // the even line of weights 1, 2, 3
    let thirds = Given {
        side: bezier(&[
            [-10.0, 20.0, 0.0, 1.0],
            [-10.0, 40.0, 0.0, 2.0],
            [30.0, 60.0, 0.0, 3.0],
        ]),
        law: line(from, to).law,
    };
    let mut tops = vec![thirds];
    tops.extend([3.0, 1.0, -0.5].map(|k| weighted(from, to, k)));
    for t in &tops {
        for t in [t.clone(), reversed(t)] {
            for (u, v) in [
                (vec![&b, &t], vec![&l, &r]),
                (vec![&t, &b], vec![&l, &r]),
                (vec![&l, &r], vec![&b, &t]),
            ] {
                let m = made(&u, &v);
                assert!((area_of(&m.body) - plain).abs() < 1e-6);
                // the ruled sheet between the arch and the line, at equal shares
                let half = asin(0.8);
                let off = off_height(&m, |x, y| {
                    // x = (1 - v) 12.5 sin(a) + v 10 a / half, solved for a
                    let v = y / 20.0;
                    let (mut lo, mut hi) = (-half, half);
                    for _ in 0..60 {
                        let a = 0.5 * (lo + hi);
                        if (1.0 - v) * R * sin(a) + v * 10.0 * a / half < x {
                            lo = a;
                        } else {
                            hi = a;
                        }
                    }
                    (1.0 - v) * (R * cos(lo) - 7.5)
                });
                assert!(off < 2.0 * ZONE, "{off}");
            }
        }
    }
}

/// An arch, the same one hanging, and the arch again: the sheet's height is the arch's times the
/// parabola across that is 1, -1 and 1 there. A factor on one row's weights changes no point of it.
#[test]
fn rows_of_unlike_weights_blend_as_their_points() {
    let [l, r] = feet();
    let across = |y: f64| {
        let v = y / 20.0;
        1.0 - 8.0 * v * (1.0 - v)
    };
    for ks in [[0.0; 3], [0.0, 3.0, 0.0], [3.0, 0.0, 0.0], [2.0; 3]] {
        let rows = [(0.0, 1.0), (10.0, -1.0), (20.0, 1.0)];
        let rows = [0, 1, 2].map(|i| given(one_piece(rows[i].0, rows[i].1, ks[i])));
        let u: Vec<&Given> = rows.iter().collect();
        for v in [vec![&l, &r], vec![]] {
            let m = made(&u, &v);
            let off = off_height(&m, |x, y| height(x) * across(y));
            let alike = ks[0] == ks[1];
            let most = if alike { 1e-9 } else { 2.0 * ZONE };
            assert!(off < most, "{ks:?}, {} across: {off}", v.len());
        }
    }
}

/// Two arches with an arc over their tops: the sheet's height is the arch's and the arc's rise.
#[test]
fn one_bulging_curve_across_is_carried_whole_to_the_sides() {
    let r = 26.0;
    let half = asin(10.0 / r);
    let over = arc(p(0.0, 10.0, 5.0), Vec3::Y, r, half, &[]);
    for k in [0.0, 3.0] {
        let (b, t) = (
            given(one_piece(0.0, 1.0, 0.0)),
            given(one_piece(20.0, 1.0, k)),
        );
        for (u, v) in [(vec![&b, &t], vec![&over]), (vec![&over], vec![&t, &b])] {
            let m = made(&u, &v);
            let off = off_height(&m, |x, y| {
                let d = y - 10.0;
                height(x) + (r * r - d * d).sqrt() - r * cos(half)
            });
            assert!(off < 2.0 * ZONE, "{k}: {off}");
        }
    }
}

/// A smooth side of `n` spans over the feet's ends, uneven along x.
fn long_side(y: f64, n: usize) -> Given {
    let mut knots = vec![0.0; 3];
    knots.extend((0..=n).map(|i| i as f64 / n as f64));
    knots.extend(vec![1.0; 3]);
    let kv = KnotVector::new(3, knots).unwrap();
    let count = n + 3;
    let points = (0..count)
        .map(|i| {
            let s = i as f64 / (count - 1) as f64;
            [-10.0 + 20.0 * s * (0.5 + 0.5 * s), y, 8.0 * s * (1.0 - s)]
        })
        .collect();
    let c = NurbsCurve::new(kv, points, None).unwrap();
    given(PatchSide::new(Curve::Nurbs(Arc::new(c)), ext(0.0, 1.0)))
}

/// The boundary surface on a grant of `limit`, and what was charged.
fn granted(
    u: &[&Given],
    v: &[&Given],
    limit: u64,
    stop: &Stop,
) -> (Result<Made<BoundaryFace>, BridgeError>, u64) {
    let (doc, settings) = (doc(), Settings::default().with_budget(limit));
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
    let made = boundary_surface(&curves(u), &curves(v), &mut cx);
    (made, scratch.charged())
}

fn kind(made: Result<Made<BoundaryFace>, BridgeError>) -> Option<ErrorKind> {
    made.err().map(|e| e.kind())
}

#[test]
fn a_grant_one_short_runs_out_and_a_stop_is_a_stop() {
    let [l, r] = feet();
    let (b, t) = (
        arch(0.0, &[]),
        line(p(-10.0, 20.0, 0.0), p(10.0, 20.0, 0.0)),
    );
    let mid = arch(10.0, &[0.3]);
    let far = arch(20.0, &[]);
    let k = weighted(p(-10.0, 0.0, 0.0), p(-10.0, 20.0, 0.0), 3.0);
    let ring = |z: f64| {
        let frame = Frame::new(p(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
        let c = Circle::new(frame, Length::from_mm(10.0), Sense::Forward).unwrap();
        given(PatchSide::new(Curve::Circle(c), ext(0.0, 4.0 * FRAC_PI_2)))
    };
    let (low, high) = (ring(0.0), ring(20.0));
    let flat = line(p(-10.0, 0.0, 0.0), p(10.0, 0.0, 0.0));
    for (u, v) in [
        (vec![&b, &t], vec![&l, &r]),
        (vec![&b, &far], vec![&k, &r]),
        (vec![&b, &mid, &far], vec![&l, &r]),
        (vec![&b, &mid, &far], vec![]),
        (vec![&b, &mid, &far], vec![&l]),
        (vec![&low, &high], vec![]),
        (vec![&flat, &t], vec![&l, &r]),
    ] {
        let name = format!("{} by {}", u.len(), v.len());
        let go = Stop::new();
        let (made, cost) = granted(&u, &v, u64::MAX, &go);
        assert!(made.is_ok() && cost > 0, "{name}: {:?}", made.err());
        assert_eq!(kind(granted(&u, &v, cost, &go).0), None, "{name}, {cost}");
        for less in [cost - 1, cost / 2, 1, 0] {
            let got = kind(granted(&u, &v, less, &go).0);
            assert_eq!(got, Some(ErrorKind::Exhausted), "{name}: {less} of {cost}");
        }
        let stop = Stop::new();
        stop.set();
        let got = kind(granted(&u, &v, u64::MAX, &stop).0);
        assert_eq!(got, Some(ErrorKind::Cancelled), "{name}");
    }
}

#[test]
fn long_sides_are_paid_for_and_stopped() {
    let [l, r] = feet();
    let top = line(p(-10.0, 20.0, 0.0), p(10.0, 20.0, 0.0));
    let go = Stop::new();
    let cost = |n: usize| {
        let b = long_side(0.0, n);
        let (made, cost) = granted(&[&b, &top], &[&l, &r], u64::MAX, &go);
        assert!(made.is_ok(), "{n}: {:?}", made.err());
        cost
    };
    // four times the spans cost no more than four times as much, not sixteen
    let (one, four) = (cost(500), cost(2000));
    assert!(four > one && four < 5 * one, "{one}, {four}");
    // two long sides on one grid: a small grant ends it, and so does a stop on the way
    let (b, t) = (long_side(0.0, 8000), long_side(20.0, 8000));
    let got = kind(granted(&[&b, &t], &[&l, &r], 20_000, &go).0);
    assert_eq!(got, Some(ErrorKind::Exhausted));
    let stop = Stop::new();
    let got = std::thread::scope(|s| {
        s.spawn(|| {
            std::thread::sleep(std::time::Duration::from_millis(20));
            stop.set();
        });
        kind(granted(&[&b, &t], &[&l, &r], u64::MAX, &stop).0)
    });
    assert_eq!(got, Some(ErrorKind::Cancelled));
    // more spans than a refit may hold are refused before one is tried
    let b = long_side(0.0, 8193);
    let got = granted(&[&b, &top], &[&l, &r], u64::MAX, &go);
    assert!(
        matches!(
            got.0,
            Err(BridgeError::Patch(PatchError::Refused(
                PatchRefusal::PastTolerance { .. }
            )))
        ),
        "{:?}",
        got.0.err()
    );
}

/// Three arches, the lines at their feet and a line `d` over their tops. Written alike the arches
/// stay exact and the sheet is held to the resolution; with one in unlike pieces they are refitted
/// and it is held to half. A line further off than the resolution crosses nothing.
#[test]
fn a_line_that_just_misses_the_arches_is_held_to_the_stated_limit() {
    let [l, r] = feet();
    let net = |d: f64, cuts: &[f64]| {
        let rows = [arch(0.0, &[]), arch(10.0, cuts), arch(20.0, &[])];
        let top = line(p(0.0, 0.0, 5.0 + d), p(0.0, 20.0, 5.0 + d));
        let u: Vec<&Given> = rows.iter().collect();
        granted(&u, &[&l, &top, &r], u64::MAX, &Stop::new()).0
    };
    for (cuts, limit) in [(&[][..], ZONE), (&[0.3][..], 0.5 * ZONE)] {
        for d in [0.0, 5e-6, 9.5e-6] {
            let m = net(d, cuts).unwrap_or_else(|e| panic!("{cuts:?}, {d}: {e:?}"));
            let Some(SpanBound::Bounded(off)) = m.faces.off else {
                panic!("no bound");
            };
            // split between the curves the miss is half on each
            assert!(
                off.mm() >= 0.5 * d && off.mm() <= limit,
                "{d}: {}",
                off.mm()
            );
            let cx = &mut PlainCx::new();
            let report = scx_check::check(&m.body, &mut cx.cx(&doc()), Scope::Full).unwrap();
            assert!(report.is_clean(), "{cuts:?}, {d}: {report:?}");
        }
        for d in [1.05e-5, 1.5e-5] {
            let got = net(d, cuts);
            assert!(
                matches!(
                    got,
                    Err(BridgeError::Patch(PatchError::Refused(
                        PatchRefusal::Crossings { count: 0, .. }
                    )))
                ),
                "{cuts:?}, {d}: {:?}",
                got.err()
            );
        }
    }
}

/// The arch at `y` as one quadratic whose parameter `t` is taken as `q t / (1 - t + q t)`.
fn rushing(y: f64, q: f64) -> Given {
    given(bezier(&[
        [-10.0, y, 0.0, 1.0],
        [0.0, 0.6 * y * q, 8.0 * q, 0.6 * q],
        [10.0 * q * q, y * q * q, 0.0, q * q],
    ]))
}

/// Two arches with an arc over them, in the middle and off it, the arches' parameters bunched at
/// one end or the other: the same arcs, so the same sheet, at every point.
#[test]
fn arches_whose_parameters_bunch_make_the_same_sheet() {
    let r = 26.0;
    for x in [-8.0, 0.0, 3.0] {
        let over = arc(p(x, 10.0, height(x)), Vec3::Y, r, asin(10.0 / r), &[]);
        let back = reversed(&over);
        for q in [1.0, 2.0, 10.0, 100.0, 500.0] {
            let (b, t) = (rushing(0.0, q), rushing(20.0, 1.0 / q));
            for (u, v) in [
                (vec![&b, &t], vec![&over]),
                (vec![&over], vec![&b, &t]),
                (vec![&b, &t], vec![&back]),
                (vec![&t, &b], vec![&over]),
            ] {
                let m = made(&u, &v);
                let off = off_height(&m, |x, y| {
                    let d = y - 10.0;
                    height(x) + (r * r - d * d).sqrt() - 24.0
                });
                assert!(off < 1e-6, "{q} at {x}, {} by {}: {off}", u.len(), v.len());
            }
        }
    }
}

/// So do they between lines, and one of them against a line.
#[test]
fn a_bunched_arch_between_lines_is_the_same_arch() {
    let [l, r] = feet();
    let top = line(p(-10.0, 20.0, 0.0), p(10.0, 20.0, 0.0));
    let plain = area_of(&made(&[&arch(0.0, &[]), &top], &[&l, &r]).body);
    for q in [100.0, 500.0] {
        let b = rushing(0.0, q);
        let m = made(&[&b, &rushing(20.0, 1.0 / q)], &[&l, &r]);
        let off = off_height(&m, |x, _| height(x));
        assert!(off < 1e-6, "{q}: {off}");
        let a = area_of(&made(&[&b, &top], &[&l, &r]).body);
        assert!((a - plain).abs() < 1e-4, "{q}: {a} against {plain}");
    }
}

/// A stop or a small grant ends the work before long curves are read.
#[test]
fn long_curves_are_not_read_unpaid() {
    let [l, r] = feet();
    let (b, t) = (long_side(0.0, 32_000), long_side(20.0, 32_000));
    let stop = Stop::new();
    stop.set();
    let (got, cost) = granted(&[&b, &t], &[&l, &r], u64::MAX, &stop);
    assert_eq!((kind(got), cost), (Some(ErrorKind::Cancelled), 0));
    let (got, cost) = granted(&[&b, &t], &[&l, &r], 100, &Stop::new());
    assert_eq!(kind(got), Some(ErrorKind::Exhausted));
    // nothing is charged past the reading of the first curve
    let first = 2 * (32_003_u64 + 32_007).div_ceil(16);
    assert!(cost <= first, "{cost}");
}
