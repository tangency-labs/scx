// Written for solidcorex. Apache-2.0.
//! A boundary surface between two flat sheets one above the other, held tangent to both, folds
//! where the sheets are far apart (#2693). A tangent nobody gave a strength for is shortened
//! there; a strength given is kept or refused.
//!
//! The sheets' edges are one curve, so the surface is that curve moved in its own plane along
//! its normal by `off(v)` while it rises by `h (3 v^2 - 2 v^3)`: it folds where `off` reaches the
//! curve's radius of curvature. With G1 `off` is the cubic that starts and ends at 0 with the
//! tangents' lengths `h s`, `off = h (a v (1 - v)^2 + b v^2 (1 - v))`, `a` and `b` the
//! strengths, positive where the sheet's edge looks to the curve's right.
#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::disallowed_methods
)]

use std::sync::Arc;

use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::Scope;
use scx_curve::{Circle, Curve, Line};
use scx_make::{
    EndOrder, MIN_STRENGTH, PatchError, PatchRefusal, PatchSide, PatchUnsupported, STRENGTH_STEP,
};
use scx_mass::{RelAccuracy, area};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_planar::{Region, Segment};
use scx_surfacing::bridge::{
    BoundaryCurve, BoundaryFace, BridgeError, CurveSource, boundary_surface,
};

type Points = [[f64; 2]; 4];
/// Bends one way: its least radius of curvature is `121.5^2 / 480 = 30.75` at the middle.
const BOW: Points = [[0.0, -80.0], [80.0, -1.0], [80.0, 1.0], [0.0, 80.0]];
/// Bends one way and then, turned by half a turn, the other.
const WAVE: Points = [[0.0, -80.0], [80.0, -20.0], [-80.0, 20.0], [0.0, 80.0]];

/// A flat sheet at `z` beside the curve `c`: to its left (`side` -1) or its right (1).
fn sheet(c: &Points, side: f64, z: f64) -> Brep {
    let frame = Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
    sheet_in(c, side, frame)
}

/// [`sheet`] in the plane of `frame`.
fn sheet_in(c: &Points, side: f64, frame: Frame) -> Brep {
    let top = c[3][1];
    let doc = Document::default();
    let [p0, p1, p2, p3] = c.map(|[x, y]| Point2::new(x, y));
    let (far0, far1) = (
        Point2::new(2.5 * top * side, top),
        Point2::new(2.5 * top * side, -top),
    );
    let around = vec![
        Segment::cubic(p0, p1, p2, p3),
        Segment::line(p3, far0),
        Segment::line(far0, far1),
        Segment::line(far1, p0),
    ];
    let region = Region::new(around, vec![], doc.resolution()).unwrap();
    scx_make::sheet(&[region], &frame, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

fn at(c: &Points, t: f64) -> [f64; 2] {
    let s = 1.0 - t;
    let w = [s * s * s, 3.0 * s * s * t, 3.0 * s * t * t, t * t * t];
    [0, 1].map(|k| c.iter().zip(w).map(|(p, w)| p[k] * w).sum())
}

fn edge_of(b: &Brep, c: &Points, z: f64) -> EdgeId {
    let [x, y] = at(c, 0.5);
    edge_at(b, Point3::new(x, y, z))
}

/// The edge whose middle is at `mid`.
fn edge_at(b: &Brep, mid: Point3) -> EdgeId {
    b.edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                curve.point(interval.mid()).distance(mid) < 1e-6
            }
            EdgeShape::Collapsed => false,
        })
        .unwrap()
        .id()
}

/// Two sheets `h` apart beside `c`, on the sides `sides`, and how they are held.
struct Case {
    c: Points,
    h: f64,
    sides: [f64; 2],
    order: EndOrder,
    strengths: [Option<f64>; 2],
}

impl Case {
    const fn new(c: Points, h: f64, sides: [f64; 2], order: EndOrder) -> Self {
        Self {
            c,
            h,
            sides,
            order,
            strengths: [None; 2],
        }
    }

    fn curves(&self) -> [BoundaryCurve; 2] {
        [0, 1].map(|k| {
            let z = if k == 0 { 0.0 } else { self.h };
            let body = sheet(&self.c, self.sides[k], z);
            BoundaryCurve {
                source: CurveSource::Edge {
                    edge: edge_of(&body, &self.c, z),
                    body,
                },
                order: self.order,
                strength: self.strengths[k],
            }
        })
    }

    fn made(&self) -> Result<(BoundaryFace, f64), BridgeError> {
        built(&self.curves())
    }

    /// By hand with G1 at the strengths `s`: the area, and the least of the factor the curve's
    /// length changes by where it is moved, negative where the surface folds.
    fn hand(&self, s: [f64; 2], n: usize) -> (f64, f64) {
        let c = &self.c;
        let d = |t: f64| {
            let s = 1.0 - t;
            let w = [3.0 * s * s, 6.0 * s * t, 3.0 * t * t];
            [0, 1].map(|k| (0..3).map(|i| (c[i + 1][k] - c[i][k]) * w[i]).sum::<f64>())
        };
        let dd = |t: f64| {
            [0, 1].map(|k| {
                let e = |i: usize| c[i + 1][k] - c[i][k];
                6.0 * ((1.0 - t) * (e(1) - e(0)) + t * (e(2) - e(1)))
            })
        };
        // a sheet to the left looks to the right
        let (a, b) = (-self.sides[0] * s[0], -self.sides[1] * s[1]);
        let (mut sum, mut least) = (0.0, f64::INFINITY);
        let step = |i: usize| (i as f64 + 0.5) / n as f64;
        for t in (0..n).map(step) {
            let ([dx, dy], [ex, ey]) = (d(t), dd(t));
            let speed = dx.hypot(dy);
            let bend = (dx * ey - dy * ex) / (speed * speed * speed);
            for v in (0..n).map(step) {
                let w = 1.0 - v;
                let off = self.h * (a * v * w * w + b * v * v * w);
                let across = self.h * (a * w * (1.0 - 3.0 * v) + b * v * (2.0 - 3.0 * v));
                let up = self.h * 6.0 * v * w;
                let factor = 1.0 + off * bend;
                least = least.min(factor);
                sum += speed * factor.abs() * across.hypot(up);
            }
        }
        (sum / (n * n) as f64, least)
    }

    /// The largest strength by hand that doesn't fold, at the ends `ends`, the others at 1.
    fn largest(&self, ends: [bool; 2]) -> f64 {
        let (mut lo, mut hi) = (0.0, 1.0);
        for _ in 0..16 {
            let mid = f64::midpoint(lo, hi);
            let s = ends.map(|e| if e { mid } else { 1.0 });
            if self.hand(s, 400).1 > 0.0 {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        lo
    }
}

fn built(u: &[BoundaryCurve]) -> Result<(BoundaryFace, f64), BridgeError> {
    let doc = Document::default();
    let made = boundary_surface(u, &[], &mut PlainCx::new().cx(&doc))?;
    let check = scx_check::check(&made.body, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    assert!(check.list.is_empty(), "{:?}", check.list);
    let size = area(
        &made.body,
        RelAccuracy::new(1e-7).unwrap(),
        &mut Scratch::new(),
        &mut Budget::new(u64::MAX),
        &Stop::new(),
    )
    .unwrap()
    .value;
    Ok((made.faces, size))
}

/// Asserts that `case` comes out with the shortened tangents by hand at the ends `ends`, and the
/// same with its two sides given in the other order.
fn shortened(case: &Case, ends: [bool; 2]) {
    let (face, size) = case.made().unwrap();
    assert_eq!(face.unfolded, Some(true));
    let want = case.largest(ends);
    for (got, end) in face.shortened.iter().zip(ends) {
        assert_eq!(got.is_some(), end, "{:?}", face.shortened);
        if let Some(got) = got {
            assert!(
                (got - want).abs() < 2.0 * STRENGTH_STEP,
                "{got}, by hand {want}"
            );
        }
    }
    let (hand, _) = case.hand(face.shortened.map(|s| s.unwrap_or(1.0)), 1500);
    assert!((size - hand).abs() < 1e-4 * hand, "{size}, by hand {hand}");

    let [a, b] = case.curves();
    let (turned, other) = built(&[b, a]).unwrap();
    let [s, t] = turned.shortened;
    for (x, y) in face.shortened.iter().zip([t, s]) {
        assert!(
            (x.unwrap_or(1.0) - y.unwrap_or(1.0)).abs() < 1e-9,
            "{:?} and {:?} the other way",
            face.shortened,
            turned.shortened
        );
    }
    assert!((size - other).abs() < 1e-7 * size, "{size} and {other}");
}

fn refused(case: &Case) -> (usize, f64, f64) {
    match case.made() {
        Err(BridgeError::Patch(PatchError::Refused(PatchRefusal::StrengthFolds {
            curve,
            strength,
            largest,
        }))) => (curve, strength, largest),
        other => panic!("not a fold: {other:?}"),
    }
}

/// By hand the bow folds from `30.75 * 18 / sqrt(3) = 319.6` mm with G1. With G2 it does from
/// 159.8 mm. Below that nothing is shortened, and a strength of 1 given makes the same surface.
#[test]
fn below_the_first_fold_nothing_changes() {
    for (h, order) in [
        (300.0, EndOrder::G1),
        (319.0, EndOrder::G1),
        (159.0, EndOrder::G2),
    ] {
        let mut case = Case::new(BOW, h, [-1.0, 1.0], order);
        let (face, size) = case.made().unwrap();
        assert_eq!(face.shortened, [None; 2], "{h}");
        assert_eq!(face.unfolded, Some(true), "{h}");
        if order == EndOrder::G1 {
            let (hand, least) = case.hand([1.0; 2], 1500);
            assert!(least > 0.0);
            assert!((size - hand).abs() < 1e-5 * hand, "{h}: {size}, not {hand}");
        }
        case.strengths = [Some(1.0); 2];
        assert_eq!(case.made().unwrap().1.to_bits(), size.to_bits(), "{h}");
    }
}

/// Above it only the tangent at the upper sheet is shortened: there the surface moves towards
/// the side the curve bends to.
#[test]
fn only_the_end_that_folds_is_shortened() {
    for h in [320.0, 400.0, 600.0] {
        shortened(&Case::new(BOW, h, [-1.0, 1.0], EndOrder::G1), [false, true]);
    }
    for h in [160.0, 300.0] {
        let case = Case::new(BOW, h, [-1.0, 1.0], EndOrder::G2);
        let (face, _) = case.made().unwrap();
        let [lower, upper] = face.shortened;
        assert_eq!(lower, None, "{h}");
        assert!(upper.unwrap() < 1.0, "{h}");
        assert_eq!(face.unfolded, Some(true), "{h}");
    }
}

/// The wave bends both ways, so its surface folds beside both sheets, at each as much as at the
/// other.
#[test]
fn both_ends_are_shortened_where_both_fold() {
    for h in [400.0, 600.0] {
        shortened(&Case::new(WAVE, h, [-1.0, 1.0], EndOrder::G1), [true; 2]);
    }
}

/// With both sheets on one side the surface bulges out between them, `off = h v (1 - v)`: from
/// `4 * 30.75 = 123` mm it folds in the middle, which is both tangents' doing.
#[test]
fn a_fold_in_the_middle_shortens_both() {
    let below = Case::new(BOW, 122.0, [1.0, 1.0], EndOrder::G1);
    assert_eq!(below.made().unwrap().0.shortened, [None; 2]);
    for h in [124.0, 200.0] {
        shortened(&Case::new(BOW, h, [1.0, 1.0], EndOrder::G1), [true; 2]);
    }
}

/// The bow at `z` as a curve of its own; at a degree above 3, times the weight `1 + t / 10`, which
/// leaves it where it is.
fn bow_at(z: f64, degree: usize) -> BoundaryCurve {
    let point = |[x, y]: [f64; 2]| [x, y, z];
    let (points, weights) = if degree == 3 {
        (BOW.map(point).to_vec(), None)
    } else {
        let part = |j: usize| [(4 - j) as f64 / 4.0, 1.1 * j as f64 / 4.0];
        let before = |j: usize| BOW[j.saturating_sub(1)];
        let points = (0..=4).map(|j| {
            let [a, b] = part(j);
            let (p, q) = (BOW[j.min(3)], before(j));
            point([0, 1].map(|k| (a * p[k] + b * q[k]) / (a + b)))
        });
        let weights = (0..=4).map(|j| part(j).iter().sum()).collect();
        (points.collect(), Some(weights))
    };
    let n = points.len() - 1;
    let knots = [vec![0.0; n + 1], vec![1.0; n + 1]].concat();
    let curve = NurbsCurve::new(KnotVector::new(n, knots).unwrap(), points, weights).unwrap();
    let curve = curve.elevate(degree - n).unwrap();
    BoundaryCurve {
        source: CurveSource::Side(PatchSide::new(
            Curve::Nurbs(Arc::new(curve)),
            Extent1d::new(0.0, 1.0).unwrap(),
        )),
        order: EndOrder::G0,
        strength: None,
    }
}

/// Held at the lower sheet alone the surface is moved by `off = h s v (1 - v)`, so at a height of
/// 200 it folds from a strength of `4 * 30.75 / 200 = 0.615`. Under the same curve written at a degree
/// too high for the fold check to be read, the surface is made as before: the full check doesn't name
/// this fold, and the result says that it isn't decided.
#[test]
fn a_surface_of_too_high_a_degree_is_not_decided() {
    let of = |h: f64, degree: usize| {
        let [lower, _] = Case::new(BOW, h, [1.0, 1.0], EndOrder::G1).curves();
        built(&[lower, bow_at(h, degree)]).unwrap().0
    };
    let most = 4.0 * 30.754_687_5 / 200.0;
    for (h, degree, shown) in [(120.0, 3, true), (120.0, 20, false), (200.0, 20, false)] {
        let face = of(h, degree);
        assert_eq!(face.shortened, [None; 2], "{h}, degree {degree}");
        assert_eq!(face.unfolded, Some(shown), "{h}, degree {degree}");
    }
    let face = of(200.0, 3);
    let [Some(got), None] = face.shortened else {
        panic!("{:?}", face.shortened);
    };
    assert!((got - most).abs() < 0.002, "{got}, by hand {most}");
    assert_eq!(face.unfolded, Some(true));
}

/// A strength above 1 under a curve of such a degree can't be checked, and is refused as not proved.
#[test]
fn a_strength_above_1_at_too_high_a_degree_is_not_proved() {
    let mut case = Case::new(BOW, 20.0, [1.0, 1.0], EndOrder::G1);
    case.strengths = [Some(1.2), None];
    let [lower, _] = case.curves();
    let r = built(&[lower, bow_at(20.0, 20)]);
    assert!(
        matches!(
            r,
            Err(BridgeError::Patch(PatchError::Unsupported(
                PatchUnsupported::StrengthNotProved { curve: 0, .. }
            )))
        ),
        "{r:?}"
    );
    let [lower, _] = case.curves();
    assert!(built(&[lower, bow_at(20.0, 3)]).is_ok());
}

/// The size changes nothing: at a tenth and at ten times it the bow starts to fold at a tenth and
/// at ten times the height, and is shortened to the same strengths.
#[test]
fn the_size_changes_nothing() {
    let of = |size: f64, h: f64| {
        let c = BOW.map(|p| p.map(|x| x * size));
        let case = Case::new(c, h * size, [-1.0, 1.0], EndOrder::G1);
        case.made().unwrap().0.shortened
    };
    let [_, one] = of(1.0, 400.0);
    for size in [0.1, 10.0] {
        assert_eq!(of(size, 319.0), [None; 2], "{size}");
        let [lower, upper] = of(size, 400.0);
        assert_eq!(lower, None, "{size}");
        assert!(
            (upper.unwrap() - one.unwrap()).abs() < 2.0 * STRENGTH_STEP,
            "{size}: {upper:?}, not {one:?}"
        );
    }
}

/// A shortened surface is one the full check has nothing against ([`built`]), also where it is
/// shown regular at a strength the check still calls folded: a wave 8 long, 7.5 high, held G2.
#[test]
fn a_shortened_surface_passes_the_full_check() {
    let c = WAVE.map(|p| p.map(|x| 0.05 * x));
    let mut case = Case::new(c, 7.5, [1.0, -1.0], EndOrder::G2);
    case.strengths = [Some(0.4), None];
    let (face, _) = case.made().unwrap();
    let [None, Some(upper)] = face.shortened else {
        panic!("{:?}", face.shortened);
    };
    assert!(upper < 1.0, "{upper}");
    assert_eq!(face.unfolded, Some(true));
}

/// Two sheets beside one bow, the upper sheet on edge: the surface folds at any one strength of both ends,
/// and not where the upper tangent alone is short. That end is the one a refusal names, or the one
/// shortened, in either order.
#[test]
fn the_end_that_helps_alone_is_found() {
    let bow: Points = [[0.0, -80.0], [-60.0, -30.0], [-60.0, 30.0], [0.0, 80.0]];
    let upright = Frame::new(Point3::new(0.0, 0.0, 400.0), -Vec3::X, Vec3::Z).unwrap();
    let curves = |strength: Option<f64>| {
        let flat = sheet(&bow, -1.0, 0.0);
        let up = sheet_in(&bow, -1.0, upright);
        let mid = upright.to_world(Point3::new(-45.0, 0.0, 0.0));
        let lower = edge_of(&flat, &bow, 0.0);
        let upper = edge_at(&up, mid);
        [(flat, lower, EndOrder::G1), (up, upper, EndOrder::G2)].map(|(body, edge, order)| {
            BoundaryCurve {
                source: CurveSource::Edge { body, edge },
                order,
                strength,
            }
        })
    };
    let [a, b] = curves(None);
    let (face, size) = built(&[a.clone(), b.clone()]).unwrap();
    let [None, Some(upper)] = face.shortened else {
        panic!("{:?}", face.shortened);
    };
    let (turned, other) = built(&[b, a]).unwrap();
    let [Some(same), None] = turned.shortened else {
        panic!("{:?}", turned.shortened);
    };
    assert!((upper - same).abs() < 1e-9, "{upper} and {same}");
    assert!((size - other).abs() < 1e-7 * size, "{size} and {other}");

    let r = built(&curves(Some(1.0)));
    let Err(BridgeError::Patch(PatchError::Refused(PatchRefusal::StrengthFolds {
        curve: 1,
        largest,
        ..
    }))) = r
    else {
        panic!("{r:?}");
    };
    let [a, mut b] = curves(Some(1.0));
    b.strength = Some(largest);
    assert_eq!(built(&[a, b]).unwrap().0.shortened, [None; 2]);
}

/// The straight edge along x at y = 80 of the sheet to the left of the bow, 200 long, the sheet
/// at y < 80.
fn straight(order: EndOrder, strength: Option<f64>) -> BoundaryCurve {
    let body = sheet(&BOW, -1.0, 0.0);
    let side = Point3::new(-100.0, 80.0, 0.0);
    let edge = body
        .edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                curve.point(interval.mid()).distance(side) < 1e-6
            }
            EdgeShape::Collapsed => false,
        })
        .unwrap()
        .id();
    BoundaryCurve {
        source: CurveSource::Edge { body, edge },
        order,
        strength,
    }
}

fn free_curve(curve: Curve, over: Extent1d) -> BoundaryCurve {
    BoundaryCurve {
        source: CurveSource::Side(PatchSide::new(curve, over)),
        order: EndOrder::G0,
        strength: None,
    }
}

/// To a line that lies over the sheet itself the surface leaves the edge outwards and has to turn
/// back in its own plane, at any strength: refused, no strength fits.
#[test]
fn a_surface_that_folds_at_any_strength_is_refused() {
    let back = Line::new(Point3::new(-180.0, 30.0, 0.0), Vec3::X * 160.0).unwrap();
    for strength in [None, Some(1.0), Some(0.5)] {
        let line = free_curve(Curve::Line(back), Extent1d::new(0.0, 1.0).unwrap());
        let r = built(&[straight(EndOrder::G1, strength), line]);
        let Err(BridgeError::Patch(PatchError::Refused(PatchRefusal::StrengthFolds {
            curve: 0,
            strength: named,
            largest,
        }))) = r
        else {
            panic!("{strength:?}: {r:?}");
        };
        assert_eq!(named.to_bits(), strength.unwrap_or(1.0).to_bits());
        assert_eq!(largest.to_bits(), 0.0_f64.to_bits(), "{strength:?}");
    }
}

/// The edge at `y = at` of the flat sheet from `y0` to `y1`, 200 long.
fn strip(y0: f64, y1: f64, at: f64, strength: Option<f64>) -> BoundaryCurve {
    let doc = Document::default();
    let corners =
        [(-200.0, y0), (0.0, y0), (0.0, y1), (-200.0, y1)].map(|(x, y)| Point2::new(x, y));
    let around = (0..4)
        .map(|k| Segment::line(corners[k], corners[(k + 1) % 4]))
        .collect();
    let frame = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let region = Region::new(around, vec![], doc.resolution()).unwrap();
    let body = scx_make::sheet(&[region], &frame, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let mid = Point3::new(-100.0, at, 0.0);
    let edge = body
        .edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                curve.point(interval.mid()).distance(mid) < 1e-6
            }
            EdgeShape::Collapsed => false,
        })
        .unwrap()
        .id();
    BoundaryCurve {
        source: CurveSource::Edge { body, edge },
        order: EndOrder::G1,
        strength,
    }
}

/// The surface leaves the first sheet at y = 80 onwards, and has to go past the second one's
/// edge at y = 200 and back to it, at any strength. That is the second curve's fold, also where
/// the first has a strength given.
#[test]
fn the_curve_that_folds_is_named() {
    for strength in [None, Some(1.0), Some(0.3)] {
        let r = built(&[
            strip(0.0, 80.0, 80.0, strength),
            strip(150.0, 200.0, 200.0, None),
        ]);
        let Err(BridgeError::Patch(PatchError::Refused(PatchRefusal::StrengthFolds {
            curve,
            strength: named,
            largest,
        }))) = r
        else {
            panic!("{strength:?}: {r:?}");
        };
        assert_eq!(curve, 1, "{strength:?}");
        assert_eq!(named.to_bits(), 1.0_f64.to_bits(), "{strength:?}");
        assert_eq!(largest.to_bits(), 0.0_f64.to_bits(), "{strength:?}");
    }
}

/// From a sheet's straight edge, 200 long, to an arc of 40 degrees and radius 6 the surface
/// bends round tightly, but it doesn't fold: nothing is shortened, a strength given is taken.
#[test]
fn a_tight_bend_is_no_fold() {
    let frame = Frame::new(Point3::new(0.0, 0.0, 15.0), Vec3::Z, Vec3::X).unwrap();
    let arc = Circle::new(frame, Length::from_mm(6.0), Sense::Forward).unwrap();
    let over = Extent1d::new(-0.35, 0.35).unwrap();
    for order in [EndOrder::G1, EndOrder::G2] {
        let [free, given] = [None, Some(1.0)].map(|strength| {
            let top = free_curve(Curve::Circle(arc), over);
            built(&[straight(order, strength), top]).unwrap()
        });
        assert_eq!(free.0.shortened, [None; 2]);
        assert_eq!(free.1.to_bits(), given.1.to_bits());
    }
}

/// A strength given is kept: at the end that doesn't fold the other is shortened as before, at
/// the end that folds it is refused with the largest that fits.
#[test]
fn a_strength_given_is_kept_or_refused() {
    let mut case = Case::new(BOW, 600.0, [-1.0, 1.0], EndOrder::G1);
    let free = case.made().unwrap();
    case.strengths = [Some(1.0), None];
    let kept = case.made().unwrap();
    assert_eq!(kept.0.shortened, free.0.shortened);
    assert_eq!(kept.1.to_bits(), free.1.to_bits());

    case.strengths = [None, Some(1.0)];
    let (curve, strength, largest) = refused(&case);
    assert_eq!((curve, strength.to_bits()), (1, 1.0_f64.to_bits()));
    assert_eq!(Some(largest), free.0.shortened[1]);
    // that strength given builds, one a little larger doesn't
    case.strengths = [None, Some(largest)];
    assert_eq!(case.made().unwrap().0.shortened, [None; 2]);
    case.strengths = [None, Some(largest + 3.0 * STRENGTH_STEP)];
    assert_eq!(refused(&case).0, 1);
    case.strengths = [None, Some(MIN_STRENGTH)];
    assert!(case.made().is_ok());
}

/// Where both ends fold, the strength a refusal names for one fits with the other brought down to
/// it: a user who follows the message gets the surface, whether the other was given or not.
#[test]
fn the_strength_named_fits_where_both_ends_fold() {
    for h in [400.0, 600.0] {
        let mut case = Case::new(WAVE, h, [-1.0, 1.0], EndOrder::G1);
        let want = case.largest([true; 2]);
        for given in [[Some(1.0), None], [None, Some(1.0)], [Some(1.0); 2]] {
            case.strengths = given;
            let (curve, strength, largest) = refused(&case);
            assert_eq!(strength.to_bits(), 1.0_f64.to_bits());
            assert!(given[curve].is_some(), "{given:?}: curve {curve}");
            assert!(
                (largest - want).abs() < 2.0 * STRENGTH_STEP,
                "{given:?}: {largest}, by hand {want}"
            );
            case.strengths = given.map(|s| s.map(|_| largest));
            let (face, _) = case.made().unwrap();
            assert_eq!(face.unfolded, Some(true), "{given:?}");
        }
    }
}

/// A stop goes up as a stop, not as a fold: from the reading of the curves, which comes first, or
/// from the patch. A stop during the shortening is tested in `scx-make`'s `across.rs`.
#[test]
fn a_stop_is_a_stop() {
    let case = Case::new(BOW, 600.0, [-1.0, 1.0], EndOrder::G1);
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let stop = Stop::new();
    stop.set();
    let mut cx = plain.cx(&doc);
    cx.stop = &stop;
    let r = boundary_surface(&case.curves(), &[], &mut cx);
    assert!(
        matches!(
            r,
            Err(BridgeError::Stopped(_) | BridgeError::Patch(PatchError::Stopped))
        ),
        "{:?}",
        r.map(|m| m.faces)
    );
}

/// A budget that ends during the shortening goes up as spent, not as a fold: twice the budget the
/// surface below its first fold needs isn't enough for one that is shortened, and any that is
/// enough gives the same surface.
#[test]
fn a_spent_budget_is_no_fold() {
    let run = |height: f64, limit: u64| {
        let case = Case::new(BOW, height, [-1.0, 1.0], EndOrder::G1);
        let doc = Document::default();
        let mut plain = PlainCx::with_budget(limit);
        match boundary_surface(&case.curves(), &[], &mut plain.cx(&doc)) {
            Ok(made) => Some(made.faces.shortened),
            Err(BridgeError::Exhausted(_) | BridgeError::Patch(PatchError::Exhausted(_))) => None,
            Err(e) => panic!("{height} at {limit}: {e}"),
        }
    };
    let least = |height: f64| {
        (0..50)
            .map(|k| 1_u64 << k)
            .find(|&limit| run(height, limit).is_some())
            .unwrap()
    };
    let (plain, short) = (least(300.0), least(600.0));
    assert!(short > 2 * plain, "{short} against {plain}");
    assert_eq!(run(600.0, 2 * plain), None);
    assert_eq!(run(600.0, short), run(600.0, u64::MAX));
}
