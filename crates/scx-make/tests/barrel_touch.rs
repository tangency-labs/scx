// Written for solidcorex. Apache-2.0.
//! A bar whose upright edges just touch a barrel's widest circle (row PF12600, issue #3281).
//!
//! The barrel stands on z, its side an arc of radius [`BEND`] about the middle, radius [`WIDE`] at
//! z = 0. A square bar round it has its upright edges [`WIDE`] from the axis. Each edge touches the
//! side in one point at z = 0, where the sections of the two walls beside it touch one another. The
//! point was taken 0.0098 along the edge, and the walk round a wall was refused; on the line where two
//! quarters of the barrel meet, one touch was told as a stretch 0.02 long.
#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::panic
)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Finding, Findings, Scope};
use scx_make::{Span, Turn, extrude, revolve};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};

const WIDE: f64 = 18.0;
const BEND: f64 = 26.0;
const HALF: f64 = 10.0;
const BAR: f64 = 15.0;

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

/// The barrel's radius at `z`.
fn radius(z: f64) -> f64 {
    WIDE - BEND + (BEND * BEND - z * z).sqrt()
}

/// The barrel, its seam `seam` degrees round from x.
fn barrel(seam: f64, doc: Document) -> Brep {
    let (s, c) = fmath::sin_cos(seam.to_radians());
    let out = Vec3::new(c, s, 0.0);
    let end = radius(HALF);
    let side = Segment::arc(
        p(WIDE - BEND, 0.0),
        p(end, -HALF),
        p(end, HALF),
        Sense::Forward,
    );
    let region = Region::new(
        vec![
            Segment::line(p(0.0, -HALF), p(end, -HALF)),
            side,
            Segment::line(p(end, HALF), p(0.0, HALF)),
            Segment::line(p(0.0, HALF), p(0.0, -HALF)),
        ],
        vec![],
        doc.resolution(),
    )
    .unwrap();
    let frame = Frame::new(Point3::ORIGIN, out.cross(Vec3::Z), out).unwrap();
    revolve(&region, &frame, Turn::Full, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// The bar, its upright edges `off` farther from the axis than the barrel's side.
fn bar(off: f64, doc: Document) -> Brep {
    let a = (WIDE + off) * core::f64::consts::FRAC_1_SQRT_2;
    let at = [p(a, a), p(-a, a), p(-a, -a), p(a, -a)];
    let sides = (0..4)
        .map(|i| Segment::line(at[i], at[(i + 1) % 4]))
        .collect();
    let region = Region::new(sides, vec![], doc.resolution()).unwrap();
    let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let span = Span {
        start: Length::from_mm(-BAR),
        end: Length::from_mm(BAR),
    };
    extrude(&region, &frame, span, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// The volumes of the barrel, the bar and their common part, by Simpson's rule over z: the barrel's
/// disc there, and the disc less its four segments past the bar's walls.
fn volumes() -> [f64; 3] {
    let a = WIDE * core::f64::consts::FRAC_1_SQRT_2;
    let disc = |z: f64| core::f64::consts::PI * radius(z) * radius(z);
    let common = |z: f64| {
        let r = radius(z);
        disc(z) - 4.0 * (r * r * fmath::acos(a / r) - a * (r * r - a * a).sqrt())
    };
    let n = 400;
    let step = 2.0 * HALF / f64::from(n);
    let sum = |f: &dyn Fn(f64) -> f64| {
        (0..=n)
            .map(|i| {
                let weight = if i == 0 || i == n {
                    1.0
                } else if i % 2 == 1 {
                    4.0
                } else {
                    2.0
                };
                weight * f(f64::from(i) * step - HALF)
            })
            .sum::<f64>()
            * step
            / 3.0
    };
    [sum(&disc), 4.0 * a * a * 2.0 * BAR, sum(&common)]
}

fn cut(a: &Brep, b: &Brep, op: BooleanOp, proofs: Proofs, doc: Document) -> (Brep, Findings) {
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = boolean(a, b, op, &mut cx)
        .unwrap_or_else(|e| panic!("{op:?} {proofs:?}: {e}"))
        .body;
    let found = scx_check::check(&body, &mut cx, Scope::Full).unwrap();
    (body, found)
}

fn volume(b: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-11).unwrap()).with_about(Point3::ORIGIN);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    mass(b, &spec, &mut scratch, &mut Budget::unlimited(), &stop)
        .unwrap()
        .volume
}

/// The places of `b`'s vertices on the bar's upright edges beside z = 0, by their z.
fn at_the_touches(b: &Brep) -> Vec<f64> {
    let on_an_edge = |q: Point3| (fmath::hypot(q.x, q.y) - WIDE).abs() < 1e-3 && q.z.abs() < 1.0;
    b.vertices()
        .map(|v| v.point())
        .filter(|&q| on_an_edge(q))
        .map(|q| q.z)
        .collect()
}

/// The common part and the join, the barrel's seam beside the touches and through one: the right
/// volume, a full check with no finding, and one vertex a touch, at the touch.
#[test]
fn a_bar_whose_edges_touch_a_barrel_is_met_and_joined() {
    let doc = Document::default();
    let [whole, block, common] = volumes();
    let b = bar(0.0, doc);
    for seam in [0.0, 45.0] {
        let a = barrel(seam, doc);
        for proofs in [Proofs::Sample, Proofs::Prove] {
            for (op, want) in [
                (BooleanOp::Intersect, common),
                (BooleanOp::Union, whole + block - common),
            ] {
                // the other order under Sample alone: the search is one for both kinds of proof
                let orders = if proofs == Proofs::Sample { 2 } else { 1 };
                for (x, y) in [(&a, &b), (&b, &a)].into_iter().take(orders) {
                    let (body, found) = cut(x, y, op, proofs, doc);
                    let tag = format!("{op:?} {proofs:?}, seam at {seam}");
                    let got = volume(&body);
                    assert!((got - want).abs() <= 1e-9 * want, "{tag}: {got} for {want}");
                    assert!(found.list.is_empty(), "{tag}: {found:?}");
                    // Prove leaves a pair of faces that touch beside the seam undecided
                    let sure = proofs == Proofs::Sample || seam == 0.0;
                    assert!(!sure || found.is_clean(), "{tag}: {found:?}");
                    let at = at_the_touches(&body);
                    assert_eq!(at.len(), 4, "{tag}: {at:?}");
                    assert!(at.iter().all(|z| z.abs() < 1e-6), "{tag}: {at:?}");
                }
            }
        }
    }
}

/// Either less the other: what is left touches itself at the four points alone.
#[test]
fn a_bar_whose_edges_touch_a_barrel_is_cut_either_way() {
    let doc = Document::default();
    let [whole, block, common] = volumes();
    let (a, b) = (barrel(0.0, doc), bar(0.0, doc));
    for (x, y, want) in [(&a, &b, whole - common), (&b, &a, block - common)] {
        let (body, found) = cut(x, y, BooleanOp::Subtract, Proofs::Sample, doc);
        let got = volume(&body);
        assert!((got - want).abs() <= 1e-9 * want, "{got} for {want}");
        let pinched = |f: &&Finding| matches!(f, Finding::VertexNotManifold { pieces: 2, .. });
        assert_eq!(found.list.iter().filter(pinched).count(), 4, "{found:?}");
        assert!(
            found
                .list
                .iter()
                .all(|f| pinched(&f) || matches!(f, Finding::ShellsTouch { .. })),
            "{found:?}"
        );
    }
}
