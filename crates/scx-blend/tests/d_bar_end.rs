// Written for solidcorex. Apache-2.0.
//! Row `PF8641`: both edges of a D-shaped bar's end rounded together, circle and
//! curvature-continuous sections alike. The smooth pair was refused (`blend_mitre`)
//! under Sample at most sizes: at the bar's upright edges the two rounds touch where their rails cross on the end
//! face, and a trace is not determined there. The pin builds them section by section
//! (703413f6a4, 7c231e143b), as scx builds circle rounds.
//!
//! **Truth**, from no kernel: the walls lean out by one angle `β` from square to the end face,
//! so at the height `h` over it both rounds stand one distance `x(h)` inside the end's outline,
//! and the bar's section there is the disc of radius `R - x` cut by the chord moved in by `x`: a
//! circular segment, whose area `A(x)` is closed form. The walls stand at `x = -h tan β`, so
//! the rounded bar has `∫ A(-h tan β) dh - ∫ (A(-h tan β) - A(x)) dh`. A circle section has
//! `x = m - r sin φ`, `h = r (1 - cos φ)`, `m` its feet's distance from the edge. The G2 section
//! between two planes has its feet at the same `m` and runs as `f(t)` of the way along one
//! face and `f(1-t)` along the other, `f = (1-t)^4 (1-w) / (((1-t)^3 + t^3)(1 - w (1-t)))`
//! (`scx_surface`'s form of order 2, written out), `w` the one weight at which it takes off the
//! circle's area. The pin's volumes of the straight bars stand within 1e-10 of it.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::FRAC_PI_2;

use scx_blend::{BlendAsk, BlendOptions, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Corner, Region, Segment};
use scx_surface::blend::{Fullness, Section, SmoothOrder};
use scx_taper::{Span, Taper, extrude};

/// The disc's radius.
const R: f64 = 10.0;

const G2: Section = Section::Smooth {
    order: SmoothOrder::G2,
    fullness: Fullness::EqualArea,
};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// A bar: an arc of `deg` degrees about the x axis and its chord at `z = 0`, drawn up to
/// `height`, its walls leaning out by `beta` radians.
#[derive(Clone, Copy)]
struct Bar {
    deg: f64,
    height: f64,
    beta: f64,
}

impl Bar {
    const fn straight(deg: f64, height: f64) -> Self {
        Self {
            deg,
            height,
            beta: 0.0,
        }
    }

    /// The chord's distance from the axis at `z = 0`.
    fn chord(self) -> f64 {
        R * fmath::cos(0.5 * self.deg.to_radians())
    }

    fn body(self) -> Brep {
        let doc = Document::default();
        let (c, s) = (self.chord(), R * fmath::sin(0.5 * self.deg.to_radians()));
        let (a, b) = (Point2::new(c, -s), Point2::new(c, s));
        let segs = vec![
            Segment::arc(Point2::new(0.0, 0.0), a, b, Sense::Forward),
            Segment::line(b, a),
        ];
        let region = Region::new(segs, vec![], doc.resolution()).unwrap();
        extrude(
            &region,
            &Frame::WORLD,
            Span::new(mm(0.0), mm(self.height)),
            Taper::new(-self.beta, Corner::Extend),
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body
    }
}

fn edge_at(body: &Brep, q: Point3) -> EdgeId {
    let mut best = (f64::INFINITY, None);
    for e in body.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            let d = (curve.point(interval.mid()) - q).length();
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    assert!(best.0 < 1e-9, "no edge at {q:?}");
    best.1.unwrap()
}

/// The bar's arc and chord at `z = 0` rounded in one call: a sound solid of six faces; its
/// volume.
fn rounded(bar: Bar, r: f64, section: Section, proofs: Proofs) -> f64 {
    let what = format!(
        "{} deg, {} out, r {r}, {section}, {proofs:?}",
        bar.deg, bar.beta
    );
    let at = [Point3::new(R, 0.0, 0.0), Point3::new(bar.chord(), 0.0, 0.0)];
    round_at(&bar.body(), at, r, section, proofs, &what)
}

/// The disc of radius 10 and height 20 cut by a chord with a Boolean, its arc from the x axis
/// to `deg` degrees; and the middles of its top's arc and chord.
fn cut_bar(deg: f64) -> (Brep, [Point3; 2]) {
    let half = 0.5 * deg.to_radians();
    let n = Vec3::new(fmath::cos(half), fmath::sin(half), 0.0);
    let side = Vec3::new(-n.y, n.x, 0.0);
    let c = R * fmath::cos(half);
    let up = Vec3::new(0.0, 0.0, 1.0);
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let disc = Frame::new(Point3::ORIGIN, up, -n).unwrap();
    let disc = scx_make::cylinder(&disc, mm(R), mm(20.0), &mut plain.cx(&doc)).unwrap();
    let block = Frame::new(Point3::ORIGIN + n * c + side * 20.0, up, -side).unwrap();
    let block =
        scx_make::block(&block, [mm(40.0), mm(40.0), mm(20.0)], &mut plain.cx(&doc)).unwrap();
    let body = boolean(
        &disc.body,
        &block.body,
        BooleanOp::Intersect,
        &mut plain.cx(&doc),
    )
    .unwrap()
    .body;
    let top = |d: f64| Point3::ORIGIN + n * d + up * 20.0;
    (body, [top(R), top(c)])
}

/// The edges through `at` rounded in one ask: a sound solid of six faces; its volume.
fn round_at(
    body: &Brep,
    at: [Point3; 2],
    r: f64,
    section: Section,
    proofs: Proofs,
    what: &str,
) -> f64 {
    let asks = [BlendAsk {
        edges: at.map(|q| edge_at(body, q)).to_vec(),
        size: Size::Radius(mm(r)),
        section,
    }];
    let doc = Document::with_resolution(body.resolution());
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let got = blend_with(body, &asks, &BlendOptions::default(), &mut cx)
        .unwrap_or_else(|e| panic!("{what}: {e:?}"))
        .done
        .body;
    let report = scx_check::check(&got, &mut cx, Scope::Full).unwrap();
    assert_eq!(report.class, Class::Solid, "{what}: {report:?}");
    // (a smooth pair's touch where the rails cross may stay undecided)
    assert!(report.list.is_empty(), "{what}: {report:?}");
    assert!(
        section != Section::Circle || report.is_clean(),
        "{what}: {report:?}"
    );
    assert_eq!(got.faces().count(), 6, "{what}");
    volume(
        &got,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &stop,
    )
    .unwrap()
    .value
}

/// `∫ f` over `[0, 1]` by Simpson's rule on 4000 intervals: past the smooth integrands'
/// rounding.
fn integral(f: impl Fn(f64) -> f64) -> f64 {
    let n = 4000_u32;
    let h = 1.0 / f64::from(n);
    let inner: f64 = (1..n)
        .map(|k| f(f64::from(k) * h) * if k % 2 == 0 { 2.0 } else { 4.0 })
        .sum();
    (f(0.0) + inner + f(1.0)) * h / 3.0
}

/// How far along its face a G2 section of weight `w` stands at `t`, of its foot's distance from
/// the edge: 1 at `t = 0`, 0 at `t = 1`; and its rate.
fn along(w: f64, t: f64) -> (f64, f64) {
    let s = 1.0 - t;
    let q = s * s * s + t * t * t;
    let (num, den) = (s * s * s * s * (1.0 - w), q * (1.0 - w * s));
    let dnum = -4.0 * s * s * s * (1.0 - w);
    let dden = 3.0 * (t * t - s * s) * (1.0 - w * s) + w * q;
    (num / den, (dnum * den - num * dden) / (den * den))
}

/// The section of radius 1 between the end and a wall leaning out by `beta`, a circle's or
/// the G2 one of a weight: `[x, h, dh/dt]` at `t` in `[0, 1]` from the end's foot to the wall's.
fn section_at(beta: f64, weight: Option<f64>, t: f64) -> [f64; 3] {
    let (sin, cos) = (fmath::sin(beta), fmath::cos(beta));
    let m = 1.0 / fmath::tan(0.5 * (FRAC_PI_2 + beta));
    if let Some(w) = weight {
        let ((f, _), (g, dg)) = (along(w, t), along(w, 1.0 - t));
        [m * (f - sin * g), m * cos * g, -m * cos * dg]
    } else {
        let turn = FRAC_PI_2 - beta;
        let phi = turn * t;
        [
            m - fmath::sin(phi),
            1.0 - fmath::cos(phi),
            turn * fmath::sin(phi),
        ]
    }
}

/// The weight at which the G2 section takes off the circle's area.
fn equal_area(beta: f64) -> f64 {
    let area = |weight: Option<f64>| {
        integral(|t| {
            let [x, h, dh] = section_at(beta, weight, t);
            (x + h * fmath::tan(beta)) * dh
        })
    };
    let circle = area(None);
    // the area falls as the weight rises
    let (mut lo, mut hi) = (-20.0, 0.99);
    assert!(area(Some(lo)) > circle && area(Some(hi)) < circle);
    for _ in 0..60 {
        let mid = 0.5 * (lo + hi);
        if area(Some(mid)) > circle {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    0.5 * (lo + hi)
}

/// The rounded bar's volume (module docs); `weight` the G2 section's, `None` a circle's.
fn truth(bar: Bar, r: f64, weight: Option<f64>) -> f64 {
    let c = bar.chord();
    let area = |x: f64| {
        let (rho, d) = (R - x, c + x);
        rho * rho * fmath::acos(d / rho) - d * (rho * rho - d * d).sqrt()
    };
    let lean = fmath::tan(bar.beta);
    let off = integral(|t| {
        let [x, h, dh] = section_at(bar.beta, weight, t);
        (area(-r * h * lean) - area(r * x)) * r * dh
    });
    bar.height * integral(|t| area(-bar.height * t * lean)) - off
}

fn holds(bar: Bar, sizes: &[f64], build: impl Fn(f64, Section, Proofs) -> f64) {
    let w = equal_area(bar.beta);
    // each round's face may stand off its round by the approximation tolerance: the rounds are
    // no wider than their arc of a quarter turn and the lean, and no longer than their edges
    let half = 0.5 * bar.deg.to_radians();
    let long = 2.0 * R * (half + fmath::sin(half));
    let within = Resolution::DEFAULT.approx().mm() * long * (FRAC_PI_2 + bar.beta.abs());
    let mut wrong = Vec::new();
    for &r in sizes {
        for (section, weight) in [(Section::Circle, None), (G2, Some(w))] {
            let want = truth(bar, r, weight);
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let off = build(r, section, proofs) - want;
                if off.is_nan() || off.abs() > within * r {
                    wrong.push((r, section, proofs, off));
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{} deg: {wrong:?}", bar.deg);
}

/// The bar as [`cut_bar`] builds it, held to its truth.
fn cut_holds(deg: f64, sizes: &[f64]) {
    let (body, at) = cut_bar(deg);
    holds(Bar::straight(deg, 20.0), sizes, |r, section, proofs| {
        let what = format!("cut {deg} deg, r {r}, {section}, {proofs:?}");
        round_at(&body, at, r, section, proofs, &what)
    });
}

/// The bar drawn, held to its truth.
fn drawn_holds(bar: Bar, sizes: &[f64]) {
    holds(bar, sizes, |r, section, proofs| {
        rounded(bar, r, section, proofs)
    });
}

#[test]
fn a_quarter_arc_and_its_chord_round_to_the_truth() {
    cut_holds(90.0, &[0.5, 1.1]);
}

#[test]
fn a_wide_arc_and_its_chord_round_to_the_truth() {
    cut_holds(135.0, &[1.0, 2.0]);
}

/// The pin's `curvature_rounds_of_an_arc_and_a_line_mitre_section_by_section`: half a disc,
/// the arc square to the straight edge.
#[test]
fn a_half_disc_s_arc_and_straight_edge_round_to_the_truth() {
    drawn_holds(Bar::straight(180.0, 10.0), &[2.0]);
}

/// Walls drafted 5 degrees out (a cone and a plane): one section on both still (the pin's
/// 7c231e143b).
#[test]
fn a_drafted_bar_s_arc_and_chord_round_to_the_truth() {
    let bar = Bar {
        beta: 5.0_f64.to_radians(),
        ..Bar::straight(135.0, 20.0)
    };
    drawn_holds(bar, &[1.0]);
}
