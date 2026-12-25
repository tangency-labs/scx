// Written for solidcorex. Apache-2.0.
//! PF7662: an end round beside a narrow flat strip that runs on smoothly into a curved side,
//! and an upright's round that ends on a rounded side's own contact line.
//!
//! **The strip plate.** An outline of the lines from `(0, 0)` to the end `x = 38 + 0.8 w`, up
//! the end to a flat strip `w` wide that leans back at 3 in 4 to `(38, 20)`, a cubic that leaves
//! there along the strip and arrives at `(0, 29)` level, and the line down; 10 high. The side's
//! two top edges are rounded by 2, then the end's top edge by 2 with its tangent chain, the end
//! arc and the upright.
//!
//! **Truth.** All the rounds have the radius `r = 2`, so the solid at the depth `r - s` under the
//! top is its outline `D` moved in by `d = r - sqrt(r² - s²)`, `D` the outline with the
//! upright's corner rounded by `r`. Moving in takes `L d - θ d² / 2`, `L` the length of the
//! rounded stretch of `D` and `θ` its turning, a quarter turn (both its ends are square to the
//! plate's sharp sides). Over `s` from 0 to `r` that is
//! `(1 - π/4) r² L - (5/3 - π/2) r³ θ / 2`.
//!
//! **The two-part plate.** A plate under `z = 0` whose side is an arc of radius 25, its top
//! edge rounded by 2, with a plate 10 high standing on all of the flat that is left. The upright
//! between the upper side and the end meets the rounded side at its contact line, an arc.
//! **Truth.** The upright stands on the flat `z = 0`, so its round takes 10 times the corner
//! between the end, the arc of radius 23 and the round's own arc.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic,
    clippy::disallowed_methods
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, InsertError, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_make::Span;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

const MODES: [Proofs; 2] = [Proofs::Sample, Proofs::Prove];

fn with_cx<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The outline `segs` swept from `z0` to `z1`.
fn swept(segs: Vec<Segment>, z0: f64, z1: f64) -> Brep {
    let span = Span::new(Length::from_mm(z0), Length::from_mm(z1));
    with_cx(Proofs::Prove, |cx| {
        let region = Region::new(segs, vec![], cx.doc.resolution()).unwrap();
        scx_make::extrude(&region, &Frame::WORLD, span, cx)
            .unwrap()
            .body
    })
}

/// The edge of `b` whose middle is nearest `p`.
fn edge_at(b: &Brep, p: [f64; 3]) -> EdgeId {
    let p = Point3::new(p[0], p[1], p[2]);
    let off = |shape: &EdgeShape| match shape {
        EdgeShape::Curve { curve, interval } => (curve.point(interval.mid()) - p).length(),
        EdgeShape::Collapsed => f64::INFINITY,
    };
    b.edges()
        .min_by(|a, b| off(a.shape()).total_cmp(&off(b.shape())))
        .unwrap()
        .id()
}

fn round(proofs: Proofs, b: &Brep, edges: &[EdgeId], r: f64) -> Result<Brep, InsertError> {
    let ask = BlendAsk {
        edges: edges.to_vec(),
        size: Size::Radius(Length::from_mm(r)),
        section: Section::Circle,
    };
    with_cx(proofs, |cx| blend(b, &[ask], cx)).map(|m| m.done.body)
}

fn vol(b: &Brep) -> f64 {
    let rel = RelAccuracy::new(1e-11).unwrap();
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    volume(b, rel, &mut scratch, &mut budget, &Stop::new())
        .unwrap()
        .value
}

fn assert_solid(b: &Brep, what: &str) {
    let found = with_cx(Proofs::Prove, |cx| scx_check::check(b, cx, Scope::Full)).unwrap();
    assert!(found.is_clean(), "{what}: {found:?}");
    assert_eq!(found.class, Class::Solid, "{what}");
}

const R: f64 = 2.0;

/// The cubic side's poles, from the strip to the plate's sharp side.
const POLES: [[f64; 2]; 4] = [[38.0, 20.0], [26.0, 29.0], [13.0, 29.0], [0.0, 29.0]];

fn strip_plate(w: f64) -> Brep {
    let p = Point2::new;
    let e = p(38.0 + 0.8 * w, 20.0 - 0.6 * w);
    let [a, b, c, d] = POLES.map(|q| p(q[0], q[1]));
    let segs = vec![
        Segment::line(p(0.0, 0.0), p(e.x, 0.0)),
        Segment::line(p(e.x, 0.0), e),
        Segment::line(e, a),
        Segment::cubic(a, b, c, d),
        Segment::line(d, p(0.0, 0.0)),
    ];
    swept(segs, 0.0, 10.0)
}

/// The strip plate with its side's two top edges rounded.
fn side_rounded(proofs: Proofs, w: f64) -> Brep {
    let b = strip_plate(w);
    let m = |i: usize| {
        let [a, b, c, d] = POLES.map(|q| q[i]);
        (a + 3.0 * b + 3.0 * c + d) / 8.0
    };
    let edges = [
        edge_at(&b, [m(0), m(1), 10.0]),
        edge_at(&b, [38.0 + 0.4 * w, 20.0 - 0.3 * w, 10.0]),
    ];
    round(proofs, &b, &edges, R).unwrap_or_else(|e| panic!("side, w {w}: {e}"))
}

/// Rounds the end's top edge, the end arc and the upright.
fn end_rounded(proofs: Proofs, b: &Brep, w: f64) -> Result<Brep, InsertError> {
    let (x, y) = (38.0 + 0.8 * w, 20.0 - 0.6 * w);
    // the end arc: the round's quarter section, 1/0.8 as long across the leaning strip
    let q = R * (1.0 - 0.5_f64.sqrt());
    let edges = [
        edge_at(b, [x, 0.5 * (y - R / 0.8), 10.0]),
        edge_at(b, [x, y - q / 0.8, 10.0 - q]),
        edge_at(b, [x, y, 4.0]),
    ];
    round(proofs, b, &edges, R)
}

/// The cubic's length, and the area between it and `y = 0`, by Simpson's rule.
fn cubic_length_and_area() -> (f64, f64) {
    let at = |t: f64| {
        let u = 1.0 - t;
        let [a, b, c, d] = POLES;
        let value = |i: usize| {
            u * u * u * a[i] + 3.0 * u * u * t * b[i] + 3.0 * u * t * t * c[i] + t * t * t * d[i]
        };
        let slope = |i: usize| {
            3.0 * (u * u * (b[i] - a[i]) + 2.0 * u * t * (c[i] - b[i]) + t * t * (d[i] - c[i]))
        };
        (slope(0).hypot(slope(1)), -value(1) * slope(0))
    };
    let n = 2000_u32;
    let (mut length, mut area) = (0.0, 0.0);
    for i in 0..=n {
        let k = if i == 0 || i == n {
            1.0
        } else if i % 2 == 1 {
            4.0
        } else {
            2.0
        };
        let (l, a) = at(f64::from(i) / f64::from(n));
        length += k * l;
        area += k * a;
    }
    let h = 1.0 / (3.0 * f64::from(n));
    (length * h, area * h)
}

fn strip_truth(w: f64) -> f64 {
    let y = 20.0 - 0.6 * w;
    let (length, under) = cubic_length_and_area();
    // the upright's corner turns by φ, cos φ = 3/5: tan(φ/2) = 1/2
    let (phi, set) = (0.6_f64.acos(), 0.5 * R);
    let area = under + 0.8 * w * 0.5 * (20.0 + y) - R * (set - 0.5 * R * phi);
    let stretch = (y - set) + R * phi + (w - set) + length;
    let taken = (1.0 - PI / 4.0) * R * R * stretch - (5.0 / 3.0 - PI / 2.0) * R * R * R * PI / 4.0;
    10.0 * area - taken
}

/// Strips from wide to a hair wider than the round needs on them (`r / 2 = 1`).
#[test]
fn an_end_round_beside_a_narrow_leaning_strip_builds() {
    for proofs in MODES {
        for w in [6.0, 1.8, 1.2, 1.05] {
            let what = format!("{proofs:?}, w {w}");
            let b = side_rounded(proofs, w);
            let out = end_rounded(proofs, &b, w).unwrap_or_else(|e| panic!("{what}: {e}"));
            assert_solid(&out, &what);
            let (v, want) = (vol(&out), strip_truth(w));
            assert!((v - want).abs() < 2e-5, "{what}: {v:.9} against {want:.9}");
        }
    }
}

/// Control: on a strip narrower than the round needs, it is refused.
#[test]
fn an_end_round_wider_than_its_strip_refuses() {
    for proofs in MODES {
        let b = side_rounded(proofs, 0.9);
        assert!(end_rounded(proofs, &b, 0.9).is_err(), "{proofs:?}");
    }
}

/// The two-part plate.
fn two_part(proofs: Proofs) -> Brep {
    let p = Point2::new;
    let outline = |r: f64| {
        let k = p(38.0, (r * r - 225.0).sqrt());
        vec![
            Segment::line(p(0.0, 0.0), p(38.0, 0.0)),
            Segment::line(p(38.0, 0.0), k),
            Segment::arc(p(23.0, 0.0), k, p(23.0, r), Sense::Forward),
            Segment::line(p(23.0, r), p(0.0, r)),
            Segment::line(p(0.0, r), p(0.0, 0.0)),
        ]
    };
    let lower = swept(outline(25.0), -10.0, 0.0);
    let half = 0.5 * 0.6_f64.asin();
    let edges = [
        edge_at(&lower, [23.0 + 25.0 * half.sin(), 25.0 * half.cos(), 0.0]),
        edge_at(&lower, [11.5, 25.0, 0.0]),
    ];
    let lower = round(proofs, &lower, &edges, R).unwrap();
    let upper = swept(outline(25.0 - R), 0.0, 10.0);
    with_cx(proofs, |cx| boolean(&lower, &upper, BooleanOp::Union, cx))
        .unwrap()
        .body
}

/// The corner a round of `r` takes between the end `x = 38` and the arc of 23 about `(23, 0)`.
fn corner_area(r: f64) -> f64 {
    let (big, reach) = (25.0 - R, 15.0);
    let corner = [reach, (big * big - reach * reach).sqrt()];
    let centre = [reach - r, ((big - r).powi(2) - (reach - r).powi(2)).sqrt()];
    let foot = [reach, centre[1]];
    let touch = centre.map(|x| x * big / (big - r));
    let quad = [foot, corner, touch, centre];
    let twice: f64 = (0..4)
        .map(|i| {
            let (a, b) = (quad[i], quad[(i + 1) % 4]);
            a[0] * b[1] - a[1] * b[0]
        })
        .sum();
    let turn = centre[1].atan2(centre[0]);
    let beta = turn - corner[1].atan2(corner[0]);
    0.5 * twice + 0.5 * big * big * (beta - beta.sin()) - 0.5 * r * r * turn
}

/// The upright's round ends on the flat its corner stands on, whose edge there is the lower
/// round's contact line.
#[test]
fn an_upright_on_a_curved_contact_line_ends_on_the_flat() {
    for proofs in MODES {
        let b = two_part(proofs);
        let e = edge_at(&b, [38.0, 304.0_f64.sqrt(), 5.0]);
        for r in [0.5, 1.0, 2.0] {
            let what = format!("{proofs:?}, r {r}");
            let out = round(proofs, &b, &[e], r).unwrap_or_else(|e| panic!("{what}: {e}"));
            assert_solid(&out, &what);
            let (took, want) = (vol(&b) - vol(&out), 10.0 * corner_area(r));
            assert!(
                (took - want).abs() < 1e-6,
                "{what}: {took:.9} against {want:.9}"
            );
        }
    }
}

/// A blind bore from below that opens on the round's end, in the lens between the contact line and
/// its chord: the end is not proved clear of it, and the round is refused. One that opens beside
/// the end leaves the round as it is.
#[test]
fn an_upright_whose_end_a_bore_opens_on_refuses() {
    let bored = |x: f64, y: f64| {
        let circle = Segment::circle(Point2::new(x, y), 0.001, Sense::Forward);
        let tool = swept(vec![circle], -10.0, 0.05);
        let b = two_part(Proofs::Prove);
        with_cx(Proofs::Prove, |cx| {
            boolean(&b, &tool, BooleanOp::Subtract, cx)
        })
        .unwrap()
        .body
    };
    let e = |b: &Brep| edge_at(b, [38.0, 304.0_f64.sqrt(), 5.0]);
    let across = bored(37.620_731_01, 17.751_406_44);
    let beside = bored(34.0, 17.0);
    for proofs in MODES {
        let got = round(proofs, &across, &[e(&across)], R);
        assert!(got.is_err(), "{proofs:?}: built over the bore");
        let out = round(proofs, &beside, &[e(&beside)], R).unwrap();
        assert_solid(&out, &format!("{proofs:?}, beside"));
        let took = vol(&beside) - vol(&out);
        let want = 10.0 * corner_area(R);
        assert!(
            (took - want).abs() < 1e-6,
            "{proofs:?}: {took} against {want}"
        );
    }
}
