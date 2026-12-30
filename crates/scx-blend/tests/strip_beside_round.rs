// Written for solidcorex. Apache-2.0.
//! PF7662, PF7913: an end round beside a narrow flat strip that runs on smoothly into a curved side,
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
//! **The bare plate** (PF7913). The strip plate with no strip, its side rounded by 2. **Truth.**
//! With the end's chain rounded by 2 too, the same inset outline, its corner's arc about the
//! point of the side moved in by 2 that is 2 in from the end. With the end's top edge alone, by
//! `r`, the side moved in at each height by its own round, cut at the end moved in by the
//! edge's. Both are summed over the height by Simpson's rule.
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

use scx_blend::{BlendAsk, BlendOptions, InsertError, Size, SurfaceExtension, blend, blend_with};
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

/// No fault found; a pair of faces the check does not decide is let pass (the top edge's round
/// against the side's wall, a swept curve, and two faces tangent along a seam they share).
fn assert_no_fault(b: &Brep, what: &str) {
    let found = with_cx(Proofs::Prove, |cx| scx_check::check(b, cx, Scope::Full)).unwrap();
    assert!(found.list.is_empty(), "{what}: {:?}", found.list);
    assert_eq!(found.class, Class::Solid, "{what}");
    let pair = |u: &scx_check::Undecided| matches!(u, scx_check::Undecided::SsiRefused { .. });
    assert!(
        found.undecided.iter().all(pair),
        "{what}: {:?}",
        found.undecided
    );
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

/// What an upright's round of `r` takes under the flat where it runs on down to the lower round's
/// ring carried on: over the corner, the ring's depth `2 - sqrt(4 - s²)` at `s` inside its contact
/// line, by Simpson's rule in the angle about the arc's centre and along the radius.
fn under_the_flat(r: f64) -> f64 {
    let (big, reach) = (25.0 - R, 15.0);
    let centre = [reach - r, ((big - r).powi(2) - (reach - r).powi(2)).sqrt()];
    let turn = centre[1].atan2(centre[0]);
    let depth = |q: f64| R - (R * R - (big - q).powi(2)).max(0.0).sqrt();
    let simpson = |a: f64, b: f64, n: u32, f: &dyn Fn(f64) -> f64| {
        let h = (b - a) / f64::from(n);
        let sum: f64 = (0..=n)
            .map(|i| {
                let k = match i {
                    0 => 1.0,
                    i if i == n => 1.0,
                    i if i % 2 == 1 => 4.0,
                    _ => 2.0,
                };
                k * f(a + h * f64::from(i))
            })
            .sum();
        sum * h / 3.0
    };
    // along the ray at an angle from the arc's centre: in from the arc or the end, to the round
    let ray = |angle: f64| {
        let (s, c) = angle.sin_cos();
        let mid = centre[0] * c + centre[1] * s;
        let off = centre[0] * s - centre[1] * c;
        let far = mid + (r * r - off * off).max(0.0).sqrt();
        let out = big.min(reach / c);
        simpson(far.min(out), out, 200, &|q| q * depth(q))
    };
    // the foot on the end, the corner, the foot on the arc
    let foot = centre[1].atan2(reach);
    let corner = (big * big - reach * reach).sqrt().atan2(reach);
    simpson(foot, corner, 2000, &ray) + simpson(corner, turn, 2000, &ray)
}

/// The same upright under either choice of what closes a round past its wall: the flat the contact
/// line lies in, or the lower round carried on. The default is the first.
#[test]
fn an_upright_on_a_curved_contact_line_ends_as_picked() {
    let mut wrong = Vec::new();
    for proofs in MODES {
        let b = two_part(proofs);
        let e = edge_at(&b, [38.0, 304.0_f64.sqrt(), 5.0]);
        for r in [0.5, 1.0] {
            for law in [SurfaceExtension::Tangent, SurfaceExtension::Follow] {
                let what = format!("{proofs:?}, r {r}, {law:?}");
                let ask = BlendAsk {
                    edges: vec![e],
                    size: Size::Radius(Length::from_mm(r)),
                    section: Section::Circle,
                };
                let options = BlendOptions {
                    surface_extension: law,
                    ..BlendOptions::default()
                };
                let out = match with_cx(proofs, |cx| blend_with(&b, &[ask], &options, cx)) {
                    Ok(m) => m.done.body,
                    Err(e) => {
                        wrong.push(format!("{what}: {e}"));
                        continue;
                    }
                };
                assert_solid(&out, &what);
                let mut want = 10.0 * corner_area(r);
                if law == SurfaceExtension::Follow {
                    want += under_the_flat(r);
                }
                let took = vol(&b) - vol(&out);
                if (took - want).abs() > 1e-6 {
                    wrong.push(format!("{what}: {took:.9} against {want:.9}"));
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// A blind bore from below, of radius `0.001`, that comes up `0.05` past the flat, in the lens
/// between the contact line and its chord or beside the round.
///
/// **Truth.** The first bore's axis is 2.0523 from the round's and 22.9974 from the arc's, so all
/// of it past the flat stands in the corner the round takes: the round takes that corner less the
/// bore's `0.05`, and the bore opens on the flat. In a post `0.003` square about the bore, from 1
/// under the flat to past the bore's top, what is left is the post less the bore, up to the flat.
#[test]
fn an_upright_whose_end_a_bore_opens_on_leaves_the_bore_open_on_the_flat() {
    const BORE: f64 = 0.001;
    const UP: f64 = 0.05;
    const HALF: f64 = 0.0015;
    let bored = |x: f64, y: f64| {
        let circle = Segment::circle(Point2::new(x, y), BORE, Sense::Forward);
        let tool = swept(vec![circle], -10.0, UP);
        let b = two_part(Proofs::Prove);
        with_cx(Proofs::Prove, |cx| {
            boolean(&b, &tool, BooleanOp::Subtract, cx)
        })
        .unwrap()
        .body
    };
    let post = |x: f64, y: f64| {
        let p = [(-HALF, -HALF), (HALF, -HALF), (HALF, HALF), (-HALF, HALF)];
        let p = p.map(|(u, v)| Point2::new(x + u, y + v));
        let segs = (0..4).map(|i| Segment::line(p[i], p[(i + 1) % 4]));
        swept(segs.collect(), -1.0, 2.0 * UP)
    };
    let e = |b: &Brep| edge_at(b, [38.0, 304.0_f64.sqrt(), 5.0]);
    let (x, y) = (37.620_731_01, 17.751_406_44);
    let across = bored(x, y);
    let beside = bored(34.0, 17.0);
    let section = PI * BORE * BORE;
    for proofs in MODES {
        let what = format!("{proofs:?}, across");
        let out =
            round(proofs, &across, &[e(&across)], R).unwrap_or_else(|e| panic!("{what}: {e}"));
        assert_solid(&out, &what);
        let took = vol(&across) - vol(&out);
        let want = 10.0 * corner_area(R) - section * UP;
        assert!((took - want).abs() < 1e-6, "{what}: {took} against {want}");
        let left = with_cx(proofs, |cx| {
            boolean(&out, &post(x, y), BooleanOp::Intersect, cx)
        });
        let (left, want) = (vol(&left.unwrap().body), 4.0 * HALF * HALF - section);
        assert!(
            (left - want).abs() < 1e-6 * want,
            "{what}: {left:e} about the bore against {want:e}"
        );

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

/// The strip plate with no strip: the cubic side starts at the end's own corner.
fn bare_side_rounded(proofs: Proofs, poles: [[f64; 2]; 4]) -> Brep {
    let p = Point2::new;
    let [a, b, c, d] = poles.map(|q| p(q[0], q[1]));
    let segs = vec![
        Segment::line(p(0.0, 0.0), p(a.x, 0.0)),
        Segment::line(p(a.x, 0.0), a),
        Segment::cubic(a, b, c, d),
        Segment::line(d, p(0.0, 0.0)),
    ];
    let plate = swept(segs, 0.0, 10.0);
    let m = |i: usize| {
        let [a, b, c, d] = poles.map(|q| q[i]);
        (a + 3.0 * b + 3.0 * c + d) / 8.0
    };
    let side = edge_at(&plate, [m(0), m(1), 10.0]);
    round(proofs, &plate, &[side], R).unwrap_or_else(|e| panic!("bare side: {e}"))
}

/// The bare end's top edge, end arc and upright.
fn bare_end(b: &Brep) -> [EdgeId; 3] {
    let q = R * (1.0 - 0.5_f64.sqrt());
    [
        edge_at(b, [38.0, 0.5 * (20.0 - R / 0.8), 10.0]),
        edge_at(b, [38.0, 20.0 - q / 0.8, 10.0 - q]),
        edge_at(b, [38.0, 20.0, 4.0]),
    ]
}

/// The case lab's `spline_plate`, 40 by 20 with a spline through four points for its back, whose
/// top edges are rounded by [`R`]: the end wall's three edges beside it.
fn fitted_side_rounded(proofs: Proofs) -> (Brep, [EdgeId; 3]) {
    let p = Point2::new;
    let back = [
        p(40.0, 20.0),
        p(80.0 / 3.0, 30.0),
        p(40.0 / 3.0, 30.0),
        p(0.0, 20.0),
    ];
    let fit = scx_planar::spline::fit_beziers(&back, scx_planar::spline::Closure::Open).unwrap();
    let mut segs = vec![
        Segment::line(p(0.0, 0.0), p(40.0, 0.0)),
        Segment::line(p(40.0, 0.0), p(40.0, 20.0)),
    ];
    segs.extend(fit.iter().map(|&[a, b, c, d]| Segment::cubic(a, b, c, d)));
    segs.push(Segment::line(p(0.0, 20.0), p(0.0, 0.0)));
    let plate = swept(segs, 0.0, 10.0);
    let ends = |b: &Brep, takes: &dyn Fn(Point3, Point3) -> bool| -> Vec<EdgeId> {
        b.edges()
            .filter(|e| takes(e.start().point(), e.end().point()))
            .map(scx_brep::Edge::id)
            .collect()
    };
    let side = ends(&plate, &|a, b| {
        a.z.min(b.z) > 9.0 && a.y.min(b.y) > 19.0 && (a.x - b.x).abs() > 1.0
    });
    let out = round(proofs, &plate, &side, R).unwrap_or_else(|e| panic!("fitted side: {e}"));
    // the wall's edges but its foot and its far upright; a sampled round's corner stands 2e-6 off
    // the wall
    let end = ends(&out, &|a, b| {
        (a.x - 40.0).abs().max((b.x - 40.0).abs()) < 1e-4
            && a.z.max(b.z) > 5.0
            && a.y.max(b.y) > 5.0
    });
    let end = end.try_into().unwrap_or_else(|e| panic!("end: {e:?}"));
    (out, end)
}

/// The cubic side moved in by `d`, run on straight past its corner (`t < 0`): the point at
/// `t` and its speed along `x`.
fn inset(t: f64, d: f64) -> ([f64; 2], f64) {
    let [a, b, c, e] = POLES;
    let (s, u) = (t.max(0.0), 1.0 - t.max(0.0));
    let each = |f: &dyn Fn(usize) -> f64| [f(0), f(1)];
    let p = each(&|i| {
        u * u * u * a[i] + 3.0 * u * u * s * b[i] + 3.0 * u * s * s * c[i] + s * s * s * e[i]
    });
    let v = each(&|i| {
        3.0 * (u * u * (b[i] - a[i]) + 2.0 * u * s * (c[i] - b[i]) + s * s * (e[i] - c[i]))
    });
    let w = each(&|i| 6.0 * (u * (c[i] - 2.0 * b[i] + a[i]) + s * (e[i] - 2.0 * c[i] + b[i])));
    let h = v[0].hypot(v[1]);
    // out of the plate: the side runs against x, the plate under it
    let n = [v[1] / h, -v[0] / h];
    let bend = if t < 0.0 {
        0.0
    } else {
        (v[0] * w[1] - v[1] * w[0]) / (h * h * h)
    };
    let on = t.min(0.0);
    (
        [p[0] - d * n[0] + v[0] * on, p[1] - d * n[1] + v[1] * on],
        v[0] * (1.0 - d * bend),
    )
}

/// Simpson's rule.
fn simpson(f: impl Fn(f64) -> f64, a: f64, b: f64, n: u32) -> f64 {
    let h = (b - a) / f64::from(n);
    let sum: f64 = (0..=n)
        .map(|i| {
            let k = match i {
                0 => 1.0,
                _ if i == n => 1.0,
                _ if i % 2 == 1 => 4.0,
                _ => 2.0,
            };
            k * f(a + h * f64::from(i))
        })
        .sum();
    sum * h / 3.0
}

/// Where the inset side crosses `x`.
fn crossing(x: f64, d: f64) -> f64 {
    let (mut lo, mut hi) = (-0.5, 0.5);
    for _ in 0..80 {
        let m = 0.5 * (lo + hi);
        if inset(m, d).0[0] > x {
            lo = m;
        } else {
            hi = m;
        }
    }
    lo
}

/// The area under the inset side, from its point at `t0` back to `x = 0`.
fn under(t0: f64, d: f64) -> f64 {
    let f = |t: f64| {
        let (p, vx) = inset(t, d);
        -p[1] * vx
    };
    let (p, q) = (inset(t0, d).0, inset(0.0, d).0);
    // the straight run is a trapezium
    let run = if t0 < 0.0 {
        0.5 * (p[0] - q[0]) * (p[1] + q[1])
    } else {
        0.0
    };
    run + simpson(f, t0.max(0.0), 1.0, 400)
}

/// How far a round of `r` moves an outline in at `h` under the top.
fn moved_in(r: f64, h: f64) -> f64 {
    if h >= r {
        0.0
    } else {
        r - (r * r - (r - h) * (r - h)).sqrt()
    }
}

/// The bare plate, its end's top edge rounded by `r`: at each height the plate under the side
/// moved in by its own round, less what is past the end moved in by `r`'s.
fn top_truth(r: f64) -> f64 {
    let section = |h: f64| {
        let d = moved_in(R, h);
        under(crossing(38.0 - moved_in(r, h), d), d)
    };
    // over the angle of each round, where its set-in is smooth
    let over = |a: f64, b: f64| simpson(|t| section(R * (1.0 - t.sin())) * R * t.cos(), a, b, 400);
    // under the end's round only the side is moved in
    let split = (1.0 - r / R).asin();
    8.0 * under(crossing(38.0, 0.0), 0.0)
        + if split > 0.0 { over(0.0, split) } else { 0.0 }
        + simpson(
            |t| section(r * (1.0 - t.sin())) * r * t.cos(),
            0.0,
            0.5 * PI,
            400,
        )
}

/// The bare plate rounded by `R` along the end's top edge, end arc and upright: the outline
/// with its corner rounded by `R` about `(36, y)`, moved in at each height, where the corner's
/// arc keeps its centre.
fn chain_truth() -> f64 {
    let t = crossing(38.0 - R, R);
    let ([_, y], _) = inset(t, R);
    let (on, _) = inset(t, 0.0);
    let turn = (on[1] - y).atan2(on[0] - (38.0 - R));
    let section = |d: f64| {
        let r = R - d;
        let arc = |a: f64| (y + r * a.sin()) * r * a.sin();
        under(t, d) + simpson(arc, 0.0, turn, 200)
    };
    8.0 * section(0.0)
        + simpson(
            |a| section(R * (1.0 - a.cos())) * R * a.cos(),
            0.0,
            0.5 * PI,
            400,
        )
}

/// PF7913: with no strip the end arc's round, of the side's own radius, stands still: one ball
/// about the point of the side round's centre curve 2 in from the end. Its great circle ends on
/// the side's own wall, a net, which the closed form took for an edge it might cross.
#[test]
fn a_bare_end_rounded_as_wide_as_its_side_builds() {
    let want = chain_truth();
    assert!((want - 10135.320652).abs() < 1e-5, "{want:.9}");
    for proofs in MODES {
        let b = bare_side_rounded(proofs, POLES);
        let out = round(proofs, &b, &bare_end(&b), R).unwrap_or_else(|e| panic!("{proofs:?}: {e}"));
        assert_solid(&out, &format!("{proofs:?}"));
        assert_eq!(out.faces().count(), 10, "{proofs:?}");
        let v = vol(&out);
        assert!(
            (v - want).abs() < 2e-5,
            "{proofs:?}: {v:.9} against {want:.9}"
        );
    }
}

/// PF7913: a ball a little narrower than the side's round. Its centre runs a quarter turn of a
/// tube of `2 - r` about that round's centre curve, which planes square to the end arc's middle
/// miss: from 1.8 on none held a centre.
///
/// The volumes are derived apart from any kernel: at each height the end's part of the outline
/// is the farthest any ball of the round reaches, its centre on that quarter turn or straight on
/// along the end's top and upright, summed over the end's width and the height by Gauss's rule.
/// At 2 that gives [`chain_truth`] to 5e-8.
#[test]
fn a_bare_end_rounded_a_little_narrower_than_its_side_builds() {
    let want = [
        (1.7, 10140.345132927),
        (1.8, 10138.763819420),
        (1.9, 10137.089094538),
        (1.99, 10135.501722269),
    ];
    for proofs in MODES {
        let b = bare_side_rounded(proofs, POLES);
        for (r, want) in want {
            let what = format!("{proofs:?}, r {r}");
            let out = round(proofs, &b, &bare_end(&b), r).unwrap_or_else(|e| panic!("{what}: {e}"));
            assert_no_fault(&out, &what);
            assert_eq!(out.faces().count(), 10, "{what}");
            let v = vol(&out);
            assert!((v - want).abs() < 2e-5, "{what}: {v:.9} against {want:.9}");
        }
    }
}

/// The same on a spline side of three pieces, whose first leaves the wall steeper, and at the
/// side's own radius, where the arc's round is the still ball's sphere and a sampled neighbour's
/// section stands a few millionths off it. Volumes as in
/// [`a_bare_end_rounded_a_little_narrower_than_its_side_builds`].
#[test]
fn a_bare_end_beside_a_fitted_side_builds_up_to_its_side_s_radius() {
    for proofs in MODES {
        let (b, end) = fitted_side_rounded(proofs);
        for (r, want) in [
            (1.7, 10922.687011233),
            (1.9, 10919.541918885),
            // the wall's rail is 0.019 mm long: a certified march left it thousands of spans too
            // short for the curve check, on the body with no other fault
            (1.99, 10918.006721641),
            (2.0, 10917.831526621),
        ] {
            let what = format!("{proofs:?}, r {r}");
            let out = round(proofs, &b, &end, r).unwrap_or_else(|e| panic!("{what}: {e}"));
            assert_no_fault(&out, &what);
            let v = vol(&out);
            assert!((v - want).abs() < 2e-5, "{what}: {v:.9} against {want:.9}");
        }
    }
}

/// The chain with every face stored as a net, the side's own included: the still ball at 2 and the
/// run a little narrower are read from nets alone. No fault is found; whether one net folds is
/// left undecided, as at every radius.
#[test]
fn a_bare_end_of_nets_builds_up_to_its_side_s_radius() {
    let truth = [
        [(1.9, 10137.089094538), (2.0, chain_truth())],
        [(1.9, 10919.541918885), (2.0, 10917.831526621)],
    ];
    for proofs in MODES {
        let plate = bare_side_rounded(proofs, POLES);
        let end = bare_end(&plate);
        for ((b, end), want) in [(plate, end), fitted_side_rounded(proofs)]
            .into_iter()
            .zip(truth)
        {
            let nets = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
            for (r, want) in want {
                let what = format!("{proofs:?}, r {r}, {want:.0}");
                let ask = BlendAsk {
                    edges: end.to_vec(),
                    size: Size::Radius(Length::from_mm(r)),
                    section: Section::Circle,
                };
                let doc = Document::default();
                let settings = Settings::new()
                    .with_proofs(proofs)
                    .with_geometry_promotion_disabled(true);
                let (mut scratch, stop) = (Scratch::new(), Stop::new());
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let out = blend(&nets, &[ask], &mut cx).unwrap_or_else(|e| panic!("{what}: {e}"));
                let out = out.done.body;
                let found =
                    with_cx(Proofs::Prove, |cx| scx_check::check(&out, cx, Scope::Full)).unwrap();
                assert!(found.list.is_empty(), "{what}: {:?}", found.list);
                assert_eq!(found.class, Class::Solid, "{what}");
                let v = vol(&out);
                assert!((v - want).abs() < 2e-5, "{what}: {v:.9} against {want:.9}");
            }
        }
    }
}

/// PF7913: the end's top edge alone. Its cylinder ends on the side's round; at 2 the two are of
/// one radius and meet in a plane curve down to the end arc's foot.
#[test]
fn a_bare_end_s_top_edge_alone_builds_up_to_its_side_s_radius() {
    for proofs in MODES {
        let b = bare_side_rounded(proofs, POLES);
        for r in [1.0, 1.9, 2.0] {
            let what = format!("{proofs:?}, r {r}");
            let out =
                round(proofs, &b, &bare_end(&b)[..1], r).unwrap_or_else(|e| panic!("{what}: {e}"));
            assert_no_fault(&out, &what);
            let (v, want) = (vol(&out), top_truth(r));
            assert!((v - want).abs() < 2e-5, "{what}: {v:.9} against {want:.9}");
        }
    }
}

/// PF7913's own outline, whose side comes back down to the plate's far corner: the whole end and
/// its top edge alone, at the side's own radius. The volumes are the same integrals as
/// [`chain_truth`]'s and [`top_truth`]'s, over this side.
#[test]
fn a_bare_end_beside_an_arched_side_builds_as_wide_as_its_side() {
    let poles = [[38.0, 20.0], [26.0, 29.0], [13.0, 30.0], [0.0, 20.0]];
    for proofs in MODES {
        let b = bare_side_rounded(proofs, poles);
        for (n, faces, want) in [(3, 10, 9357.0173491), (1, 8, 9358.4437931)] {
            let what = format!("{proofs:?}, {n} edges");
            let out =
                round(proofs, &b, &bare_end(&b)[..n], R).unwrap_or_else(|e| panic!("{what}: {e}"));
            assert_no_fault(&out, &what);
            assert_eq!(out.faces().count(), faces, "{what}");
            let v = vol(&out);
            assert!((v - want).abs() < 2e-5, "{what}: {v:.9} against {want:.9}");
        }
    }
}
