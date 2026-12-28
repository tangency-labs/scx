// Written for solidcorex. Apache-2.0.
//! Row PF10754: a boss on a cube whose foot circle is stored in arcs (the points where a sketch's
//! lines touch it), the foot rounded so wide that the band runs out over the cube's sides. Each arc
//! has its own round; the plane where one ends and the next begins may lie past the cube's edge, so
//! the first one's end stands free until the next is added. The body is the whole circle's: the ring
//! kept within the cube's sides carried on up.
//!
//! By symmetry the circle of radius `rho` about the axis lies on the top over
//! `2 pi - 8 acos(10 / rho)` once past the sides (10) and before the corners (`10 sqrt 2`), nowhere
//! past them, so the added volume is one integral over `rho`.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use core::f64::consts::{FRAC_PI_2, PI, SQRT_2, TAU};

use scx_blend::{BlendAsk, BlendOptions, InsertError, Size, blend_with};
use scx_boolean::{BooleanOp, Cut, boolean, imprint_curves};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_curve::{Curve, Line};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment, Sense};
use scx_surface::blend::Section;
use scx_taper::{Corner, Span, Taper};
use scx_testkit::bodies::made;

const BOSS: f64 = 6.0;
const SIDE: f64 = 10.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(settings: &Settings, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, settings, &mut scratch, &stop, &NoTrace))
}

fn vol(b: &Brep) -> f64 {
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let accuracy = RelAccuracy::new(1e-12).unwrap();
    volume(b, accuracy, &mut scratch, &mut Budget::unlimited(), &stop)
        .unwrap()
        .value
}

fn frame(o: [f64; 3]) -> Frame {
    let (z, x) = (Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0));
    Frame::new(Point3::new(o[0], o[1], o[2]), z, x).unwrap()
}

/// The foot's circle in `arcs` arcs started at `turn` radians.
fn circle(arcs: u32, turn: f64) -> Region {
    let at = |k: u32| {
        let a = turn + TAU * f64::from(k % arcs) / f64::from(arcs);
        Point2::new(BOSS * fmath::cos(a), BOSS * fmath::sin(a))
    };
    let segments = (0..arcs)
        .map(|k| Segment::arc(Point2::new(0.0, 0.0), at(k), at(k + 1), Sense::Forward))
        .collect();
    Region::new(segments, Vec::new(), Document::default().resolution()).unwrap()
}

/// The cube of 20 with its top at `z = 0`, and on it the boss 10 high, its wall leaning in by
/// `lean` radians, its foot circle in `arcs` arcs started at `turn` radians. The upright at
/// `(10, 10)` is rounded `corner` first, if at all.
fn cube(lean: f64, arcs: u32, turn: f64, corner: f64) -> Brep {
    let doc = Document::default();
    let block = made::block(&frame([-SIDE, -SIDE, -20.0]), [20.0; 3].map(mm), &doc).unwrap();
    let block = if corner > 0.0 {
        let upright = block
            .body
            .edges()
            .find(|e| {
                e.ends().iter().all(|&v| {
                    let p = block.body.vertex(v).unwrap().point();
                    (p.x - SIDE).abs() < 1e-9 && (p.y - SIDE).abs() < 1e-9
                })
            })
            .unwrap()
            .id();
        rounded(&block.body, vec![upright], corner, &Settings::new()).unwrap()
    } else {
        block.body
    };
    let foot = circle(arcs, turn);
    with_cx(&Settings::new(), |cx| {
        let taper = Taper::new(lean, Corner::Extend);
        let span = Span::new(mm(0.0), mm(10.0));
        let boss = scx_taper::extrude(&foot, &frame([0.0; 3]), span, taper, cx).unwrap();
        boolean(&block, &boss.body, BooleanOp::Union, cx)
            .unwrap()
            .body
    })
}

/// The edges on the foot's circle.
fn foot(body: &Brep) -> Vec<EdgeId> {
    body.edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let m = curve.point(interval.mid());
                matches!(curve, Curve::Circle(c) if (c.radius().mm() - BOSS).abs() < 1e-9)
                    && m.z.abs() < 1e-9
            }
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// The square of half-width `h` about the axis drawn on the top.
fn drawn(body: &Brep, h: f64) -> Brep {
    let top = body
        .faces()
        .find(|f| {
            f.uses().all(|u| match u.edge().shape() {
                EdgeShape::Curve { curve, interval } => curve.point(interval.mid()).z.abs() < 1e-6,
                EdgeShape::Collapsed => false,
            })
        })
        .unwrap()
        .id();
    let c = [[-h, -h], [h, -h], [h, h], [-h, h]].map(|[x, y]| Point3::new(x, y, 0.0));
    let cuts: Vec<Cut> = (0..4)
        .map(|i| {
            let (a, b) = (c[i], c[(i + 1) % 4]);
            let long = (b - a).length();
            let line = Line::new(a, (b - a) * (1.0 / long)).unwrap();
            Cut::over(Curve::Line(line), Extent1d::new(0.0, long).unwrap())
        })
        .collect();
    with_cx(&Settings::new(), |cx| imprint_curves(body, top, &cuts, cx))
        .unwrap()
        .done
        .body
}

/// The solid with the foot rounded `r`: over each `rho` the round's height above the top, less the
/// boss's own inside its foot, over the part of the circle on the top.
fn want(lean: f64, r: f64, corner: f64) -> f64 {
    let tan = fmath::tan(lean);
    let top = BOSS - 10.0 * tan;
    let boss = PI * 10.0 / 3.0 * (BOSS * BOSS + BOSS * top + top * top);
    let far = BOSS + r * fmath::tan(PI / 4.0 - lean / 2.0);
    let near = far - r * fmath::cos(lean);
    // up to a side, then to the corner: sharp, or an arc about `(10 - corner, 10 - corner)`
    let (arc_from, arc_to) = (
        fmath::hypot(SIDE, SIDE - corner),
        (SIDE - corner) * SQRT_2 + corner,
    );
    let sharp = |rho: f64| match rho {
        rho if rho <= SIDE => TAU / 4.0,
        rho if rho < SIDE * SQRT_2 => TAU / 4.0 - 2.0 * fmath::acos(SIDE / rho),
        _ => 0.0,
    };
    let round = |rho: f64| match rho {
        rho if rho <= arc_from => sharp(rho),
        rho if rho < arc_to => {
            let q = (SIDE - corner) * SQRT_2;
            2.0 * fmath::acos(((rho * rho + q * q - corner * corner) / (2.0 * rho * q)).min(1.0))
        }
        _ => 0.0,
    };
    let on = |rho: f64| 3.0 * sharp(rho) + round(rho);
    let height = |rho: f64| {
        let w = far - rho;
        let wall = if rho < BOSS { (BOSS - rho) / tan } else { 0.0 };
        r - (r * r - w * w).max(0.0).sqrt() - wall
    };
    let mut sum = 0.0;
    for (a, b) in [
        (near, BOSS),
        (BOSS, SIDE),
        (SIDE, arc_from),
        (arc_from, arc_to),
        (arc_to, SIDE * SQRT_2),
    ] {
        let (a, b) = (a.min(far), b.min(far));
        // Simpson over `rho = a + (b - a) sin^2 u`, which takes the roots at the ends smooth
        let n = 800_u32;
        for i in 0..=n {
            let u = FRAC_PI_2 * f64::from(i) / f64::from(n);
            let (c, q) = (fmath::cos(u), fmath::sin(u));
            let rho = a + (b - a) * q * q;
            let weight = if i == 0 || i == n {
                1.0
            } else {
                f64::from(2 + 2 * (i % 2))
            };
            sum += weight * rho * on(rho) * height(rho) * (b - a) * 2.0 * q * c * FRAC_PI_2
                / f64::from(3 * n);
        }
    }
    8000.0 - 20.0 * corner * corner * (1.0 - PI / 4.0) + boss + sum
}

fn rounded(
    body: &Brep,
    edges: Vec<EdgeId>,
    r: f64,
    settings: &Settings,
) -> Result<Brep, InsertError> {
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    with_cx(settings, |cx| {
        blend_with(body, &[ask], &BlendOptions::default(), cx)
    })
    .map(|b| b.done.body)
}

/// Past the sides (4.4 from a contact at 10.03, 6), and past the corners (9.5); the arcs ending over
/// the middles of the sides (four from 0) and anywhere; with and without a square drawn on the top;
/// one upright rounded 3, whose whole cylinder does not hold the boss, so the outline ends the round.
#[test]
fn a_foot_in_arcs_rounded_past_the_sides_is_the_whole_circles() {
    let lean = 5.0_f64.to_radians();
    let mut failed = Vec::new();
    for (lean, arcs, turn, square, r, corner) in [
        (lean, 4, 0.0, None, 4.4, 0.0),
        (lean, 4, 0.0, None, 6.0, 0.0),
        (lean, 4, 0.0, Some(8.0), 6.0, 0.0),
        (lean, 2, 0.3, None, 6.0, 0.0),
        (lean, 7, 0.2, None, 9.5, 0.0),
        (0.0, 4, 0.0, None, 6.0, 0.0),
        (lean, 4, 0.0, None, 8.0, 3.0),
        (lean, 3, 0.7, None, 9.0, 3.0),
    ] {
        let body = cube(lean, arcs, turn, corner);
        let body = square.map_or_else(|| body.clone(), |h| drawn(&body, h));
        let edges = foot(&body);
        assert_eq!(edges.len(), arcs as usize);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let what = format!(
                "{proofs:?} lean {lean} arcs {arcs} square {square:?} r {r} corner {corner}"
            );
            let settings = Settings::new().with_proofs(proofs);
            let body = match rounded(&body, edges.clone(), r, &settings) {
                Ok(b) => b,
                Err(e) => {
                    failed.push(format!("{what}: {e}"));
                    continue;
                }
            };
            let class = with_cx(&Settings::new(), |cx| {
                scx_check::check(&body, cx, Scope::Full).unwrap().class
            });
            let (v, want) = (vol(&body), want(lean, r, corner));
            if class != Class::Solid || (v - want).abs() > 1e-6 {
                failed.push(format!("{what}: {class:?}, {v} for {want}"));
            }
        }
    }
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}

/// The four arcs' regions are added one after another: an allowance spent between any two of them
/// is a spent allowance, not the refusal of a part left standing.
#[test]
fn an_allowance_spent_between_two_arcs_is_named_so() {
    let body = cube(0.0, 4, 0.0, 0.0);
    let ask = BlendAsk {
        edges: foot(&body),
        size: Size::Radius(mm(6.0)),
        section: Section::Circle,
    };
    let run = |settings: &Settings| {
        with_cx(settings, |cx| {
            blend_with(
                &body,
                core::slice::from_ref(&ask),
                &BlendOptions::default(),
                cx,
            )
        })
    };
    let full = run(&Settings::new()).unwrap().done.report.work;
    for k in 1..16 {
        let limit = full * k / 16;
        let Err(e) = run(&Settings::new().with_budget(limit)) else {
            panic!("{limit} of {full} was enough");
        };
        assert_eq!(e.kind(), ErrorKind::Exhausted, "{limit} of {full}: {e:?}");
    }
}

/// A plate whose sides lean in or out: the round is cut by them carried on as they lean. At each
/// height the ring between the wall's circle and the round's lies in a square, so the volume is one
/// integral over the height, made by the midpoint rule in `z = H u^2`.
#[test]
fn a_foot_over_leaning_sides_is_cut_by_them_carried_on() {
    let (lean, r) = (5.0_f64.to_radians(), 6.0);
    let tan = fmath::tan(lean);
    let far = BOSS + r * fmath::tan(PI / 4.0 - lean / 2.0);
    let mut failed = Vec::new();
    for draft in [-10.0_f64, 5.0] {
        let slope = fmath::tan(draft.to_radians());
        let foot_half = SIDE + 20.0 * slope;
        for arcs in [2, 4] {
            let doc = Document::default();
            let c = [[-1.0, -1.0], [1.0, -1.0], [1.0, 1.0], [-1.0, 1.0]]
                .map(|[x, y]| Point2::new(x * foot_half, y * foot_half));
            let sides = (0..4)
                .map(|k| Segment::line(c[k], c[(k + 1) % 4]))
                .collect();
            let base = Region::new(sides, Vec::new(), doc.resolution()).unwrap();
            let body = with_cx(&Settings::new(), |cx| {
                let taper = Taper::new(draft.to_radians(), Corner::Extend);
                let span = Span::new(mm(0.0), mm(20.0));
                let plate = scx_taper::extrude(&base, &frame([0.0, 0.0, -20.0]), span, taper, cx)
                    .unwrap()
                    .body;
                let taper = Taper::new(lean, Corner::Extend);
                let span = Span::new(mm(0.0), mm(10.0));
                let boss =
                    scx_taper::extrude(&circle(arcs, 0.3), &frame([0.0; 3]), span, taper, cx)
                        .unwrap()
                        .body;
                boolean(&plate, &boss, BooleanOp::Union, cx).unwrap().body
            });
            let disc = |radius: f64, half: f64| {
                if radius <= half {
                    PI * radius * radius
                } else if radius >= half * SQRT_2 {
                    4.0 * half * half
                } else {
                    let a = fmath::acos(half / radius);
                    let chord = (radius * radius - half * half).sqrt();
                    PI * radius * radius - 4.0 * (radius * radius * a - half * chord)
                }
            };
            let high = r - r * fmath::sin(lean);
            let n = 40_000_u32;
            let ring: f64 = (0..n)
                .map(|i| {
                    let u = (f64::from(i) + 0.5) / f64::from(n);
                    let z = high * u * u;
                    let round = far - (r * r - (r - z) * (r - z)).max(0.0).sqrt();
                    let wall = (BOSS - z * tan).min(round);
                    let half = SIDE - slope * z;
                    (disc(round, half) - disc(wall, half)) * 2.0 * u * high / f64::from(n)
                })
                .sum();
            let top = BOSS - 10.0 * tan;
            let want = (400.0 + 4.0 * foot_half * foot_half + 40.0 * foot_half) * 20.0 / 3.0
                + PI * 10.0 / 3.0 * (BOSS * BOSS + BOSS * top + top * top)
                + ring;
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let what = format!("{proofs:?} sides {draft} arcs {arcs}");
                match rounded(&body, foot(&body), r, &Settings::new().with_proofs(proofs)) {
                    Ok(b) => {
                        let class = with_cx(&Settings::new(), |cx| {
                            scx_check::check(&b, cx, Scope::Full).unwrap().class
                        });
                        let v = vol(&b);
                        if class != Class::Solid || (v - want).abs() > 1e-5 {
                            failed.push(format!("{what}: {class:?}, {v} for {want}"));
                        }
                    }
                    Err(e) => failed.push(format!("{what}: {e}")),
                }
            }
        }
    }
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}

/// The cube with an upright boss 10 high on it, its foot two straight legs 2 long at `x = -6, 6`
/// that half circles of radius 6 join smoothly.
fn oval() -> Brep {
    let doc = Document::default();
    let block = made::block(&frame([-SIDE, -SIDE, -20.0]), [20.0; 3].map(mm), &doc).unwrap();
    let p = |x: f64, y: f64| Point2::new(x, y);
    let sides = vec![
        Segment::line(p(BOSS, -1.0), p(BOSS, 1.0)),
        Segment::arc(p(0.0, 1.0), p(BOSS, 1.0), p(-BOSS, 1.0), Sense::Forward),
        Segment::line(p(-BOSS, 1.0), p(-BOSS, -1.0)),
        Segment::arc(p(0.0, -1.0), p(-BOSS, -1.0), p(BOSS, -1.0), Sense::Forward),
    ];
    let foot = Region::new(sides, Vec::new(), doc.resolution()).unwrap();
    with_cx(&Settings::new(), |cx| {
        let span = Span::new(mm(0.0), mm(10.0));
        let upright = Taper::new(0.0, Corner::Extend);
        let boss = scx_taper::extrude(&foot, &frame([0.0; 3]), span, upright, cx).unwrap();
        boolean(&block.body, &boss.body, BooleanOp::Union, cx)
            .unwrap()
            .body
    })
}

/// A half circle's two ends lie in one plane. Picked with one of its two legs, its section is
/// shared at that leg alone and stands free at the other: past the cube's sides the round is
/// refused, whichever of the two is picked first.
#[test]
fn a_half_circle_with_one_leg_is_refused_past_the_sides() {
    let body = oval();
    let middle = |x: f64, y: f64| {
        body.edges()
            .find(|e| {
                e.middle()
                    .is_some_and(|m| (m - Point3::new(x, y, 0.0)).length() < 1e-6)
            })
            .unwrap()
            .id()
    };
    let half = middle(0.0, BOSS + 1.0);
    for leg in [middle(BOSS, 0.0), middle(-BOSS, 0.0)] {
        for edges in [vec![half, leg], vec![leg, half]] {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let settings = Settings::new().with_proofs(proofs);
                let made = rounded(&body, edges.clone(), 5.0, &settings);
                assert!(
                    made.is_err(),
                    "{proofs:?} {edges:?}: {}",
                    vol(&made.unwrap())
                );
            }
        }
    }
}
