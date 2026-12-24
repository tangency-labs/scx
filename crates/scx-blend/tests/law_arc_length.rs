// Written for solidcorex. Apache-2.0.
//! A variable round's law runs evenly along its edge's arc length (the pin's #34847, row
//! `PF5833`): a law linear from one radius to another is linear in the distance along the
//! edge, whatever the edge curve's parameter.
//!
//! scx's lines and circles are parametrised in proportion to their length (a circle by its
//! angle), so on them the law read in the edge's parameter is the law along the arc length:
//! the pin's half-cylinder rim, its 120 degree rim of a cut cylinder (a rational arc in the
//! pin, whose parameter does not run with its angle) and its straight edge turned 45 degrees
//! all match the pin's answers here with no code change. A rational conic edge (the quarter
//! ellipse below) is where the two differ in scx too.
//!
//! The rails give a closed form for the law: the edges here are between a flat top and a
//! wall square to it, so every rolling ball's foot on the top is the edge's point moved in by
//! the ball's radius, square to the edge in the top's plane, and lies on the ball's circle of
//! contact (`(p - c) . c' + r r' = 0` holds there, `c` the centre `r` under the foot). The
//! round's rail on the top is therefore the edge's offset in that plane by the law's radius
//! at the foot's arc length.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, BlendOptions, EdgeLaw, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, VertexId};
use scx_check::{Class, Contacts, Scope};
use scx_curve::Curve;
use scx_make::{Span, extrude};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed, Proofs};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::blend::{LawRound, Measure, Section};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    f(&mut PlainCx::new().cx(&Document::default()))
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

fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs().max(1.0)
}

fn at(x: f64, y: f64, z: f64) -> Frame {
    Frame::new(
        Point3::new(x, y, z),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

/// The prism of the region `segs` from `z = 0` to `h`.
fn prism(segs: Vec<Segment>, h: f64) -> Brep {
    let doc = Document::default();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    with_cx(|cx| extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(h)), cx))
        .unwrap()
        .body
}

/// The points of `curve` at nine evenly spaced parameters of `interval`, ends included.
fn samples(curve: &Curve, interval: Extent1d) -> Vec<Point3> {
    (0..=8)
        .map(|k| {
            curve.point(interval.min() + (interval.max() - interval.min()) * f64::from(k) / 8.0)
        })
        .collect()
}

/// The one edge of `body` whose middle `on` holds for.
fn edge_where(body: &Brep, on: impl Fn(Point3) -> bool) -> EdgeId {
    let found: Vec<EdgeId> = body
        .edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            on(curve.point(0.5 * (interval.min() + interval.max())))
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(found.len(), 1, "{found:?}");
    found[0]
}

fn vertex_at(body: &Brep, p: [f64; 3]) -> VertexId {
    body.vertices()
        .find(|v| {
            let q = v.point();
            (q.x - p[0]).abs() < 1e-6 && (q.y - p[1]).abs() < 1e-6 && (q.z - p[2]).abs() < 1e-6
        })
        .unwrap()
        .id()
}

/// `body` with `edge` rounded by the rolling ball's linear law from `radii[0]` at `from` to
/// `radii[1]` at the edge's other end (the pin's `fillet_variable_from`, degree 1, knots
/// `0 0 1 1`), checked as a solid and under the contract.
fn round(body: &Brep, edge: EdgeId, from: VertexId, radii: [f64; 2]) -> Brep {
    let law = EdgeLaw::bspline(
        Measure::Radius,
        LawRound::RollingBall,
        1,
        &[0.0, 0.0, 1.0, 1.0],
        &[mm(radii[0]), mm(radii[1])],
        from,
    )
    .unwrap();
    let ask = BlendAsk {
        edges: vec![edge],
        size: Size::law(law),
        section: Section::Circle,
    };
    let out = with_cx(|cx| blend_with(body, &[ask], &BlendOptions::default(), cx))
        .unwrap_or_else(|e| panic!("{radii:?}: {e:?}"))
        .done
        .body;
    let class = with_cx(|cx| scx_check::check(&out, cx, Scope::Import).unwrap().class);
    assert_eq!(class, Class::Solid, "{radii:?}");
    with_cx(|cx| scx_check::contract(&out, cx, Contacts::Refused)).unwrap();
    out
}

/// The sample points of the edges of `body` on the plane `z = h` that are not lines and
/// that `keep` holds for at their middle.
fn top_points(body: &Brep, h: f64, keep: impl Fn(Point3) -> bool) -> Vec<Point3> {
    body.edges()
        .filter_map(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } if !matches!(curve, Curve::Line(_)) => {
                let pts = samples(curve, *interval);
                (pts.iter().all(|q| (q.z - h).abs() < 1e-9) && keep(pts[4])).then_some(pts)
            }
            _ => None,
        })
        .flatten()
        .collect()
}

/// The pin's `a_variable_round_of_a_semicircular_rim_builds` (#34847; brep-bench's
/// `fillet/variable-radius-semicircular-rim`): the top rim of a half cylinder (radius 5 about
/// the z axis, 6 high, its flat side the plane x = 0) rounded by a rolling ball whose radius
/// runs linearly along the rim from 1 at (0, -5, 6) to 2 at (0, 5, 6), the other way, and
/// from 0.5 to 3. The volumes are the pin test's, the rolling ball's computed apart from
/// either kernel (its doc: the half cylinder's 75 pi less the corner left outside the balls'
/// union, Gauss-Legendre in the rim's angle), held to 1e-9 of the whole; each lies between
/// the constant rounds' of its least and largest radius, 75 pi less
/// pi (5 (1 - pi / 4) r^2 - (5 / 6 - pi / 4) r^3) (Pappus). The half cylinder is its own mirror
/// image in y = 0, which takes 1 to 2 from the rim's start to 2 to 1. (The pin built them once
/// it read the law along the rim's length and capped the trace's run-on past the rim's ends,
/// `VariableRadiusFs::cap_run_on`; scx's circle runs with its angle and its run-on past an open
/// end stops where the law falls to half its least value, so it builds them as it was.)
#[test]
fn a_variable_round_of_a_semicircular_rim_builds() {
    let p = |x: f64, y: f64| Point2::new(x, y);
    let half_cylinder = || {
        prism(
            vec![
                Segment::arc(p(0.0, 0.0), p(0.0, -5.0), p(0.0, 5.0), Sense::Forward),
                Segment::line(p(0.0, 5.0), p(0.0, -5.0)),
            ],
            6.0,
        )
    };
    let constant = |r: f64| {
        75.0 * PI - PI * (5.0 * (1.0 - PI / 4.0) * r * r - (5.0 / 6.0 - PI / 4.0) * r * r * r)
    };
    let mut volumes = Vec::new();
    for (radii, expected) in [
        ([1.0, 2.0], 228.334_125_350_053),
        ([2.0, 1.0], 228.334_125_350_053),
        ([0.5, 3.0], 224.941_128_206_371),
    ] {
        let b = half_cylinder();
        let e = edge_where(&b, |q| (q.x - 5.0).abs() < 1e-9 && (q.z - 6.0).abs() < 1e-9);
        let v = vol(&round(&b, e, vertex_at(&b, [0.0, -5.0, 6.0]), radii));
        let (least, most) = (radii[0].min(radii[1]), radii[0].max(radii[1]));
        assert!(constant(most) < v && v < constant(least), "{radii:?}: {v}");
        assert!(rel(v, expected) < 1e-9, "{radii:?}: {v} against {expected}");
        volumes.push(v);
    }
    assert!(rel(volumes[0], volumes[1]) < 1e-9, "{volumes:?}");
}

/// The pin's `a_variable_round_of_a_straight_edge_reads_the_same_turned_45_degrees`
/// (#34847): the top edge of a 10 x 10 x 10 prism rounded 1 to 2, the prism square to the
/// axes and turned 45 degrees about z, takes the same volume to 1e-9; both are the pin's
/// 995.009058307879 to 1e-12 (its probe at the pin, square and turned). A line's parameter
/// runs with its length, so here arc-length-even is parameter-even.
#[test]
fn a_variable_round_of_a_straight_edge_reads_the_same_turned_45_degrees() {
    let (c, s) = (
        core::f64::consts::FRAC_1_SQRT_2,
        core::f64::consts::FRAC_1_SQRT_2,
    );
    let cube = |turn: bool| {
        let at = |x: f64, y: f64| {
            if turn {
                Point2::new(c * x - s * y, s * x + c * y)
            } else {
                Point2::new(x, y)
            }
        };
        let q = [at(0.0, 0.0), at(10.0, 0.0), at(10.0, 10.0), at(0.0, 10.0)];
        let b = prism(
            (0..4)
                .map(|i| Segment::line(q[i], q[(i + 1) % 4]))
                .collect(),
            10.0,
        );
        let m = at(5.0, 0.0);
        let e = edge_where(&b, |p| {
            (p.x - m.x).abs() < 1e-9 && (p.y - m.y).abs() < 1e-9 && (p.z - 10.0).abs() < 1e-9
        });
        vol(&round(
            &b,
            e,
            vertex_at(&b, [q[0].x, q[0].y, 10.0]),
            [1.0, 2.0],
        ))
    };
    let (square, turned) = (cube(false), cube(true));
    assert!(rel(square, turned) < 1e-9, "{square} vs {turned}");
    let pin = 995.009_058_307_879;
    assert!(rel(square, pin) < 1e-12, "{square} vs the pin's {pin}");
}

/// The kernel half of the pin's SolidCraft test
/// `a_variable_round_on_an_arc_saved_by_0_67_1_says_it_came_out_differently` (#34847): a
/// cylinder of radius 5 and height 6 cut by a box to the part with x >= 2.5, whose top rim
/// is then an arc of 120 degrees, rounded with a variable radius from 0.5 at (2.5, -4.33, 6)
/// to 0.8 at the other end. The pin made the arc a rational curve, whose parameter does not
/// run with its angle; it now reads the law along the arc's length and gives
/// 91.2083836369298 (its probe at the pin, on the part extruded from the arc and the chord:
/// the pin's cut leaves its rim split at the cylinder's seam), apart from the 91.38762101234768
/// SolidCraft 0.67.1 saved. The other way round, 0.8 to 0.5, is the same volume (the part is
/// its own mirror image in y = 0).
///
/// The closed form (module docs): the rail on the top is the arc moved in by the law, so at
/// the angle `phi` from the start it is at `5 - r` from the axis, `r = 0.5 + 0.3 phi / (2 pi / 3)`.
#[test]
fn a_variable_round_on_a_120_degree_arc_runs_with_its_angle() {
    let y = (25.0_f64 - 2.5 * 2.5).sqrt();
    let doc = Document::default();
    let cylinder = with_cx(|cx| scx_make::cylinder(&Frame::WORLD, mm(5.0), mm(6.0), cx))
        .unwrap()
        .body;
    let cut =
        with_cx(|cx| scx_make::block(&at(-6.0, -6.0, -1.0), [mm(8.5), mm(12.0), mm(8.0)], cx))
            .unwrap()
            .body;
    let part = boolean(
        &cylinder,
        &cut,
        BooleanOp::Subtract,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let rim = |b: &Brep| edge_where(b, |q| (q.x - 5.0).abs() < 1e-9 && (q.z - 6.0).abs() < 1e-9);
    let pin = 91.208_383_636_929_8;
    let saved = 91.387_621_012_347_68;
    for radii in [[0.5, 0.8], [0.8, 0.5]] {
        let start = if radii[0] < radii[1] { -y } else { y };
        let out = round(
            &part,
            rim(&part),
            vertex_at(&part, [2.5, start, 6.0]),
            radii,
        );
        let v = vol(&out);
        assert!(rel(v, pin) < 1e-9, "{radii:?}: {v} against the pin's {pin}");
        assert!((v - saved).abs() > 1e-6, "{radii:?}: {v}");
        // the rail on the top, at 5 - r(phi) from the axis
        let rail = top_points(&out, 6.0, |q| {
            let rho = fmath::hypot(q.x, q.y);
            rho > 4.1 && rho < 4.6
        });
        assert!(rail.len() >= 9, "{radii:?}: {}", rail.len());
        let worst = rail
            .iter()
            .map(|q| {
                let phi = fmath::atan2(q.y, q.x);
                let from_start = if start < 0.0 {
                    phi + PI / 3.0
                } else {
                    PI / 3.0 - phi
                };
                let r = radii[0] + (radii[1] - radii[0]) * from_start / (2.0 * PI / 3.0);
                ((5.0 - fmath::hypot(q.x, q.y)) - r).abs()
            })
            .fold(0.0_f64, f64::max);
        assert!(
            worst < 1e-9,
            "{radii:?}: the rail is {worst} off 5 - r(phi)"
        );
    }
}

/// The arc length of the ellipse `(8 cos t, 5 sin t)` from `t = 0` to `t` (64 pieces of
/// 8-point Gauss-Legendre: the speed is analytic, so this is exact to rounding).
fn ellipse_length(t: f64) -> f64 {
    const X: [f64; 4] = [
        0.183_434_642_495_649_8,
        0.525_532_409_916_329,
        0.796_666_477_413_626_7,
        0.960_289_856_497_536_3,
    ];
    const W: [f64; 4] = [
        0.362_683_783_378_362,
        0.313_706_645_877_887_3,
        0.222_381_034_453_374_5,
        0.101_228_536_290_376_3,
    ];
    let speed = |u: f64| fmath::hypot(8.0 * fmath::sin(u), 5.0 * fmath::cos(u));
    let n = 64;
    let h = t / f64::from(n);
    let mut sum = 0.0;
    for i in 0..n {
        let mid = h * (f64::from(i) + 0.5);
        for (x, w) in X.iter().zip(W) {
            sum += w * (speed(mid - 0.5 * h * x) + speed(mid + 0.5 * h * x));
        }
    }
    sum * 0.5 * h
}

/// The angle `t` of the point of the ellipse `(8 cos t, 5 sin t)` nearest `(x, y)` in its
/// first quadrant: a coarse scan, then Newton on `d/dt |e(t) - q|^2 / 2`.
fn ellipse_foot(x: f64, y: f64) -> f64 {
    let gap = |t: f64| fmath::hypot(8.0 * fmath::cos(t) - x, 5.0 * fmath::sin(t) - y);
    let mut t = (0..=1000)
        .map(|i| 0.5 * PI * f64::from(i) / 1000.0)
        .min_by(|a, b| gap(*a).total_cmp(&gap(*b)))
        .unwrap();
    for _ in 0..50 {
        let (c, s) = (fmath::cos(t), fmath::sin(t));
        let f = (8.0 * c - x) * (-8.0 * s) + (5.0 * s - y) * (5.0 * c);
        let df =
            64.0 * s * s + (8.0 * c - x) * (-8.0 * c) + 25.0 * c * c + (5.0 * s - y) * (-5.0 * s);
        t -= f / df;
    }
    t
}

/// The part 6 high between the axes and `edge`, its curved side from (8, 0) to (0, 5).
fn quarter(edge: Segment) -> Brep {
    let p = |x: f64, y: f64| Point2::new(x, y);
    prism(
        vec![
            edge,
            Segment::line(p(0.0, 5.0), p(0.0, 0.0)),
            Segment::line(p(0.0, 0.0), p(8.0, 0.0)),
        ],
        6.0,
    )
}

/// A curved edge whose parameter does not run with its length: the quarter ellipse's part, its
/// top elliptic edge rounded 1 to 2 from (8, 0, 6) and 2 to 1. The edge is a rational quadratic
/// NURBS curve (middle weight 1 / sqrt 2).
///
/// The volumes are integrals outside the kernel: at each height the balls' envelope cuts the
/// plane in the envelope of circles about the edge's inward offset, whose area is a line
/// integral, Gauss-Legendre by Chebyshev series; for a constant radius 1 the same integral
/// gives 186.350462890, scx's to 3e-9. The pin gives 183.549179620518 and 183.698369662401,
/// 3e-8 and 3e-9 of the whole from them. Read in the edge's own parameter, as before row
/// PF5833, the first is 183.280.
///
/// The rail's closed form (module docs): each of its points on the top is `1 + s / L` from the
/// ellipse, `s` its foot's arc length from (8, 0) and `L` the quarter's, and `2 - s / L` the
/// other way.
///
/// The body says it rests on the sampled map of the length whatever its trace owes: under
/// `Proofs::Prove`, and under `Proofs::Sample`, whose traces have a reason of their own.
#[test]
fn a_variable_round_of_a_quarter_ellipse_runs_with_its_length() {
    let p = |x: f64, y: f64| Point2::new(x, y);
    let w = core::f64::consts::FRAC_1_SQRT_2;
    let conic = Segment::conic(p(8.0, 0.0), p(8.0, 5.0), p(0.0, 5.0), w).unwrap();
    let whole = ellipse_length(0.5 * PI);
    for (held, edge) in [("ellipse", conic)] {
        for (radii, truth) in [([1.0, 2.0], 183.549_174_102), ([2.0, 1.0], 183.698_369_147)] {
            let b = quarter(edge);
            let e = edge_where(&b, |q| (q.z - 6.0).abs() < 1e-9 && q.x > 0.1 && q.y > 0.1);
            let out = round(&b, e, vertex_at(&b, [8.0, 0.0, 6.0]), radii);
            let v = vol(&out);
            assert!(rel(v, truth) < 1e-7, "{held} {radii:?}: {v}, not {truth}");
            let rail = top_points(&out, 6.0, |q| {
                let t = ellipse_foot(q.x, q.y);
                let d = fmath::hypot(8.0 * fmath::cos(t) - q.x, 5.0 * fmath::sin(t) - q.y);
                q.x > 0.1 && q.y > 0.1 && d > 0.5 && d < 2.5
            });
            assert!(rail.len() >= 9, "{held} {radii:?}: {}", rail.len());
            let worst = rail
                .iter()
                .map(|q| {
                    let t = ellipse_foot(q.x, q.y);
                    let d = fmath::hypot(8.0 * fmath::cos(t) - q.x, 5.0 * fmath::sin(t) - q.y);
                    let r = radii[0] + (radii[1] - radii[0]) * ellipse_length(t) / whole;
                    (d - r).abs()
                })
                .fold(0.0_f64, f64::max);
            assert!(worst < 1e-9, "{held} {radii:?}: the rail is {worst} off");
        }
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let b = quarter(edge);
            let e = edge_where(&b, |q| (q.z - 6.0).abs() < 1e-9 && q.x > 0.1 && q.y > 0.1);
            let owed = owed_by_round(&b, e, vertex_at(&b, [8.0, 0.0, 6.0]), proofs);
            assert!(
                owed.contains(&Owed::LawArcLength),
                "{held} {proofs:?}: {owed:?}"
            );
            if proofs == Proofs::Sample {
                assert!(
                    owed.len() > 1,
                    "{held}: the trace's own reason too: {owed:?}"
                );
            }
        }
    }
}

/// What the body of `edge` rounded 1 to 2 from `from` under `proofs` says it owes
/// ([`Brep::noted`]).
fn owed_by_round(body: &Brep, edge: EdgeId, from: VertexId, proofs: Proofs) -> Vec<Owed> {
    let law = [mm(1.0), mm(2.0)];
    let law = EdgeLaw::new(Measure::Radius, LawRound::RollingBall, &law, from).unwrap();
    let ask = BlendAsk {
        edges: vec![edge],
        size: Size::law(law),
        section: Section::Circle,
    };
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let got = blend_with(body, &[ask], &BlendOptions::default(), &mut cx).unwrap();
    got.done
        .body
        .noted()
        .iter()
        .filter_map(|b| match b {
            Basis::Sampled { owed } | Basis::Decided { owed } => Some(*owed),
            _ => None,
        })
        .collect()
}

/// A smooth break of a law on a curved edge whose parameter does not run with its length
/// (row PF5833, t2's review 1218zzGN): the quarter ellipse above rounded by the quadratic
/// B-spline law of control radii 1, 1.5, 2, 1.5 over the knots `0 0 0 0.5 1 1 1`, from either
/// end. scx cuts the edge at the break and blends each piece apart; the law's fraction 0.5 is
/// half the edge's length, so the cut lies where the edge's arc length is half its whole (the
/// map's inverse, not the parameter's half way), from the law's start either way the edge
/// runs. The two pieces meet on the top in one vertex, the ball's foot there square to the
/// edge at the break, `1.75` from it (the law at its knot).
#[test]
fn a_smooth_break_on_a_quarter_ellipse_is_cut_at_half_its_length() {
    let p = |x: f64, y: f64| Point2::new(x, y);
    let w = core::f64::consts::FRAC_1_SQRT_2;
    let whole = ellipse_length(0.5 * PI);
    for start in [[8.0, 0.0, 6.0], [0.0, 5.0, 6.0]] {
        let b = prism(
            vec![
                Segment::conic(p(8.0, 0.0), p(8.0, 5.0), p(0.0, 5.0), w).unwrap(),
                Segment::line(p(0.0, 5.0), p(0.0, 0.0)),
                Segment::line(p(0.0, 0.0), p(8.0, 0.0)),
            ],
            6.0,
        );
        let e = edge_where(&b, |q| (q.z - 6.0).abs() < 1e-9 && q.x > 0.1 && q.y > 0.1);
        let law = EdgeLaw::bspline(
            Measure::Radius,
            LawRound::RollingBall,
            2,
            &[0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0],
            &[mm(1.0), mm(1.5), mm(2.0), mm(1.5)],
            vertex_at(&b, start),
        )
        .unwrap();
        let ask = BlendAsk {
            edges: vec![e],
            size: Size::law(law),
            section: Section::Circle,
        };
        let got = with_cx(|cx| blend_with(&b, &[ask], &BlendOptions::default(), cx))
            .unwrap_or_else(|e| panic!("{start:?}: {e:?}"));
        assert_eq!(got.made.len(), 2, "{start:?}: one face a piece");
        let out = got.done.body;
        let class = with_cx(|cx| scx_check::check(&out, cx, Scope::Import).unwrap().class);
        assert_eq!(class, Class::Solid, "{start:?}");
        let gap = |q: Point3| {
            let t = ellipse_foot(q.x, q.y);
            (
                t,
                fmath::hypot(8.0 * fmath::cos(t) - q.x, 5.0 * fmath::sin(t) - q.y),
            )
        };
        let meets: Vec<Point3> = out
            .vertices()
            .map(scx_brep::Vertex::point)
            .filter(|q| (q.z - 6.0).abs() < 1e-9 && q.x > 0.1 && q.y > 0.1)
            .filter(|q| (0.5..2.5).contains(&gap(*q).1))
            .collect();
        assert_eq!(meets.len(), 1, "{start:?}: {meets:?}");
        let (t, d) = gap(meets[0]);
        let share = ellipse_length(t) / whole;
        assert!(
            (share - 0.5).abs() < 1e-9,
            "{start:?}: the break at {share} of the length"
        );
        assert!(
            (d - 1.75).abs() < 1e-9,
            "{start:?}: the ball at the break is {d}"
        );
    }
}

/// The parabola `(8 - 8 q^2, 10 q - 5 q^2)`, `q` from 0 to 1, from (8, 0) to (0, 5), square to
/// both axes: by `q` itself, or by `s` with `q = 0.8 s + 0.2 s^2` (a quartic, its speed another
/// function of the same place). One shape, held twice.
fn parabola(even: bool) -> Segment {
    if even {
        let p = |x: f64, y: f64| Point2::new(x, y);
        return Segment::parabola(p(8.0, 0.0), p(8.0, 5.0), p(0.0, 5.0));
    }
    parabola_by(0.8, 0.2)
}

/// The same parabola by `s`, `q = a s + k s^2` with `a + k = 1`: a quartic.
fn parabola_by(a: f64, k: f64) -> Segment {
    // powers of s, then degree 4 Bernstein values: b_i = sum_j C(i, j) / C(4, j) c_j
    let q2 = [0.0, 0.0, a * a, 2.0 * a * k, k * k];
    let q1 = [0.0, a, k, 0.0, 0.0];
    let choose = [
        [1.0, 0.0, 0.0, 0.0, 0.0],
        [1.0, 1.0, 0.0, 0.0, 0.0],
        [1.0, 2.0, 1.0, 0.0, 0.0],
        [1.0, 3.0, 3.0, 1.0, 0.0],
        [1.0, 4.0, 6.0, 4.0, 1.0],
    ];
    let pts: Vec<Point2> = (0..5)
        .map(|i| {
            let at = |c: &dyn Fn(usize) -> f64| -> f64 {
                (0..=i).map(|j| choose[i][j] / choose[4][j] * c(j)).sum()
            };
            let x = 8.0 - 8.0 * at(&|j| q2[j]);
            Point2::new(x, at(&|j| 10.0 * q1[j] - 5.0 * q2[j]))
        })
        .collect();
    Segment::bezier(&pts).unwrap()
}

/// The parabola's speed by `q`, and its curvature.
fn parabola_speed(q: f64) -> (f64, f64) {
    let v = fmath::hypot(16.0 * q, 10.0 * (1.0 - q));
    (v, 160.0 / (v * v * v))
}

/// `f` integrated from 0 to `q` over 32 pieces of 8-point Gauss-Legendre.
fn integral(q: f64, f: impl Fn(f64) -> f64) -> f64 {
    const X: [f64; 4] = [
        0.183_434_642_495_649_8,
        0.525_532_409_916_329,
        0.796_666_477_413_626_7,
        0.960_289_856_497_536_3,
    ];
    const W: [f64; 4] = [
        0.362_683_783_378_362,
        0.313_706_645_877_887_3,
        0.222_381_034_453_374_5,
        0.101_228_536_290_376_3,
    ];
    let half = q / 64.0;
    (0..32)
        .map(|i| {
            let mid = half * f64::from(2 * i + 1);
            let pair = |(x, w): (&f64, f64)| w * (f(mid - half * x) + f(mid + half * x));
            X.iter().zip(W).map(pair).sum::<f64>() * half
        })
        .sum()
}

/// The `q` of the parabola's point nearest `(x, y)`, and how far.
fn parabola_foot(x: f64, y: f64) -> (f64, f64) {
    let gap = |q: f64| (8.0 - 8.0 * q * q - x, 10.0 * q - 5.0 * q * q - y);
    let far = |q: f64| fmath::hypot(gap(q).0, gap(q).1);
    let mut q = (0..=1000)
        .map(|i| f64::from(i) / 1000.0)
        .min_by(|a, b| far(*a).total_cmp(&far(*b)))
        .unwrap();
    for _ in 0..50 {
        let ((gx, gy), (dx, dy)) = (gap(q), (-16.0 * q, 10.0 - 10.0 * q));
        q -= (gx * dx + gy * dy) / (dx * dx + dy * dy - 16.0 * gx - 10.0 * gy);
    }
    (q, far(q))
}

/// The parabola's part 6 high, its curved top edge rounded 1 to 2 and 2 to 1 by the rolling
/// ball: one answer however the edge's curve is held, the volume the outside integral gives
/// (as for the ellipse above; at a constant radius 1 it gives 197.787218075).
#[test]
fn a_round_does_not_depend_on_how_its_edges_curve_is_held() {
    for (radii, truth) in [([1.0, 2.0], 194.889_389_986), ([2.0, 1.0], 195.034_047_633)] {
        let v = [true, false].map(|even| {
            let b = quarter(parabola(even));
            let e = edge_where(&b, |q| (q.z - 6.0).abs() < 1e-9 && q.x > 0.1 && q.y > 0.1);
            vol(&round(&b, e, vertex_at(&b, [8.0, 0.0, 6.0]), radii))
        });
        for x in v {
            assert!(rel(x, truth) < 1e-7, "{radii:?}: {v:?}, not {truth}");
        }
    }
}

/// One law along a line 4 long and the parabola running on from it (row PF5833): it runs
/// evenly along the whole chain's length, however the parabola is held and from either end.
/// Every point of the rail on the top stands the law's radius at its foot's length off the
/// edge, across the joint and the law's smooth break, so both lie where the length puts them
/// and the radius changes at one rate per millimetre through the joint.
///
/// The rail is the net's fit within the body's resolution, 1e-5, between its stations (it is off
/// by 5e-6 there): shares by the parameter move it by far more.
///
/// The volume is a line integral: each section is square to the edge, and the ball's circle
/// leaves `d = r - sqrt(r^2 - (r - z)^2)` out at depth `z`, whose strip along an edge of
/// curvature `k` is `d - k d^2 / 2` a length. Over `z` that is
/// `(1 - pi / 4) r^2 - k (5 / 3 - pi / 2) r^3 / 2`.
#[test]
fn a_law_along_a_chain_runs_evenly_along_its_whole_length() {
    let p = |x: f64, y: f64| Point2::new(x, y);
    let top = |q: Point3| (q.z - 6.0).abs() < 1e-9;
    let curved = integral(1.0, |q| parabola_speed(q).0);
    let whole = 4.0 + curved;
    // the quadratic B-spline of these radii over the knots 0 0 0 0.7 1 1 1
    let radii = [1.0, 1.1, 1.5, 1.4];
    let radius = |x: f64| {
        let mix = |a: f64, b: f64, t: f64| a + (b - a) * t;
        let [a, b, c, d] = radii;
        let k = 0.7;
        if x < k {
            mix(mix(a, b, x / k), mix(b, c, x), x / k)
        } else {
            let t = (x - k) / (1.0 - k);
            mix(mix(b, c, x), mix(c, d, t), t)
        }
    };
    let c1 = 1.0 - 0.25 * PI;
    let c2 = 0.5 * (5.0 / 3.0 - 0.5 * PI);
    for even in [true, false] {
        let b = prism(
            vec![
                Segment::line(p(8.0, -4.0), p(8.0, 0.0)),
                parabola(even),
                Segment::line(p(0.0, 5.0), p(0.0, -4.0)),
                Segment::line(p(0.0, -4.0), p(8.0, -4.0)),
            ],
            6.0,
        );
        let arc = edge_where(&b, |q| top(q) && q.x > 0.1 && q.y > 0.1);
        let line = edge_where(&b, |q| top(q) && (q.x - 8.0).abs() < 1e-9 && q.y < -0.1);
        for back in [false, true] {
            let share = |s: f64| if back { 1.0 - s / whole } else { s / whole };
            let from = if back {
                [0.0, 5.0, 6.0]
            } else {
                [8.0, -4.0, 6.0]
            };
            let law = EdgeLaw::bspline(
                Measure::Radius,
                LawRound::CrossSection,
                2,
                &[0.0, 0.0, 0.0, 0.7, 1.0, 1.0, 1.0],
                &radii.map(mm),
                vertex_at(&b, from),
            )
            .unwrap();
            let ask = BlendAsk {
                edges: vec![line, arc],
                size: Size::law(law),
                section: Section::Circle,
            };
            let out = with_cx(|cx| blend_with(&b, &[ask], &BlendOptions::default(), cx))
                .unwrap_or_else(|e| panic!("{even} {back}: {e:?}"))
                .done
                .body;
            let removed = integral(4.0, |s| c1 * fmath::powi(radius(share(s)), 2))
                + integral(1.0, |q| {
                    let (v, k) = parabola_speed(q);
                    let r = radius(share(4.0 + integral(q, |q| parabola_speed(q).0)));
                    (c1 * r * r - c2 * k * r * r * r) * v
                });
            // under the line 8 by 4, under the parabola 100 / 3
            let truth = 6.0 * (32.0 + 100.0 / 3.0) - removed;
            let v = vol(&out);
            assert!(rel(v, truth) < 1e-7, "{even} {back}: {v}, not {truth}");
            let rail = top_points(&out, 6.0, |q| {
                q.x > 0.1 && q.x < 7.9 && q.y > -3.9 && q.y < 4.9
            });
            let (mut before, mut after, mut worst) = (0, 0, 0.0_f64);
            for q in rail {
                let (s, d) = if q.y < 0.0 {
                    before += 1;
                    (4.0 + q.y, 8.0 - q.x)
                } else {
                    after += 1;
                    let (at, d) = parabola_foot(q.x, q.y);
                    (4.0 + integral(at, |q| parabola_speed(q).0), d)
                };
                worst = worst.max((d - radius(share(s))).abs());
            }
            assert!(before >= 8 && after >= 8, "{before} {after}");
            assert!(worst < 1e-5, "{even} {back}: the rail is {worst} off");
        }
    }
}

/// Each edge of a chain reads the length or keeps its parameter by its own part of the law: a
/// law with a corner on a straight edge and a smooth break on the quarter ellipse running on
/// from it still runs with the ellipse's length. The smooth break at 0.7 of the law lies at
/// `(0.7 - s) / (1 - s)` of the ellipse's length, `s` the line's share, `4` over the whole. Asked from the
/// other end the same body comes out.
#[test]
fn a_corner_on_one_edge_leaves_the_next_running_with_its_length() {
    let p = |x: f64, y: f64| Point2::new(x, y);
    let w = core::f64::consts::FRAC_1_SQRT_2;
    let b = prism(
        vec![
            Segment::line(p(8.0, -4.0), p(8.0, 0.0)),
            Segment::conic(p(8.0, 0.0), p(8.0, 5.0), p(0.0, 5.0), w).unwrap(),
            Segment::line(p(0.0, 5.0), p(0.0, -4.0)),
            Segment::line(p(0.0, -4.0), p(8.0, -4.0)),
        ],
        6.0,
    );
    let top = |q: Point3| (q.z - 6.0).abs() < 1e-9;
    let arc = edge_where(&b, |q| top(q) && q.x > 0.1 && q.y > 0.1);
    let line = edge_where(&b, |q| top(q) && (q.x - 8.0).abs() < 1e-9 && q.y < -0.1);
    let s = 4.0 / (4.0 + ellipse_length(0.5 * PI));
    let expected = (0.7 - s) / (1.0 - s);
    // degree 2: a corner at 0.2 (a double knot) and a smooth break at 0.7
    let knots = [0.0, 0.0, 0.0, 0.2, 0.2, 0.7, 1.0, 1.0, 1.0];
    let radii = [1.0, 1.1, 1.0, 1.2, 1.5, 1.4];
    let mut volumes = Vec::new();
    for back in [false, true] {
        let (from, knots, radii) = if back {
            let mut k = knots.map(|x| 1.0 - x);
            let mut r = radii;
            k.reverse();
            r.reverse();
            ([0.0, 5.0, 6.0], k, r)
        } else {
            ([8.0, -4.0, 6.0], knots, radii)
        };
        let law = EdgeLaw::bspline(
            Measure::Radius,
            LawRound::CrossSection,
            2,
            &knots,
            &radii.map(mm),
            vertex_at(&b, from),
        )
        .unwrap();
        assert!(!law.reads_length([0.0, 1.0]), "a corner inside");
        let (first, second) = if back { (1.0 - s, 1.0) } else { (0.0, s) };
        assert!(!law.reads_length([first, second]), "the line's part");
        // a corner exactly at the end of an edge's part is inside neither edge
        let at = if back { 0.8 } else { 0.2 };
        assert!(law.reads_length([0.0, at]) && law.reads_length([1.0, at]));
        let ask = BlendAsk {
            edges: vec![line, arc],
            size: Size::law(law),
            section: Section::Circle,
        };
        let out = with_cx(|cx| blend_with(&b, &[ask], &BlendOptions::default(), cx))
            .unwrap_or_else(|e| panic!("{back}: {e:?}"))
            .done
            .body;
        let shares: Vec<f64> = out
            .vertices()
            .map(scx_brep::Vertex::point)
            .filter(|q| top(*q) && q.x > 0.1 && q.y > 0.1)
            .map(|q| ellipse_length(ellipse_foot(q.x, q.y)) / ellipse_length(0.5 * PI))
            .filter(|x| (0.05..0.95).contains(x))
            .collect();
        assert_eq!(shares.len(), 1, "{back}: {shares:?}");
        assert!((shares[0] - expected).abs() < 1e-9, "{shares:?} {expected}");
        volumes.push(vol(&out));
    }
    assert!(rel(volumes[0], volumes[1]) < 1e-9, "{volumes:?}");
}

/// A D prism 6 high, its round side the cubic of controls (0, -5), (4, -5), (7, 2), (0, 5),
/// its top edge there rounded 1 to 2 from (0, -5, 6) (row PF5856), 2 to 1 and 2 to 1.5 (row
/// PF7460). Its least curvature radius is 24 / 7, so no ball folds; it leaves the flat side at
/// (0, 5) aslant.
///
/// The volumes are the outside integral of the ellipse above, which gives 176.278481214 for a
/// constant radius 2. The pin's are 180.727451530810 for 1 to 2 and 180.710843220804 for 2 to 1;
/// 2 to 1.5 was not asked of it.
///
/// A radius falling toward the aslant end turns the balls' touch circles outward there: the
/// round's cut by the flat side runs 2.6e-4 of the edge's parameter past its end (2 to 1) and
/// comes back, so the round must be run on past that end for one curve to hold the cut.
#[test]
fn a_variable_round_of_a_cubic_side_builds() {
    let p = |x: f64, y: f64| Point2::new(x, y);
    let side = Segment::cubic(p(0.0, -5.0), p(4.0, -5.0), p(7.0, 2.0), p(0.0, 5.0));
    let b = prism(vec![side, Segment::line(p(0.0, 5.0), p(0.0, -5.0))], 6.0);
    let e = edge_where(&b, |q| (q.z - 6.0).abs() < 1e-9 && q.x > 0.1);
    for (radii, want) in [
        ([1.0, 2.0], 180.727_449_762),
        ([2.0, 1.0], 180.710_843_220),
        ([2.0, 1.5], 178.678_783_192),
    ] {
        let v = vol(&round(&b, e, vertex_at(&b, [0.0, -5.0, 6.0]), radii));
        assert!(rel(v, want) < 1e-7, "{radii:?}: {v} for {want}");
    }
}

/// The round of the cubic side falling 2 to 1 toward its aslant end (row PF7460, above) with
/// every face held as a NURBS surface and geometry promotion off, certified and sampled: the
/// flat faces have knot lines of their own then, and the round is the same solid.
#[test]
fn a_falling_round_of_a_cubic_side_builds_on_its_nurbs_twin() {
    let p = |x: f64, y: f64| Point2::new(x, y);
    let side = Segment::cubic(p(0.0, -5.0), p(4.0, -5.0), p(7.0, 2.0), p(0.0, 5.0));
    let b = prism(vec![side, Segment::line(p(0.0, 5.0), p(0.0, -5.0))], 6.0);
    let twin = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
    for (what, body) in [("analytic", &b), ("twin", &twin)] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let e = edge_where(body, |q| (q.z - 6.0).abs() < 1e-9 && q.x > 0.1);
            let from = vertex_at(body, [0.0, -5.0, 6.0]);
            let law = EdgeLaw::new(
                Measure::Radius,
                LawRound::RollingBall,
                &[mm(2.0), mm(1.0)],
                from,
            );
            let ask = BlendAsk {
                edges: vec![e],
                size: Size::law(law.unwrap()),
                section: Section::Circle,
            };
            let doc = Document::default();
            let settings = Settings::new()
                .with_proofs(proofs)
                .with_geometry_promotion_disabled(true);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let out = blend_with(body, &[ask], &BlendOptions::default(), &mut cx)
                .unwrap_or_else(|e| panic!("{what} {proofs:?}: {e:?}"))
                .done
                .body;
            let class = with_cx(|cx| scx_check::check(&out, cx, Scope::Import).unwrap().class);
            assert_eq!(class, Class::Solid, "{what} {proofs:?}");
            let v = vol(&out);
            assert!(rel(v, 180.710_843_220) < 1e-7, "{what} {proofs:?}: {v}");
            assert_eq!(out.faces().count(), 5, "{what} {proofs:?}");
        }
    }
}

/// A rim that nearly closes, its ends 0.6 rad apart across a slot to the axis: the round's
/// surface runs on past both ends, and must not run round into itself. A cylinder of radius 5,
/// 6 high, rounded 1 to 2. It is its own mirror image in y = 0, so 2 to 1 has the same volume,
/// the outside integral of the ellipse above.
#[test]
fn a_variable_round_of_a_nearly_closed_rim_builds() {
    let (x, y) = (5.0 * fmath::cos(0.3), 5.0 * fmath::sin(0.3));
    let (from, to) = (Point2::new(x, y), Point2::new(x, -y));
    let o = Point2::new(0.0, 0.0);
    let rim = Segment::ellipse(o, Vec2::new(5.0, 0.0), 1.0, [from, to], Sense::Forward);
    for radii in [[1.0, 2.0], [2.0, 1.0]] {
        let b = prism(vec![rim, Segment::line(to, o), Segment::line(o, from)], 6.0);
        let e = edge_where(&b, |q| (q.z - 6.0).abs() < 1e-9 && q.x < -4.5);
        let v = vol(&round(&b, e, vertex_at(&b, [x, y, 6.0]), radii));
        assert!(rel(v, 413.040_174_791) < 1e-7, "{radii:?}: {v}");
    }
}
