// Written for solidcorex. Apache-2.0.
//! `intersect_curve` against testkit T2 (`curve_surface`, exact roots in double-double) and
//! the exact checks of 63 §4.2 (SU6):
//! - every point lies on the curve at its `t`, within `tol` of the surface (a crossing
//!   within a few ulps of the model), and its uv's surface point is its foot;
//! - every root T2 finds inside the extents is reported: a simple root as a crossing at it,
//!   or inside a tangent where roots closer than `tol` tells apart merge; no crossing is
//!   reported where T2 has no root;
//! - near-tangent curves built at a surface point, offset by fractions and multiples of
//!   `tol`: one tangent within `tol`, two crossings or none past it, as T2 has them;
//! - curves built on each surface overlap it, and T2 calls them on the surface;
//! - the cone's far nappe, `se` clipping, NURBS, the budget and the stop.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::float_cmp,
    clippy::panic
)]

use core::f64::consts::{PI, TAU};

use scx_base::hash::Rng;
use scx_curve::{Circle, Curve, Ellipse, Hyperbola, Line, Parabola};
use scx_num::budget::{Budget, Stop};
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::{
    Aim, Bracket, ClosedCrossing, Cone, Contact, CurveSurfaceHit, Cylinder, OnSurface, Plane,
    Sphere, Surface, SurfaceError, Torus, closed_crossing, curve_on_surface, curve_point_past,
    curve_surface_end_gaps, curve_surface_gap, intersect_curve, intersect_curve_apart,
};
use scx_testkit::analytic;
use scx_testkit::curve_surface::{self as t2, CurveKind, Meeting, SurfaceKind};
use scx_testkit::dd::Dd;
use scx_testkit::sample;

/// The model's size: frames within 10 of the origin, radii up to 20.
const SIZE: f64 = 20.0;
/// A crossing's point is a root of the equation to its rounding: a few ulps of the model.
const ROOT: f64 = 1e-11 * SIZE;
/// The far end of an unbounded parameter.
const FAR: f64 = 1e6;

fn len(x: f64) -> Length {
    Length::from_mm(x)
}

fn arr(v: Vec3) -> [f64; 3] {
    [v.x, v.y, v.z]
}

fn frame(rng: &mut Rng) -> Frame {
    let f = sample::frame(rng, 10.0);
    let v = |a: [f64; 3]| Vec3::new(a[0], a[1], a[2]);
    Frame::new(
        Point3::new(f.origin[0], f.origin[1], f.origin[2]),
        v(f.z),
        v(f.x),
    )
    .unwrap()
}

fn sense(rng: &mut Rng) -> Sense {
    if rng.next_f64() < 0.5 {
        Sense::Forward
    } else {
        Sense::Reversed
    }
}

fn between(rng: &mut Rng, lo: f64, hi: f64) -> f64 {
    lo + (hi - lo) * rng.next_f64()
}

fn unit(rng: &mut Rng) -> Vec3 {
    let d = sample::direction(rng);
    Vec3::new(d[0], d[1], d[2])
}

/// The testkit frame: `x`, `y` turned over by `y_sign`, `z` by `z_sign`.
fn kit(f: &Frame, y_sign: f64, z_sign: f64) -> analytic::Frame {
    analytic::Frame {
        origin: f.origin().to_array(),
        x: arr(*f.x()),
        y: arr(*f.y() * y_sign),
        z: arr(*f.z() * z_sign),
    }
}

// ---------------------------------------------------------------- the inputs

/// A surface and its T2 twin.
#[derive(Clone)]
struct Surf {
    s: Surface,
    kit: SurfaceKind,
}

fn plane(f: Frame) -> Surf {
    Surf {
        s: Plane::new(f).into(),
        kit: SurfaceKind::Plane(analytic::Plane {
            frame: kit(&f, 1.0, 1.0),
        }),
    }
}

fn cylinder(f: Frame, r: f64, s: Sense) -> Surf {
    Surf {
        s: Cylinder::new(f, len(r), s).unwrap().into(),
        kit: SurfaceKind::Cylinder(analytic::Cylinder {
            frame: kit(&f, 1.0, s.sign()),
            radius: r,
        }),
    }
}

/// A cone; T2's half-angle is positive, so a negative one turns its `z` over.
fn cone(f: Frame, r: f64, angle: f64, s: Sense) -> Surf {
    Surf {
        s: Cone::new(f, len(r), angle, s).unwrap().into(),
        kit: SurfaceKind::Cone(analytic::Cone {
            frame: kit(&f, 1.0, s.sign() * angle.signum()),
            radius: r,
            semi_angle: angle.abs(),
        }),
    }
}

fn sphere(f: Frame, r: f64, s: Sense) -> Surf {
    Surf {
        s: Sphere::new(f, len(r), s).unwrap().into(),
        kit: SurfaceKind::Sphere(analytic::Sphere {
            frame: kit(&f, 1.0, s.sign()),
            radius: r,
        }),
    }
}

fn torus(f: Frame, big: f64, small: f64, s: Sense) -> Surf {
    Surf {
        s: Torus::new(f, len(big), len(small), s).unwrap().into(),
        kit: SurfaceKind::Torus(analytic::Torus {
            frame: kit(&f, 1.0, s.sign()),
            major: big,
            minor: small,
        }),
    }
}

/// One random surface of each kind.
fn surfaces(rng: &mut Rng) -> Vec<Surf> {
    let mut out = Vec::new();
    let f = frame(rng);
    out.push(plane(f));
    let (f, s) = (frame(rng), sense(rng));
    out.push(cylinder(f, between(rng, 0.5, 20.0), s));
    let (f, s) = (frame(rng), sense(rng));
    let angle = between(rng, 0.1, 1.3) * if rng.next_f64() < 0.5 { 1.0 } else { -1.0 };
    let r = if rng.next_f64() < 0.2 {
        0.0
    } else {
        between(rng, 0.5, 10.0)
    };
    out.push(cone(f, r, angle, s));
    let (f, s) = (frame(rng), sense(rng));
    out.push(sphere(f, between(rng, 0.5, 20.0), s));
    let (f, s) = (frame(rng), sense(rng));
    let big = between(rng, 2.0, 15.0);
    out.push(torus(f, big, big * between(rng, 0.2, 0.9), s));
    out
}

/// A curve, its T2 twin and its extent.
#[derive(Clone)]
struct Path {
    c: Curve,
    kit: CurveKind,
    ce: Extent1d,
}

fn line(origin: Point3, direction: Vec3, half: f64) -> Path {
    Path {
        c: Line::new(origin, direction).unwrap().into(),
        kit: CurveKind::Line(analytic::Line {
            origin: origin.to_array(),
            direction: arr(direction),
        }),
        ce: Extent1d::new(-half, half).unwrap(),
    }
}

fn circle(f: Frame, r: f64, s: Sense, ce: Extent1d) -> Path {
    Path {
        c: Circle::new(f, len(r), s).unwrap().into(),
        kit: CurveKind::Circle(analytic::Circle {
            frame: kit(&f, s.sign(), 1.0),
            radius: r,
        }),
        ce,
    }
}

fn ellipse(f: Frame, a: f64, b: f64, s: Sense, ce: Extent1d) -> Path {
    Path {
        c: Ellipse::new(f, len(a), len(b), s).unwrap().into(),
        kit: CurveKind::Ellipse(analytic::Ellipse {
            frame: kit(&f, s.sign(), 1.0),
            semi_x: a,
            semi_y: b,
        }),
        ce,
    }
}

fn parabola(f: Frame, focal: f64, s: Sense, ce: Extent1d) -> Path {
    Path {
        c: Parabola::new(f, len(focal), s).unwrap().into(),
        kit: CurveKind::Parabola(analytic::Parabola {
            frame: kit(&f, s.sign(), 1.0),
            focal,
        }),
        ce,
    }
}

fn hyperbola(f: Frame, a: f64, b: f64, s: Sense, ce: Extent1d) -> Path {
    Path {
        c: Hyperbola::new(f, len(a), len(b), s).unwrap().into(),
        kit: CurveKind::Hyperbola(analytic::Hyperbola {
            frame: kit(&f, s.sign(), 1.0),
            semi_x: a,
            semi_y: b,
        }),
        ce,
    }
}

/// Whether `t` parameterises the curve as a line does: not an angle.
fn open(k: &CurveKind) -> bool {
    matches!(
        k,
        CurveKind::Line(_) | CurveKind::Parabola(_) | CurveKind::Hyperbola(_)
    )
}

fn turn() -> Extent1d {
    Extent1d::new(0.0, TAU).unwrap()
}

/// Random curves about `o`: lines, circles and ellipses over a turn and over an arc,
/// parabolas and hyperbolas over a stretch about the vertex and one off it.
fn curves(rng: &mut Rng, o: Point3) -> Vec<Path> {
    let mut out = Vec::new();
    for _ in 0..3 {
        let p = o + unit(rng) * between(rng, 0.0, 15.0);
        out.push(line(p, unit(rng) * between(rng, 0.5, 2.0), 60.0));
    }
    for i in 0..4 {
        let c = o + unit(rng) * between(rng, 0.0, 12.0);
        let f = Frame::new(c, unit(rng), unit(rng)).unwrap();
        let ce = if i % 2 == 0 {
            turn()
        } else {
            let lo = between(rng, -7.0, 7.0);
            Extent1d::new(lo, lo + between(rng, 0.5, 6.0)).unwrap()
        };
        let a = between(rng, 0.5, 15.0);
        let s = sense(rng);
        if i < 2 {
            out.push(circle(f, a, s, ce));
        } else {
            out.push(ellipse(f, a, a * between(rng, 0.2, 1.0), s, ce));
        }
    }
    for i in 0..4 {
        let c = o + unit(rng) * between(rng, 0.0, 12.0);
        let f = Frame::new(c, unit(rng), unit(rng)).unwrap();
        let s = sense(rng);
        let a = between(rng, 0.5, 10.0);
        if i < 2 {
            let lo = if i == 0 {
                -3.0
            } else {
                between(rng, -3.0, 2.0)
            };
            let ce = Extent1d::new(lo, lo + between(rng, 0.5, 5.0)).unwrap();
            out.push(parabola(f, a, s, ce));
        } else {
            let lo = if i == 2 {
                -2.0
            } else {
                between(rng, -2.5, 1.5)
            };
            let ce = Extent1d::new(lo, lo + between(rng, 0.5, 4.0)).unwrap();
            out.push(hyperbola(f, a, a * between(rng, 0.2, 2.0), s, ce));
        }
    }
    out
}

/// The surface's whole domain, the unbounded ends at [`FAR`].
fn full(s: &Surface) -> Extent2d {
    let side = |d: ParamDomain| match d {
        ParamDomain::Periodic { period, base, .. } => (base, base + period),
        ParamDomain::Bounded(e) => (e.min(), e.max()),
        ParamDomain::AtLeast { from, .. } => (from, FAR),
        ParamDomain::AtMost { to, .. } => (-FAR, to),
        _ => (-FAR, FAR),
    };
    let d = s.domain();
    let (u, v) = (side(d.u), side(d.v));
    Extent2d::from_bounds(u.0, v.0, u.1, v.1).unwrap()
}

/// The resolution whose zone is `mm` millimetres.
fn zone(mm: f64) -> Resolution {
    Resolution::new(len(mm)).unwrap()
}

fn run(p: &Path, s: &Surf, se: &Extent2d, tol: f64) -> Result<Vec<CurveSurfaceHit>, SurfaceError> {
    intersect_curve(
        &p.c,
        &p.ce,
        &s.s,
        se,
        zone(tol),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
}

// ---------------------------------------------------------------- the checks

fn dd3(v: [Dd; 3]) -> Point3 {
    Point3::new(v[0].to_f64(), v[1].to_f64(), v[2].to_f64())
}

/// T2's roots inside the extents: the point and multiplicity.
fn truth(p: &Path, s: &Surf) -> Option<Vec<(Point3, u32, f64)>> {
    match t2::intersect(&p.kit, &s.kit).unwrap() {
        Meeting::OnSurface => None,
        Meeting::Points(hits) => Some(
            hits.into_iter()
                .filter(|h| h.pin_uv.is_some())
                .filter(|h| {
                    let t = h.t.to_f64();
                    let (lo, hi) = (p.ce.min(), p.ce.max());
                    match p.kit {
                        ref k if open(k) => (lo..=hi).contains(&t),
                        _ => {
                            hi - lo >= TAU || {
                                let t = t + TAU * ((lo - t) / TAU).ceil();
                                t <= hi + 1e-12
                            }
                        }
                    }
                })
                .map(|h| (dd3(h.point), h.multiplicity, h.t.to_f64()))
                .collect(),
        ),
    }
}

#[derive(Default, Debug)]
struct Stats {
    pairs: usize,
    roots: usize,
    crossings: usize,
    tangents: usize,
    overlaps: usize,
    worst_crossing: f64,
    worst_by_kind: [f64; 5],
    /// Crossings by a parabola or a hyperbola.
    open_crossings: usize,
}

fn kind(s: &Surface) -> usize {
    match s {
        Surface::Plane(_) => 0,
        Surface::Cylinder(_) => 1,
        Surface::Cone(_) => 2,
        Surface::Sphere(_) => 3,
        _ => 4,
    }
}

/// Whether the curve stays within `tol` of the surface from `from` to `to` (the shorter
/// way round a conic), on 32 samples.
fn joined(p: &Path, s: &Surf, tol: f64, from: f64, to: f64) -> bool {
    let to = match p.kit {
        ref k if open(k) => to,
        _ => from + (to - from + PI).rem_euclid(TAU) - PI,
    };
    (0..=32).all(|i| {
        let t = from + (to - from) * f64::from(i) / 32.0;
        let d = t2::distance(&s.kit, p.c.point(t).to_array()).unwrap();
        d <= tol * 1.01 + ROOT
    })
}

/// The exact checks on one answer; panics with the case on a failure.
fn check(p: &Path, s: &Surf, se: &Extent2d, tol: f64, hits: &[CurveSurfaceHit], stats: &mut Stats) {
    stats.pairs += 1;
    let Some(roots) = truth(p, s) else {
        assert!(
            matches!(hits, [CurveSurfaceHit::Overlap { .. }]),
            "T2 has the curve on the surface: {hits:?}"
        );
        stats.overlaps += 1;
        return;
    };
    stats.roots += roots.len();
    // A tangent stands for the roots it is joined to by a stretch of curve within `tol`
    // of the surface (roots closer than `tol` tells apart).
    let joined = |from: f64, to: f64| joined(p, s, tol, from, to);
    let mut points = Vec::new();
    for h in hits {
        let CurveSurfaceHit::Point {
            t,
            uv,
            point,
            contact,
        } = *h
        else {
            panic!("an overlap where T2 has points {roots:?}: {hits:?}");
        };
        assert_eq!(point, p.c.point(t), "the point is the curve's at t");
        assert!(se.contains_point(uv, 0.0), "{uv:?} outside {se:?}");
        let d = t2::distance(&s.kit, point.to_array()).unwrap();
        let foot = s.s.point(uv);
        assert!(
            (foot - point).length() <= d * 1.01 + ROOT,
            "the uv's point {foot:?} is not the foot of {point:?} ({d})"
        );
        match contact {
            Contact::Crossing => {
                stats.crossings += 1;
                if !matches!(p.kit, CurveKind::Line(_)) && open(&p.kit) {
                    stats.open_crossings += 1;
                }
                let near = roots
                    .iter()
                    .map(|(q, ..)| (*q - point).length())
                    .fold(f64::INFINITY, f64::min);
                stats.worst_crossing = stats.worst_crossing.max(near);
                let k = kind(&s.s);
                stats.worst_by_kind[k] = stats.worst_by_kind[k].max(near);
                assert!(
                    near <= ROOT,
                    "a crossing {near} from T2's roots {roots:?}: {hits:?}"
                );
            }
            Contact::Tangent => {
                stats.tangents += 1;
                assert!(
                    d <= tol * (1.0 + 1e-9) + ROOT,
                    "a tangent {d} from the surface"
                );
            }
        }
        points.push((point, contact, t));
    }
    for (q, m, tq) in &roots {
        let found = points.iter().any(|(pt, c, t)| {
            let gap = (*pt - *q).length();
            match c {
                Contact::Crossing => *m == 1 && gap <= ROOT,
                Contact::Tangent => joined(*t, *tq),
            }
        });
        assert!(found, "T2's root {q:?} ({m}) missed: {hits:?}");
    }
}

// ---------------------------------------------------------------- the tests

#[test]
fn random_pairs_match_t2() {
    let mut stats = Stats::default();
    for seed in 0..40 {
        let mut rng = Rng::new(0x5_06_00 + seed);
        for s in surfaces(&mut rng) {
            let se = full(&s.s);
            let o = Point3::new(s.kit_origin()[0], s.kit_origin()[1], s.kit_origin()[2]);
            for p in curves(&mut rng, o) {
                for tol in [1e-6, 1e-3] {
                    let hits = run(&p, &s, &se, tol).unwrap();
                    check(&p, &s, &se, tol, &hits, &mut stats);
                }
            }
        }
    }
    eprintln!("{stats:?}");
    assert!(
        stats.crossings > 1000 && stats.open_crossings > 300,
        "{stats:?}"
    );
}

/// The largest coordinate magnitude of `p`.
fn inf(p: Point3) -> f64 {
    p.x.abs().max(p.y.abs()).max(p.z.abs())
}

/// The curve's frame origin (a line's origin).
fn curve_origin(c: &Curve) -> Point3 {
    match c {
        Curve::Line(k) => k.origin(),
        Curve::Circle(k) => k.frame().origin(),
        Curve::Ellipse(k) => k.frame().origin(),
        Curve::Parabola(k) => k.frame().origin(),
        Curve::Hyperbola(k) => k.frame().origin(),
        _ => unreachable!("the closed-form curves only"),
    }
}

/// PF3793: the solve error along the curve, 16 ulps (scx-boolean's
/// `COORD_ROUNDINGS`) of its coordinates, twice the frames' origins and the surface
/// equation's terms ([`closed_crossing`]), over the sine of the curve's angle to the surface.
fn crossing_bound(point: Point3, origins: f64, x: ClosedCrossing) -> f64 {
    16.0 * f64::EPSILON * (inf(point) + 2.0 * origins + x.terms) / x.sine
}

/// Every crossing `intersect_curve` solves in closed form stands within its
/// stated error of T2's exact root (double-double).
/// The model is first order; crossings closer to tangent than a millionth are left to the
/// tangent rule and not read here.
#[test]
fn closed_crossings_stand_within_their_stated_error() {
    let (mut crossings, mut worst) = (0_usize, 0.0_f64);
    for seed in 0..40 {
        let mut rng = Rng::new(0x5_06_00 + seed);
        for s in surfaces(&mut rng) {
            let se = full(&s.s);
            let o = Point3::new(s.kit_origin()[0], s.kit_origin()[1], s.kit_origin()[2]);
            for p in curves(&mut rng, o) {
                let Some(roots) = truth(&p, &s) else {
                    continue;
                };
                for h in run(&p, &s, &se, 1e-6).unwrap() {
                    let CurveSurfaceHit::Point {
                        t,
                        point,
                        contact: Contact::Crossing,
                        ..
                    } = h
                    else {
                        continue;
                    };
                    let x = closed_crossing(&p.c, &p.ce, &s.s, t).expect("a closed form");
                    if x.sine < 1e-6 {
                        continue;
                    }
                    let near = roots
                        .iter()
                        .map(|(q, ..)| (*q - point).length())
                        .fold(f64::INFINITY, f64::min);
                    let origins = inf(o).max(inf(curve_origin(&p.c)));
                    let bound = crossing_bound(point, origins, x);
                    worst = worst.max(near / bound);
                    crossings += 1;
                    assert!(
                        near <= bound,
                        "a crossing {near:e} from T2's root, past its stated {bound:e} \
                         ({x:?}): {point:?} on {:?}",
                        s.s
                    );
                }
            }
        }
    }
    eprintln!("{crossings} crossings, the worst at {worst} of its stated error");
    assert!(crossings > 1000, "{crossings}");
}

/// #2306: at each offset tilt a tangent through all six grazing angles.
/// At the equator the curved surfaces have the same radius. Even at sine
/// 1e-6 the chord dips about r * sine² / 2 = 1e-8 mm into the circle, so
/// a 1e-9 mm zone separates the two crossings from a single touch.
#[test]
fn grazing_line_crossings_stand_within_their_stated_error() {
    let r = 20_000.0;
    let angle = PI / 4.0;
    let mut worst = 0.0_f64;
    for offset in [0.0, 1_000.0, 1_000_000.0] {
        let o = Point3::new(offset, 0.0, 0.0);
        let f = Frame::new(o, Vec3::Z, Vec3::X).unwrap();
        let tilted = Frame::new(o, Vec3::new(3.0, 4.0, 0.0), Vec3::Z).unwrap();
        let rim = |tangent: Vec3, radial: f64| {
            let d = tangent * (1.0 - radial * radial).sqrt() + Vec3::X * radial;
            line(o + Vec3::X * r, d, r / 2.0)
        };
        for sine in [1e-6_f64, 1e-5, 1e-4, 1e-3, 1e-2, 1e-1] {
            // Cross the inclined plane a quarter radius along the line.
            let normal = *tilted.z();
            let d = *tilted.y() * (1.0 - sine * sine).sqrt() + normal * sine;
            let across = line(o - normal * (r / 4.0 * sine), d, r / 2.0);
            let forward = Sense::Forward;
            for (s, p, count) in [
                (plane(tilted), across, 1),
                (cylinder(f, r, forward), rim(Vec3::Y, sine), 2),
                (sphere(f, r, forward), rim(Vec3::Z, sine), 2),
                (torus(f, 0.75 * r, 0.25 * r, forward), rim(Vec3::Y, sine), 2),
                // The cone's unit normal projects onto the radius by cos(angle).
                (
                    cone(f, r, angle, forward),
                    rim(Vec3::Y, sine / fmath::cos(angle)),
                    2,
                ),
            ] {
                let case = || format!("{:?}, offset {offset}, sine {sine:e}", s.kit);
                let roots = truth(&p, &s).expect("isolated roots");
                let hits =
                    run(&p, &s, &full(&s.s), 1e-9).unwrap_or_else(|e| panic!("{}: {e}", case()));
                assert_eq!(roots.len(), count, "{}", case());
                assert_eq!(hits.len(), count, "{}: {hits:?}", case());
                // Both lists are ordered along the line. Check each root once,
                // including the smallest angle even if its sine rounds down.
                for (hit, (q, multiplicity, _)) in hits.iter().zip(roots) {
                    assert_eq!(multiplicity, 1, "{}", case());
                    let CurveSurfaceHit::Point {
                        t,
                        point,
                        contact: Contact::Crossing,
                        ..
                    } = *hit
                    else {
                        panic!("{}: {hit:?}", case());
                    };
                    let x = closed_crossing(&p.c, &p.ce, &s.s, t).expect("a closed form");
                    assert!((x.sine - sine).abs() < 0.01 * sine, "{}: {x:?}", case());
                    let error = point.distance(q);
                    let bound = crossing_bound(point, inf(o).max(inf(curve_origin(&p.c))), x);
                    assert!(
                        error <= bound,
                        "{}: {error:e} from {q:?}, past {bound:e}",
                        case()
                    );
                    worst = worst.max(error / bound);
                }
            }
        }
    }
    eprintln!("worst grazing crossing at {worst} of its stated error");
    assert!(
        worst > 0.01,
        "no crossing would catch a hundredfold reduction"
    );
}

impl Surf {
    fn kit_origin(&self) -> [f64; 3] {
        match &self.kit {
            SurfaceKind::Plane(k) => k.frame.origin,
            SurfaceKind::Cylinder(k) => k.frame.origin,
            SurfaceKind::Cone(k) => k.frame.origin,
            SurfaceKind::Sphere(k) => k.frame.origin,
            SurfaceKind::Torus(k) => k.frame.origin,
        }
    }
}

/// A uv well inside the surface's domain, off a cone's apex and a sphere's poles.
fn interior_uv(rng: &mut Rng, s: &Surface) -> Point2 {
    let u = rng.next_f64();
    match s {
        Surface::Plane(_) => Point2::new(between(rng, -5.0, 5.0), between(rng, -5.0, 5.0)),
        Surface::Cylinder(c) => Point2::new(u * TAU * c.radius().mm(), between(rng, -5.0, 5.0)),
        Surface::Cone(c) => {
            let k = fmath::tan(c.half_angle());
            let rho = between(rng, 0.5, 5.0);
            Point2::new(u, (rho - c.radius().mm()) / k)
        }
        Surface::Sphere(_) => Point2::new(u, between(rng, 0.15, 0.85)),
        Surface::Torus(_) => Point2::new(u, rng.next_f64()),
        _ => unreachable!(),
    }
}

#[test]
fn near_tangents_classify_at_the_tolerance() {
    let mut stats = Stats::default();
    let (mut touches, mut misses, mut pairs) = (0, 0, 0);
    for seed in 0..4 {
        let mut rng = Rng::new(0x5_06_01 + seed);
        for s in surfaces(&mut rng) {
            let se = full(&s.s);
            for tol in [1e-6, 1e-3] {
                let uv = interior_uv(&mut rng, &s.s);
                let at = s.s.point(uv);
                let n = s.s.normal(uv, [Approach::Below; 2]).unwrap().as_vec();
                let t1 = n.cross(unit(&mut rng)).normalized().unwrap().as_vec();
                for delta in [
                    0.0,
                    1e-9,
                    -1e-9,
                    0.5 * tol,
                    -0.5 * tol,
                    2.0 * tol,
                    -2.0 * tol,
                ] {
                    let q = at + n * delta;
                    let mut paths = Vec::new();
                    if !matches!(s.s, Surface::Plane(_)) {
                        paths.push(line(q, t1, 30.0));
                    }
                    // A conic through `q` along `t1`, curving away from `n` or toward it.
                    for side in [1.0, -1.0] {
                        let a = between(&mut rng, 0.5, 15.0);
                        let x = n * -side;
                        let f = Frame::new(q - x * a, x.cross(t1), x).unwrap();
                        paths.push(circle(f, a, Sense::Forward, turn()));
                        let b = a * between(&mut rng, 0.3, 0.9);
                        paths.push(ellipse(f, a, b, Sense::Forward, turn()));
                    }
                    for p in paths {
                        let hits = run(&p, &s, &se, tol).unwrap();
                        check(&p, &s, &se, tol, &hits, &mut stats);
                        let near: Vec<_> = hits
                            .iter()
                            .filter_map(|h| match h {
                                CurveSurfaceHit::Point {
                                    t, point, contact, ..
                                } if if delta.abs() < tol {
                                    joined(&p, &s, tol, *t, 0.0)
                                } else {
                                    (*point - at).length() < 0.2
                                } =>
                                {
                                    Some(*contact)
                                }
                                _ => None,
                            })
                            .collect();
                        let kit = truth(&p, &s)
                            .map(|r| r.iter().filter(|(q, ..)| (*q - at).length() < 0.2).count());
                        pairs += 1;
                        if delta.abs() < tol {
                            // Within the tolerance: one touch, unless the curve osculates
                            // so closely that it stays within `tol` across the window.
                            if !hits
                                .iter()
                                .any(|h| matches!(h, CurveSurfaceHit::Overlap { .. }))
                            {
                                assert_eq!(near, [Contact::Tangent], "delta {delta}: {hits:?}");
                                touches += 1;
                            }
                        } else if kit == Some(0) {
                            assert!(near.is_empty(), "delta {delta} misses: {hits:?}");
                            misses += 1;
                        }
                    }
                }
            }
        }
    }
    eprintln!("{stats:?} touches {touches} misses {misses} of {pairs}");
    assert!(touches > 500 && misses > 150, "{touches} {misses}");
}

/// Curves lying on each kind about a random frame: a plane's line and circle, a cylinder's
/// ruling and parallel, a cone's ruling and parallel, a sphere's parallel and meridian, a
/// torus's parallel and tube circle; and (new in 63 §4.14) a cylinder's oblique section.
fn on_surface_cases(rng: &mut Rng) -> Vec<(Surf, Path)> {
    let f = frame(rng);
    let (o, x, y, z) = (f.origin(), *f.x(), *f.y(), *f.z());
    let s = sense(rng);
    let zs = z * s.sign();
    let phi = between(rng, 0.0, TAU);
    let dir = x * fmath::cos(phi) + y * fmath::sin(phi);
    let along = |c: Point3, r: f64, axis: Vec3, x: Vec3| {
        circle(
            Frame::new(c, axis, x).unwrap(),
            r,
            sense(&mut Rng::new(7)),
            turn(),
        )
    };
    let mut cases: Vec<(Surf, Path)> = Vec::new();
    cases.push((plane(f), line(o + x * 2.0 - y, dir, 40.0)));
    cases.push((plane(f), along(o + x * 3.0, 4.0, z, x)));
    let r = between(rng, 1.0, 10.0);
    cases.push((cylinder(f, r, s), line(o + dir * r, z, 40.0)));
    cases.push((cylinder(f, r, s), along(o + z * 3.0, r, z, dir)));
    let angle = between(rng, 0.2, 1.2);
    let k = fmath::tan(angle);
    let v = between(rng, 0.5, 3.0);
    cases.push((
        cone(f, r, angle, s),
        line(o + dir * (r + k * v) + zs * v, dir * k + zs, 2.0),
    ));
    cases.push((cone(f, r, angle, s), along(o + zs * v, r + k * v, z, dir)));
    let lat = between(rng, -1.2, 1.2);
    cases.push((
        sphere(f, r, s),
        along(o + z * (r * fmath::sin(lat)), r * fmath::cos(lat), z, dir),
    ));
    cases.push((sphere(f, r, s), along(o, r, dir.cross(z), dir)));
    let small = r * between(rng, 0.2, 0.8);
    let big = r;
    cases.push((
        torus(f, big, small, s),
        along(
            o + z * (small * fmath::sin(lat)),
            big + small * fmath::cos(lat),
            z,
            dir,
        ),
    ));
    cases.push((
        torus(f, big, small, s),
        along(o + dir * big, small, dir.cross(z), dir),
    ));
    let tilt = between(rng, 0.1, 1.2);
    let normal = dir.cross(z) * fmath::sin(tilt) + z * fmath::cos(tilt);
    let fe = Frame::new(o + z * v, normal, dir).unwrap();
    cases.push((
        cylinder(f, r, s),
        ellipse(fe, r, r / fmath::cos(tilt), sense(rng), turn()),
    ));
    // The open conics: in a plane, and a cone's sections by a plane along a generator (a
    // parabola, its vertex `c0 / 2` inside the generator's line) and along the axis (the
    // hyperbola's branch on the nappe, its centre the apex's height).
    let ext = |a: f64| Extent1d::new(-a, a).unwrap();
    let side = dir.cross(z);
    let fp = Frame::new(o + x * 0.5 - y, z, dir).unwrap();
    cases.push((
        plane(f),
        parabola(fp, between(rng, 0.2, 2.0), sense(rng), ext(3.0)),
    ));
    let (a, b) = (between(rng, 0.5, 3.0), between(rng, 0.5, 3.0));
    cases.push((plane(f), hyperbola(fp, a, b, sense(rng), ext(2.0))));
    let apex = o + zs * (-r / k);
    let g = (dir * k + zs) * (1.0 / fmath::hypot(k, 1.0));
    let c0 = r * between(rng, 0.2, 1.0);
    let hv = c0 / (2.0 * k);
    let vertex = apex + dir * (-0.5 * c0) + zs * hv;
    let focal = k * c0 / (2.0 * fmath::hypot(k, 1.0));
    cases.push((
        cone(f, r, angle, s),
        parabola(
            Frame::new(vertex, g.cross(side), g).unwrap(),
            focal,
            sense(rng),
            ext(between(rng, 1.0, 4.0)),
        ),
    ));
    let c = r * between(rng, 0.2, 1.0);
    cases.push((
        cone(f, r, angle, s),
        hyperbola(
            Frame::new(apex + dir * c, zs.cross(side), zs).unwrap(),
            c / k,
            c,
            sense(rng),
            ext(between(rng, 0.5, 2.0)),
        ),
    ));
    cases
}

#[test]
fn curves_on_the_surface_overlap_it() {
    let mut rng = Rng::new(0x5_06_02);
    let mut count = 0;
    for _ in 0..20 {
        for (surf, p) in on_surface_cases(&mut rng) {
            let se = full(&surf.s);
            let hits = run(&p, &surf, &se, 1e-6).unwrap();
            assert!(
                matches!(hits[..], [CurveSurfaceHit::Overlap { t }] if t == p.ce),
                "{:?} on {:?}: {hits:?}",
                p.c,
                surf.s
            );
            count += 1;
        }
    }
    assert_eq!(count, 300);
}

/// [`curve_on_surface`] and the work it charged.
fn stated(p: &Path, s: &Surf, se: &Extent2d, tol: f64) -> (OnSurface, u64) {
    let mut budget = Budget::unlimited();
    let on = curve_on_surface(&p.c, &p.ce, &s.s, se, zone(tol), &mut budget, &Stop::new());
    (on.unwrap(), budget.used())
}

/// The answer [`curve_on_surface`] stands for, as [`intersect_curve`] gives it.
fn read(on: OnSurface) -> Vec<CurveSurfaceHit> {
    match on {
        OnSurface::Proved(t) | OnSurface::Isolated(t) => t
            .into_iter()
            .map(|t| CurveSurfaceHit::Overlap { t })
            .collect(),
        OnSurface::Leaves(hits) => hits,
    }
}

/// BO21: a curve stated to lie on a surface is answered as `intersect_curve` answers it, to
/// the bit, on curves lying on each kind and on random pairs that do not; on a plane the
/// closed-form bound proves it for one unit against the roots' two a piece.
#[test]
fn a_stated_curve_is_answered_as_intersect_curve_answers_it() {
    let mut rng = Rng::new(0x5_06_21);
    let mut proved = 0;
    for _ in 0..20 {
        for (surf, p) in on_surface_cases(&mut rng) {
            let se = full(&surf.s);
            for tol in [1e-6, 1e-3] {
                let (on, work) = stated(&p, &surf, &se, tol);
                let mut plain = Budget::unlimited();
                let want = intersect_curve(
                    &p.c,
                    &p.ce,
                    &surf.s,
                    &se,
                    zone(tol),
                    &mut plain,
                    &Stop::new(),
                );
                if matches!(surf.s, Surface::Plane(_)) {
                    assert!(matches!(on, OnSurface::Proved(_)), "{:?}: {on:?}", p.c);
                    assert!(
                        work == 1 && work < plain.used(),
                        "{work} against {}",
                        plain.used()
                    );
                    proved += 1;
                } else {
                    assert!(matches!(on, OnSurface::Isolated(_)), "{:?}: {on:?}", p.c);
                    assert_eq!(work, plain.used());
                }
                assert_eq!(read(on), want.unwrap());
            }
        }
    }
    assert_eq!(proved, 160);
    for seed in 0..10 {
        let mut rng = Rng::new(0x5_06_00 + seed);
        for s in surfaces(&mut rng) {
            let se = full(&s.s);
            let o = Point3::new(s.kit_origin()[0], s.kit_origin()[1], s.kit_origin()[2]);
            for p in curves(&mut rng, o) {
                for tol in [1e-6, 1e-3] {
                    let (on, _) = stated(&p, &s, &se, tol);
                    assert_eq!(read(on), run(&p, &s, &se, tol).unwrap());
                }
            }
        }
    }
}

/// A line just off a plane: within the tolerance the bound proves it on; past it the
/// curve leaves, as `intersect_curve` finds, and nothing is proved.
#[test]
fn a_stated_line_off_a_plane_is_proved_only_within_the_tolerance() {
    let f = Frame::new(
        Point3::new(1.0, 2.0, 3.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let surf = plane(f);
    let se = full(&surf.s);
    let tol = 1e-6;
    for (lift, proved) in [
        (0.0, true),
        (0.5, true),
        (0.99, true),
        (1.5, false),
        (3.0, false),
    ] {
        // tilted: one end on the plane, the other `lift` tolerances above it
        let p = line(
            Point3::new(1.0, 2.0, 3.0 + 0.5 * lift * tol),
            Vec3::new(1.0, 0.0, lift * tol / 20.0),
            10.0,
        );
        let (on, _) = stated(&p, &surf, &se, tol);
        assert_eq!(
            matches!(on, OnSurface::Proved(_)),
            proved,
            "lift {lift}: {on:?}"
        );
        if lift > 1.0 {
            assert!(matches!(on, OnSurface::Leaves(_)), "lift {lift}: {on:?}");
        }
        assert_eq!(read(on), run(&p, &surf, &se, tol).unwrap(), "lift {lift}");
    }
}

/// Whether the overlap pieces cover `t` (on a closed curve, `t` or `t` a turn on).
fn covered(pieces: &[Extent1d], t: f64, closed: bool) -> bool {
    pieces
        .iter()
        .any(|e| e.contains_value(t, 0.0) || (closed && e.contains_value(t + TAU, 0.0)))
}

/// How far `t` is from the nearest end of a piece, turns apart on a closed curve.
fn from_ends(pieces: &[Extent1d], t: f64, closed: bool) -> f64 {
    pieces
        .iter()
        .flat_map(|e| [e.min(), e.max()])
        .map(|end| {
            let d = t - end;
            if closed {
                (d - TAU * (d / TAU).round()).abs()
            } else {
                d.abs()
            }
        })
        .fold(f64::INFINITY, f64::min)
}

/// SU6's follow-up (63 §4.14): an overlap is clipped by `se`. Against an independent
/// oracle, the surface's own inversion placed against `se`, at 200 parameters across the
/// curve: a parameter is in a piece exactly when its foot is inside, except within `1e-6`
/// of a piece's end. Each `se` is a random part of the domain, its `u` sometimes a whole
/// period or more.
#[test]
fn overlaps_are_clipped_by_se() {
    let mut rng = Rng::new(0x5_06_04);
    let (mut several, mut none, mut whole, mut checked) = (0, 0, 0, 0);
    for _ in 0..30 {
        for (surf, p) in on_surface_cases(&mut rng) {
            let full = full(&surf.s);
            let part = |rng: &mut Rng, lo: f64, hi: f64| {
                let (lo, hi) = (lo.max(-30.0), hi.min(30.0));
                let w = (hi - lo) * between(rng, 0.2, 1.0);
                let a = lo + (hi - lo - w) * rng.next_f64();
                (a, a + w)
            };
            let (u, v) = match surf.s.domain().u {
                ParamDomain::Periodic { period, base, .. } => {
                    let a = base + period * between(&mut rng, -1.0, 1.0);
                    let w = period * between(&mut rng, 0.1, 1.2);
                    ((a, a + w), part(&mut rng, full.min().y, full.max().y))
                }
                _ => (
                    part(&mut rng, full.min().x, full.max().x),
                    part(&mut rng, full.min().y, full.max().y),
                ),
            };
            let se = Extent2d::from_bounds(u.0, v.0, u.1, v.1).unwrap();
            let hits = run(&p, &surf, &se, 1e-6).unwrap();
            let pieces: Vec<Extent1d> = hits
                .iter()
                .map(|h| match h {
                    CurveSurfaceHit::Overlap { t } => *t,
                    other => panic!("{other:?}"),
                })
                .collect();
            assert!(
                pieces.windows(2).all(|w| w[0].max() < w[1].min()),
                "{pieces:?}"
            );
            match pieces.len() {
                0 => none += 1,
                1 if pieces[0] == p.ce => whole += 1,
                1 => {}
                _ => several += 1,
            }
            let closed = !open(&p.kit) && p.ce.length() >= TAU;
            let (lo, hi) = (
                p.ce.min(),
                if closed { p.ce.min() + TAU } else { p.ce.max() },
            );
            for i in 0..200 {
                let t = lo + (hi - lo) * (f64::from(i) + 0.5) / 200.0;
                if from_ends(&pieces, t, closed) < 1e-6 {
                    continue;
                }
                let inv = surf
                    .s
                    .invert(
                        p.c.point(t),
                        None,
                        Some(&se),
                        &mut Budget::unlimited(),
                        &Stop::new(),
                    )
                    .unwrap();
                let inside = matches!(inv, scx_num::invert::Inversion::Inside(_));
                assert_eq!(
                    covered(&pieces, t, closed),
                    inside,
                    "{:?} on {:?} in {se:?} at {t}: {pieces:?}",
                    p.c,
                    surf.s
                );
                checked += 1;
            }
        }
    }
    assert!(
        several > 10 && none > 20 && whole > 5,
        "{several} {none} {whole}"
    );
    assert!(checked > 50_000, "{checked}");
}

/// The exact pieces of a unit circle in a plane box: `x >= -1/2` keeps the arc about
/// `t = 0`, across the turn's start; `|x|, |y| <= 4/5` keeps four arcs.
#[test]
fn a_circle_in_a_box_is_its_arcs() {
    let s = plane(Frame::WORLD);
    let p = circle(Frame::WORLD, 1.0, Sense::Forward, turn());
    let se = Extent2d::from_bounds(-0.5, -2.0, 2.0, 2.0).unwrap();
    let hits = run(&p, &s, &se, 1e-9).unwrap();
    let third = TAU / 3.0;
    assert!(
        matches!(hits[..], [CurveSurfaceHit::Overlap { t }]
            if (t.min() - 2.0 * third).abs() < 1e-14 && (t.max() - 4.0 * third).abs() < 1e-14),
        "{hits:?}"
    );
    let se = Extent2d::from_bounds(-0.8, -0.8, 0.8, 0.8).unwrap();
    let hits = run(&p, &s, &se, 1e-9).unwrap();
    let (a, b) = (fmath::acos(0.8), fmath::asin(0.8));
    assert_eq!(hits.len(), 4, "{hits:?}");
    for (k, h) in hits.iter().enumerate() {
        let CurveSurfaceHit::Overlap { t } = h else {
            panic!("{h:?}");
        };
        let q = PI / 2.0 * k as f64;
        assert!((t.min() - (q + a)).abs() < 1e-14, "{k} {t:?}");
        assert!((t.max() - (q + b)).abs() < 1e-14, "{k} {t:?}");
    }
    // The box past the circle: nothing; around it: the whole turn.
    let se = Extent2d::from_bounds(2.0, 2.0, 3.0, 3.0).unwrap();
    assert!(run(&p, &s, &se, 1e-9).unwrap().is_empty());
    let se = Extent2d::from_bounds(-2.0, -2.0, 2.0, 2.0).unwrap();
    assert!(
        matches!(run(&p, &s, &se, 1e-9).unwrap()[..], [CurveSurfaceHit::Overlap { t }] if t == p.ce)
    );
}

/// A cylinder's ruling clipped in `v`, and a parallel in `u` over half the turn, the
/// window a period up.
#[test]
fn rulings_and_parallels_clip_exactly() {
    let r = 2.0;
    let s = cylinder(Frame::WORLD, r, Sense::Forward);
    let p = line(Point3::new(r, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 40.0);
    let period = TAU * r;
    let se = Extent2d::from_bounds(0.0, -1.0, period, 2.5).unwrap();
    let hits = run(&p, &s, &se, 1e-9).unwrap();
    assert!(
        matches!(hits[..], [CurveSurfaceHit::Overlap { t }] if t.min() == -1.0 && t.max() == 2.5),
        "{hits:?}"
    );
    let p = circle(Frame::WORLD, r, Sense::Forward, turn());
    let se = Extent2d::from_bounds(period, -1.0, 1.5 * period, 1.0).unwrap();
    let hits = run(&p, &s, &se, 1e-9).unwrap();
    assert!(
        matches!(hits[..], [CurveSurfaceHit::Overlap { t }]
            if t.min().abs() < 1e-14 && (t.max() - PI).abs() < 1e-14),
        "{hits:?}"
    );
}

#[test]
fn nurbs_budget_and_stop_are_typed() {
    let s = sphere(Frame::WORLD, 1.0, Sense::Forward);
    let p = circle(Frame::WORLD, 0.5, Sense::Forward, turn());
    let se = full(&s.s);
    let nurbs = Surface::from(s.s.to_nurbs(&se).unwrap());
    // An analytic curve on a NURBS surface is searched: the circle is inside the sphere.
    let hits = intersect_curve(
        &p.c,
        &p.ce,
        &nurbs,
        &se,
        zone(1e-6),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert!(hits.is_empty(), "{hits:?}");
    // A NURBS curve is searched too (BO23g): the segment along x crosses at (+-1, 0, 0),
    // the seam and the meridian across from it, each once.
    let k = scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let n = scx_nurbs::NurbsCurve::new(k, vec![[-2.0, 0.0, 0.0], [2.0, 0.0, 0.0]], None).unwrap();
    let hits = intersect_curve(
        &Curve::Nurbs(std::sync::Arc::new(n)),
        &Extent1d::new(0.0, 1.0).unwrap(),
        &nurbs,
        &se,
        zone(1e-6),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let xs: Vec<f64> = hits
        .iter()
        .map(|h| match h {
            CurveSurfaceHit::Point { point, .. } => point.x,
            CurveSurfaceHit::Overlap { .. } => f64::NAN,
        })
        .collect();
    assert!(
        xs.len() == 2 && (xs[0] + 1.0).abs() <= 4e-6 && (xs[1] - 1.0).abs() <= 4e-6,
        "{hits:?}"
    );
    let mut budget = Budget::new(1);
    let e = intersect_curve(
        &p.c,
        &p.ce,
        &s.s,
        &se,
        zone(1e-6),
        &mut budget,
        &Stop::new(),
    )
    .unwrap_err();
    assert!(matches!(e, SurfaceError::Exhausted(_)), "{e:?}");
    let stop = Stop::new();
    stop.set();
    let e = intersect_curve(
        &p.c,
        &p.ce,
        &s.s,
        &se,
        zone(1e-6),
        &mut Budget::unlimited(),
        &stop,
    )
    .unwrap_err();
    assert_eq!(e, SurfaceError::Stopped);
    // A circle against the sphere is two pieces: four units.
    let mut budget = Budget::new(4);
    intersect_curve(
        &p.c,
        &p.ce,
        &s.s,
        &se,
        zone(1e-6),
        &mut budget,
        &Stop::new(),
    )
    .unwrap();
    assert_eq!(budget.used(), 4);
}

#[test]
fn open_conics_overlap_their_plane_and_touch_at_the_vertex() {
    let mut rng = Rng::new(0x5_06_77);
    let mut touched = 0;
    for i in 0..20 {
        let f = frame(&mut rng);
        let s = sense(&mut rng);
        let a = between(&mut rng, 0.5, 10.0);
        let ce = Extent1d::new(-between(&mut rng, 0.5, 3.0), between(&mut rng, 0.5, 3.0)).unwrap();
        let p = if i % 2 == 0 {
            parabola(f, a, s, ce)
        } else {
            hyperbola(f, a, a * between(&mut rng, 0.2, 2.0), s, ce)
        };
        // In its own plane: an overlap over the whole extent.
        let own = plane(f);
        let hits = run(&p, &own, &full(&own.s), 1e-6).unwrap();
        assert_eq!(hits, vec![CurveSurfaceHit::Overlap { t: ce }]);
        // The plane through the vertex across the axis: one tangent at t = 0.
        let vertex = p.c.point(0.0);
        let across = Frame::new(vertex, *f.x(), *f.y()).unwrap();
        let touch = plane(across);
        let hits = run(&p, &touch, &full(&touch.s), 1e-6).unwrap();
        let [CurveSurfaceHit::Point { t, contact, .. }] = hits[..] else {
            panic!("{hits:?}");
        };
        assert_eq!(contact, Contact::Tangent);
        assert!(t.abs() <= 1e-3, "{t}");
        touched += 1;
        // Moved past the vertex by more than tol along x: two crossings, at T2's roots.
        let past = plane(Frame::new(vertex + *f.x() * 0.01, *f.x(), *f.y()).unwrap());
        let hits = run(&p, &past, &full(&past.s), 1e-6).unwrap();
        let mut stats = Stats::default();
        check(&p, &past, &full(&past.s), 1e-6, &hits, &mut stats);
        assert_eq!(stats.crossings, 2, "{hits:?}");
    }
    assert_eq!(touched, 20);
}

/// A line meeting a plane at a shallow angle, its end within the resolution of the plane,
/// is hit where it crosses, not at that end: `g` is linear along it, so its one root is
/// the crossing (PF942; a box edge turned 6e-6 rad, case `near-coincident-boxes-c645`).
#[test]
fn a_line_at_a_shallow_angle_crosses_a_plane_at_its_root_not_its_end() {
    let s = plane(Frame::WORLD);
    let se = full(&s.s);
    let (slope, drop) = (6e-6, 7e-6);
    let l = Line::new(Point3::new(0.0, 0.0, -drop), Vec3::new(1.0, 0.0, slope)).unwrap();
    let hits = intersect_curve(
        &l.into(),
        &Extent1d::new(0.0, 7.6).unwrap(),
        &s.s,
        &se,
        zone(1e-5),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let want = drop / slope;
    assert!(
        matches!(hits[..], [CurveSurfaceHit::Point { point, .. }]
            if (point.x - want).abs() < 1e-6 && point.z.abs() < 1e-12),
        "{hits:?}"
    );
}

/// PF2882: a ball's seam (a half meridian from pole to pole) against an equal ball whose
/// centre is 4e-3 aside, square to the axis. Each pole stands within the tolerance of the
/// other ball (`d^2 / 2r`, 1.6e-6) and the seam crosses it at `x = d / 2`, 2e-3 on, at an
/// angle of `d / r`. Read plainly, each run's end (the pole) stands for its root, as for a
/// thin lens. With both ends known apart, the crossings are the hits, and the poles none.
#[test]
fn a_seam_from_poles_apart_from_a_ball_beside_it_crosses_it_at_its_roots() {
    let d = 4e-3;
    let x = Vec3::new(1.0, 0.0, 0.0);
    let ball = sphere(
        Frame::new(Point3::new(d, 0.0, 5.0), Vec3::new(0.0, 0.0, 1.0), x).unwrap(),
        5.0,
        Sense::Forward,
    );
    // From the south pole through +x to the north pole.
    let seam: Curve = Circle::new(
        Frame::new(
            Point3::new(0.0, 0.0, 5.0),
            Vec3::new(0.0, -1.0, 0.0),
            Vec3::new(0.0, 0.0, -1.0),
        )
        .unwrap(),
        len(5.0),
        Sense::Forward,
    )
    .unwrap()
    .into();
    let read = |apart| {
        intersect_curve_apart(
            &seam,
            &Extent1d::new(0.0, PI).unwrap(),
            &ball.s,
            &full(&ball.s),
            zone(1e-5),
            apart,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
    };
    let xs = |hits: &[CurveSurfaceHit]| -> Vec<f64> {
        hits.iter()
            .map(|h| match h {
                CurveSurfaceHit::Point {
                    point,
                    contact: Contact::Crossing,
                    ..
                } => point.x,
                h => panic!("{h:?}"),
            })
            .collect()
    };
    let plain = read([false; 2]);
    assert!(xs(&plain).iter().all(|x| x.abs() < 1e-12), "{plain:?}");
    assert_eq!(plain.len(), 2, "{plain:?}");
    let apart = read([true; 2]);
    assert_eq!(apart.len(), 2, "{apart:?}");
    assert!(
        xs(&apart).iter().all(|x| (x - d / 2.0).abs() < 1e-9),
        "{apart:?}"
    );
}

/// PF2882 review: a short piece of that seam from the south pole (2e-5 long, both ends
/// about 1.6e-6 from the ball) stays within the tolerance of the ball and crosses it nowhere.
/// Read plainly, it lies on the ball (an overlap). With its ends known apart there is no
/// event left, and that is no overlap: no hit.
#[test]
fn a_piece_with_its_ends_apart_and_no_root_is_no_overlap() {
    let d = 4e-3;
    let ball = sphere(
        Frame::new(
            Point3::new(d, 0.0, 5.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap(),
        5.0,
        Sense::Forward,
    );
    let seam: Curve = Circle::new(
        Frame::new(
            Point3::new(0.0, 0.0, 5.0),
            Vec3::new(0.0, -1.0, 0.0),
            Vec3::new(0.0, 0.0, -1.0),
        )
        .unwrap(),
        len(5.0),
        Sense::Forward,
    )
    .unwrap()
    .into();
    let read = |apart| {
        intersect_curve_apart(
            &seam,
            &Extent1d::new(0.0, 4e-6).unwrap(),
            &ball.s,
            &full(&ball.s),
            zone(1e-5),
            apart,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
    };
    let plain = read([false; 2]);
    assert!(
        matches!(plain[..], [CurveSurfaceHit::Overlap { .. }]),
        "{plain:?}"
    );
    assert!(read([true; 2]).is_empty());
}

/// Row PF1766: a procedural revolution of a line meeting its axis is read as its cone in the
/// revolution's own uv: a line through it meets it where it meets the analytic cone, each
/// hit's uv the revolution's (its point there is the hit), on both sides of the seam; a
/// generator parallel to the axis is its cylinder. A box reaching past the cone's apex onto
/// the far nappe is not read as one nappe (refused, as before).
#[test]
fn a_revolved_line_is_read_as_its_cone_in_its_own_uv() {
    let res = Resolution::new(len(1e-6)).unwrap();
    let (o, z) = (Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
    let rev = |g: scx_surface::Generator, lo: f64, hi: f64| {
        let r = scx_surface::Revolution::from_generator(
            &g,
            Extent1d::new(lo, hi).unwrap(),
            o,
            z.normalized().unwrap(),
        )
        .unwrap();
        Surface::Procedural(std::sync::Arc::new(
            scx_surface::Procedural::new(r).unwrap(),
        ))
    };
    // radius 2 at height 0, widening 0.5 per unit of height: the apex at height -4
    let cone = rev(
        scx_surface::Generator::Line {
            origin: Point3::new(2.0, 0.0, 0.0),
            direction: Vec3::new(0.5, 0.0, 1.0),
        },
        -1.0,
        3.0,
    );
    let cyl = rev(
        scx_surface::Generator::Line {
            origin: Point3::new(2.0, 0.0, 0.0),
            direction: Vec3::new(0.0, 0.0, 1.0),
        },
        -1.0,
        3.0,
    );
    // a line along x at height 1 (cone radius 2.5) and y = 0.3, across the seam at u = 0
    let line =
        Curve::Line(Line::new(Point3::new(-5.0, 0.3, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap());
    let ce = Extent1d::new(0.0, 10.0).unwrap();
    for (s, r) in [(&cone, 2.5_f64), (&cyl, 2.0)] {
        let se = Extent2d::from_bounds(-0.5, -1.0, 0.5, 3.0).unwrap();
        let hits = intersect_curve(
            &line,
            &ce,
            s,
            &se,
            res,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        assert_eq!(hits.len(), 2, "{hits:?}");
        let x = (r * r - 0.09).sqrt();
        for h in hits {
            let CurveSurfaceHit::Point { t, uv, point, .. } = h else {
                panic!("{h:?}")
            };
            assert!(((t - 5.0).abs() - x).abs() <= 1e-9, "{t}");
            assert!((s.point(uv) - point).length() <= 1e-9, "{uv:?}");
            assert!((uv.y - 1.0).abs() <= 1e-9, "{uv:?}");
        }
    }
    // past the apex the box holds the far nappe too: not read as one nappe
    let far = rev(
        scx_surface::Generator::Line {
            origin: Point3::new(2.0, 0.0, 0.0),
            direction: Vec3::new(0.5, 0.0, 1.0),
        },
        -6.0,
        3.0,
    );
    let se = Extent2d::from_bounds(-0.5, -6.0, 0.5, 3.0).unwrap();
    assert!(
        intersect_curve(
            &line,
            &ce,
            &far,
            &se,
            res,
            &mut Budget::unlimited(),
            &Stop::new()
        )
        .is_err()
    );
}

/// PF5236: a line in a plane through a cone's axis is placed in closed form by its radii gap
/// only at the cone's apex; any other crossing is read generally against the face's extent.
/// The flat cone of a bend run's slanted wall (radius 7 at height 0, slope -6, the apex at
/// 7/6, the face's half turn below it): a line from the far nappe at height 1.5, past the
/// apex, out to radius 11 on the base plane meets the face nowhere. The closed form reported
/// its far-nappe end as a crossing of the face (its foot the apex), and the union of a bend
/// run's swept parts failed tracing the face (`CornerJoin(Defect(Trace))`).
#[test]
fn a_line_through_a_cone_s_axis_is_placed_by_its_radii_only_at_the_apex() {
    let res = Resolution::new(len(1e-5)).unwrap();
    let f = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let s: Surface = Cone::new(f, len(7.0), fmath::atan(-6.0), Sense::Forward)
        .unwrap()
        .into();
    let (a, b) = (Point3::new(2.0, 0.0, 1.5), Point3::new(11.0, 0.0, 0.0));
    let line = Curve::Line(Line::new(a, b - a).unwrap());
    let hits = intersect_curve(
        &line,
        &Extent1d::new(0.0, 1.0).unwrap(),
        &s,
        &Extent2d::from_bounds(0.0, 0.0, 0.5, 7.0 / 6.0).unwrap(),
        res,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert!(hits.is_empty(), "{hits:?}");
}

/// An allowance under the bracket `g` of the end `t` is passed and one over it is not; between
/// them, a double at a time where the bracket is narrow, the answer turns once. Only for the pairs
/// read exactly.
fn past_turns_once(c: &Curve, t: f64, s: &Surface, g: Bracket, read: bool) {
    let past = |w: f64| curve_point_past(c, t, s, w);
    let at = format!("{c:?} at {t} on {s:?}: {g:?}");
    if !read {
        assert_eq!(past(g.upper()), None, "{at}");
        return;
    }
    let step = (g.width() / 64.0).max(g.upper() * f64::EPSILON);
    let (mut w, mut was) = (g.lower() - 2.0 * step, Some(true));
    if w <= 0.0 {
        return;
    }
    assert_eq!(past(w), was, "{at}");
    while w < g.upper() + step {
        let now = past(w);
        assert!(
            now.is_some() && now <= was,
            "{at}: {w} {now:?} after {was:?}"
        );
        (w, was) = (w + step, now);
    }
    assert_eq!(was, Some(false), "{at}");
}

/// A point at the allowance exactly is not past it: over a plane, outside and inside a cylinder and
/// a sphere, all at `t = 0`, where every number is a sum of powers of two; one unit in the last
/// place less is.
#[test]
fn a_point_at_the_allowance_exactly_is_not_past_it() {
    let frame = |x: f64| Frame::new(Point3::new(x, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let circle = |x: f64| {
        Curve::Circle(Circle::new(frame(x), Length::from_mm(1.0), Sense::Forward).unwrap())
    };
    let two = Length::from_mm(2.0);
    let within = 0.125;
    let far = 1024.0;
    let wall = Frame::new(Point3::new(far, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap();
    let surfaces = [
        (Surface::Plane(Plane::new(wall)), 0.0),
        (
            Surface::Cylinder(Cylinder::new(frame(far), two, Sense::Forward).unwrap()),
            2.0,
        ),
        (
            Surface::Sphere(Sphere::new(frame(far), two, Sense::Forward).unwrap()),
            2.0,
        ),
    ];
    for (s, r) in surfaces {
        for off in [within, -within] {
            let c = circle(far + r + off - 1.0);
            assert_eq!(
                curve_point_past(&c, 0.0, &s, within),
                Some(false),
                "{s:?} {off}"
            );
            let less = within * (1.0 - f64::EPSILON);
            assert_eq!(
                curve_point_past(&c, 0.0, &s, less),
                Some(true),
                "{s:?} {off}"
            );
        }
    }
}

/// A frame keeps axes some roundings short of unit, and a distance is one in space, not one along
/// them (review of PF7023): a point one unit in the last place past the allowance of a ball, a
/// cylinder and a plane is past it, though along an axis `2^-51` short it reads nearer than the
/// allowance; at the allowance it is not past.
#[test]
fn a_distance_is_read_in_space_whatever_the_frame_s_axes_measure() {
    let short = 1.0 - 2.0 * f64::EPSILON;
    let q = 1.0 / 131_072.0;
    let o = Point3::ORIGIN;
    let one = Length::from_mm(1.0);
    let past = |c: &Curve, s: &Surface| curve_point_past(c, 0.0, s, q);
    let x_short = Frame::from_axes(o, Vec3::X * short, Vec3::Z).unwrap();
    let z_short = Frame::from_axes(o, Vec3::X, Vec3::Z * short).unwrap();
    for f in [Frame::WORLD, x_short, z_short] {
        let ball = Surface::Sphere(Sphere::new(f, one, Sense::Forward).unwrap());
        let wall = Surface::Cylinder(Cylinder::new(f, one, Sense::Forward).unwrap());
        for s in [ball, wall] {
            for (r, is) in [(1.0 + q, false), (1.0 + q + f64::EPSILON, true)] {
                let c = Circle::new(Frame::WORLD, Length::from_mm(r), Sense::Forward).unwrap();
                assert_eq!(past(&Curve::Circle(c), &s), Some(is), "{r} off {s:?}");
            }
        }
        let flat = Surface::Plane(Plane::new(f));
        for (z, is) in [(q, false), (q * (1.0 + f64::EPSILON), true)] {
            let at = Frame::from_axes(Point3::new(0.0, 0.0, z), Vec3::X, Vec3::Z).unwrap();
            let c = Circle::new(at, one, Sense::Forward).unwrap();
            assert_eq!(past(&Curve::Circle(c), &flat), Some(is), "{z} off {flat:?}");
        }
    }
}

/// The gap search, the closed forms and the readings at the ends measure in space too (review of
/// PF7023, 1233X): up a cylinder's axis, a little past the allowance off its wall or a little
/// within it, a circle through the axis's direction, one square to it and a line along it are
/// never read on the wrong side of the allowance, whether the frame's `x` leans `2^-51` along the
/// axis, either way, or not. Read along that `x`, `2^20` up, they stand 4.7e-10 nearer or farther.
#[test]
fn a_gap_is_read_in_space_whatever_the_frame_s_axes_measure() {
    let q = 1e-5;
    let one = Length::from_mm(1.0);
    for lean in [0.0, -2.0 * f64::EPSILON, 2.0 * f64::EPSILON] {
        let f = Frame::from_axes(Point3::ORIGIN, Vec3::new(1.0, 0.0, lean), Vec3::Z).unwrap();
        let wall = Surface::Cylinder(Cylinder::new(f, one, Sense::Forward).unwrap());
        for (up, off) in [(20, 1e-10), (20, -1e-10), (10, 1e-13), (10, -1e-13)] {
            let (x, past) = (1.0 + q + off, off > 0.0);
            let up = fmath::powi(2.0, up);
            let at = Point3::new(x, 0.0, up);
            let circle = |o: Point3, x: Vec3, z: Vec3| {
                let f = Frame::from_axes(o, x, z).unwrap();
                Curve::Circle(Circle::new(f, one, Sense::Forward).unwrap())
            };
            let arc = circle(at, Vec3::Z, Vec3::Y);
            let square = circle(Point3::new(x - 1.0, 0.0, up), Vec3::X, Vec3::Z);
            let line = Curve::Line(Line::new(at, Vec3::Z).unwrap());
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            for (c, lo, hi) in [
                (&arc, -1e-5, 0.0),
                (&square, -1e-5, 1e-5),
                (&line, 0.0, 1.0),
            ] {
                let over = Extent1d::new(lo, hi).unwrap();
                let aim = Aim::Width(1e-11);
                let gap = curve_surface_gap(c, &over, &wall, aim, &mut budget, &stop).unwrap();
                let read = gap.exceeds(q);
                let at = format!("{lean:e} {off:e} {c:?}: {gap:?}");
                assert_ne!(read, Some(!past), "{at}");
                assert!(read.is_some() || off.abs() < 1e-11, "{at}");
            }
            let over = Extent1d::new(-1e-5, 0.0).unwrap();
            let ends = curve_surface_end_gaps(&arc, &over, &wall, &mut budget, &stop).unwrap();
            let [low, high] = ends.unwrap();
            assert_eq!(low.exceeds(q), Some(false), "{lean:e} {off:e}: {low:?}");
            assert_ne!(high.exceeds(q), Some(!past), "{lean:e} {off:e}: {high:?}");
            assert_eq!(curve_point_past(&arc, 0.0, &wall, q), Some(past));
        }
    }
}

/// The bracket of an end holds the distance the exact comparison finds, whatever the frame's axes
/// measure: frames along the axes of space and leaning, each axis some roundings off unit and
/// square, the circle up to `2^20` along the axis.
#[test]
fn an_end_s_bracket_holds_its_distance_in_space_on_axes_off_square() {
    let mut rng = Rng::new(7302);
    let one = Length::from_mm(1.0);
    let mut read = 0;
    for i in 0..600 {
        let lean = Vec3::new(rng.next_signed_unit(), rng.next_signed_unit(), 1.0);
        let leaning = Frame::new(Point3::ORIGIN, lean, Vec3::X).unwrap();
        let base = if i % 2 == 0 { Frame::WORLD } else { leaning };
        let mut nudge = || {
            let mut by = || 3.0 * f64::EPSILON * rng.next_signed_unit();
            Vec3::new(by(), by(), by())
        };
        let (x, z) = (*base.x() + nudge(), *base.z() + nudge());
        let Ok(f) = Frame::from_axes(Point3::ORIGIN, x, z) else {
            continue;
        };
        let up = *f.z() * fmath::powi(2.0, 10 * (i % 3));
        let mut near = || 1e-5 + 1e-2 * rng.next_f64();
        let off = *f.x() * (1.0 + near());
        let high = *f.z() * near();
        let ball = Surface::Sphere(Sphere::new(f, one, Sense::Forward).unwrap());
        let wall = Surface::Cylinder(Cylinder::new(f, one, Sense::Forward).unwrap());
        let flat = Surface::Plane(Plane::new(f));
        for (s, o) in [(ball, off), (wall, off + up), (flat, off + high)] {
            let at = Frame::new(Point3::ORIGIN + o, *f.y(), *f.z()).unwrap();
            let c = Curve::Circle(Circle::new(at, one, Sense::Forward).unwrap());
            let over = Extent1d::new(0.3, 0.3 + 1e-4).unwrap();
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let ends = curve_surface_end_gaps(&c, &over, &s, &mut budget, &stop).unwrap();
            let Some([a, b]) = ends else { continue };
            read += 1;
            past_turns_once(&c, over.min(), &s, a, true);
            past_turns_once(&c, over.max(), &s, b, true);
        }
    }
    assert!(read > 1000, "{read}");
}

/// PF7023: [`curve_surface_end_gaps`] against the certified gap search, on random conics cut into
/// eighths and planes, cylinders, spheres, cones and tori: where the largest distance is proved to
/// be at an end, the larger end bracket and the search's meet; and each end's exact comparison
/// agrees with its bracket ([`past_turns_once`]). The turns are many, so some
/// pieces are left to the search, and one across a turn it finds past both ends always is.
#[test]
fn a_largest_distance_proved_at_an_end_is_the_search_s() {
    let mut rng = Rng::new(7023);
    let (mut proved, mut left) = (0, 0);
    for _ in 0..4 {
        for s in surfaces(&mut rng) {
            for p in curves(&mut rng, Point3::ORIGIN) {
                let cut = |i: u32| p.ce.min() + p.ce.length() * f64::from(i) / 8.0;
                for i in 0..8 {
                    let over = Extent1d::new(cut(i), cut(i + 1)).unwrap();
                    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
                    let ends =
                        curve_surface_end_gaps(&p.c, &over, &s.s, &mut budget, &stop).unwrap();
                    if matches!(p.c, Curve::Line(_))
                        && matches!(
                            s.s,
                            Surface::Plane(_) | Surface::Cylinder(_) | Surface::Sphere(_)
                        )
                    {
                        assert!(ends.is_none());
                        continue;
                    }
                    let Some([a, b]) = ends else {
                        left += 1;
                        continue;
                    };
                    proved += 1;
                    let gap =
                        curve_surface_gap(&p.c, &over, &s.s, Aim::Width(1e-6), &mut budget, &stop)
                            .unwrap();
                    let at = format!("{:?} over {over:?} on {:?}: {a:?} {b:?} {gap:?}", p.c, s.s);
                    assert!(a.lower().max(b.lower()) <= gap.upper(), "{at}");
                    assert!(a.upper().max(b.upper()) >= gap.lower(), "{at}");
                    assert!(a.width().max(b.width()) <= 1e-9, "{at}");
                    let read = matches!(p.c, Curve::Circle(_) | Curve::Ellipse(_))
                        && matches!(
                            s.s,
                            Surface::Plane(_) | Surface::Cylinder(_) | Surface::Sphere(_)
                        );
                    for (g, t) in [(a, over.min()), (b, over.max())] {
                        past_turns_once(&p.c, t, &s.s, g, read);
                    }
                }
            }
        }
    }
    assert!(proved > 400 && left > 100, "{proved} proved, {left} left");
}

/// Row PF7507: the rounds of two hole rims (radius 3, rounded by 2) end on circles of radius 5
/// in the plate's top, and where the circles cross each touches the other's torus, exactly on
/// the side of that round's tube range (a quarter turn, ending at the top). Both touches are
/// found at every spacing, at the origin and a million millimetres off: the last bit of the tube
/// angle does not drop one. Where the range ends `1e-6` round the tube short of the circle there
/// is none.
#[test]
fn a_circle_touching_a_torus_on_its_tube_side_is_found() {
    let down = |x: f64, z: f64| {
        let z_axis = Vec3::new(0.0, 0.0, -1.0);
        Frame::new(Point3::new(x, 10.0, z), z_axis, Vec3::new(1.0, 0.0, 0.0)).unwrap()
    };
    let tol = 1e-5;
    let touches = |circle: f64, torus_at: f64, side: f64| {
        let c = Circle::new(down(circle, 10.0), len(5.0), Sense::Forward).unwrap();
        let s = Torus::new(down(torus_at, 8.0), len(5.0), len(2.0), Sense::Forward).unwrap();
        intersect_curve(
            &c.into(),
            &Extent1d::new(0.0, TAU).unwrap(),
            &s.into(),
            &Extent2d::from_bounds(0.0, 0.5, 1.0, side).unwrap(),
            zone(tol),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
    };
    let far = f64::from(1 << 20);
    for (i, off) in (801..1000).flat_map(|i| [(i, 0.0), (i, far)]) {
        let d = f64::from(i) / 100.0;
        let half = (25.0 - d * d / 4.0).sqrt();
        let (a, b) = (off + 15.0 - d / 2.0, off + 15.0 + d / 2.0);
        for (circle, torus_at) in [(a, b), (b, a)] {
            let mut ys: Vec<f64> = touches(circle, torus_at, 0.75)
                .iter()
                .map(|h| match h {
                    CurveSurfaceHit::Point { point, uv, .. } => {
                        assert!(
                            (point.x - off - 15.0).abs() < 1e-3 && uv.y <= 0.75,
                            "{d}: {h:?}"
                        );
                        point.y - 10.0
                    }
                    CurveSurfaceHit::Overlap { .. } => panic!("{d}: {h:?}"),
                })
                .collect();
            ys.sort_by(f64::total_cmp);
            assert_eq!(ys.len(), 2, "{d}: {ys:?}");
            assert!(
                (ys[0] + half).abs() < 1e-3 && (ys[1] - half).abs() < 1e-3,
                "{d}: {ys:?}"
            );
            let short = 0.75 - 1e-6 / (TAU * 2.0);
            assert!(touches(circle, torus_at, short).is_empty(), "{d}");
        }
    }
}

/// Review 1265B of row PF7507: the outer equator of a torus (radii 5 and 2) lies on it all round.
/// Where the tube range starts at the equator the circle is on that side, and is an overlap;
/// where it starts `1.8e-5` above, farther than the tolerance, the circle is clear of the
/// patch. So is a circle `8e-6` outside the torus where the range starts `7.9e-6` above (review
/// 1266R): each is within the tolerance, the two together are not. The same at the origin and
/// `2^30` mm off, where the rounding of the place alone is more than the tolerance.
#[test]
fn a_circle_past_a_torus_s_tube_side_is_clear_of_it_wherever_it_stands() {
    for off in [0.0, f64::from(1 << 30)] {
        let at = Frame::new(Point3::new(off, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        let s = Surface::from(Torus::new(at, len(5.0), len(2.0), Sense::Forward).unwrap());
        let hits = |r: f64, from: f64| {
            let c = Curve::from(Circle::new(at, len(r), Sense::Forward).unwrap());
            intersect_curve(
                &c,
                &Extent1d::new(0.0, TAU).unwrap(),
                &s,
                &Extent2d::from_bounds(0.0, from, 1.0, 0.125).unwrap(),
                zone(1e-5),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
        };
        for (r, from) in [(7.0, 1.6e-6), (7.000_008, 7e-7)] {
            let clear = hits(r, from);
            assert!(clear.is_empty(), "{off}, {r}: {clear:?}");
        }
        for r in [7.0, 7.000_008] {
            let on = hits(r, 0.0);
            assert!(
                matches!(on.as_slice(), [CurveSurfaceHit::Overlap { t }] if t.length() > TAU - 1e-9),
                "{off}, {r}: {on:?}"
            );
        }
    }
}

/// Review 1268Y of row PF7507: a circle of the torus's outer equator's radius, `8e-6` off its
/// axis, and a tube range that starts `7.9e-6` above the equator: part of the circle is within
/// the tolerance of the patch and part is not. `2^30` mm off, where the side is not told from
/// the equator, that is undecided whichever way the circle's own frame turns (its middle point
/// is near or far by it), never the whole turn or none. A range that starts within a hair of the
/// equator has the whole circle within the tolerance, both ways.
#[test]
fn a_circle_partly_near_a_torus_s_tube_side_is_not_decided_by_its_middle() {
    let off = f64::from(1 << 30);
    let at = Frame::new(Point3::new(off, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let s = Surface::from(Torus::new(at, len(5.0), len(2.0), Sense::Forward).unwrap());
    for x in [Vec3::X, Vec3::Y, -Vec3::X, -Vec3::Y] {
        let turned = Frame::new(Point3::new(off, 8e-6, 0.0), Vec3::Z, x).unwrap();
        let c = Curve::from(Circle::new(turned, len(7.0), Sense::Forward).unwrap());
        let hits = |from: f64| {
            intersect_curve(
                &c,
                &Extent1d::new(0.0, TAU).unwrap(),
                &s,
                &Extent2d::from_bounds(0.0, from, 1.0, 0.125).unwrap(),
                zone(1e-5),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
        };
        let part = hits(7e-7);
        assert!(
            matches!(part, Err(SurfaceError::Undecided { .. })),
            "{x:?}: {part:?}"
        );
        let on = hits(1e-9).unwrap();
        assert!(
            matches!(on.as_slice(), [CurveSurfaceHit::Overlap { t }] if t.length() > TAU - 1e-9),
            "{x:?}: {on:?}"
        );
    }
}

/// Review 1270R of row PF7507: circles in the plane that rests on a torus's crest (radii 5 and 2),
/// `2e-5` off its axis, and the tube range from the outer equator to the crest. The crest's height
/// does not tell its two sides apart: the part of the circle farther than 5 from the axis is on
/// the patch, the rest is past its rim. `2^30` mm off, where the rim is not told from what is
/// `3e-5` past it: the circle of radius 5 goes `2e-5` past, part of that within the tolerance and
/// part not, so it is undecided; the one of radius 5.000015 goes `5e-6` past and is an overlap
/// all round. At the origin each is cut where it crosses the rim. All whichever way the
/// circle's own frame turns.
#[test]
fn a_circle_about_a_torus_s_crest_is_read_by_the_side_of_the_crest_it_is_on() {
    let hits = |off: f64, r: f64, x: Vec3| {
        let at = Frame::new(Point3::new(off, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        let s = Surface::from(Torus::new(at, len(5.0), len(2.0), Sense::Forward).unwrap());
        let turned = Frame::new(Point3::new(off, 2e-5, 2.0), Vec3::Z, x).unwrap();
        let c = Curve::from(Circle::new(turned, len(r), Sense::Forward).unwrap());
        let hits = intersect_curve(
            &c,
            &Extent1d::new(0.0, TAU).unwrap(),
            &s,
            &Extent2d::from_bounds(0.0, 0.0, 1.0, 0.25).unwrap(),
            zone(1e-5),
            &mut Budget::unlimited(),
            &Stop::new(),
        );
        (c, hits)
    };
    let far = f64::from(1 << 30);
    for x in [Vec3::Y, -Vec3::Y, Vec3::X, -Vec3::X] {
        let (_, part) = hits(far, 5.0, x);
        assert!(
            matches!(part, Err(SurfaceError::Undecided { .. })),
            "{x:?}: {part:?}"
        );
        let (_, on) = hits(far, 5.000_015, x);
        let on = on.unwrap();
        assert!(
            matches!(on.as_slice(), [CurveSurfaceHit::Overlap { t }] if t.length() > TAU - 1e-9),
            "{x:?}: {on:?}"
        );
        for r in [5.0, 5.000_015] {
            let (c, on) = hits(0.0, r, x);
            let on = on.unwrap();
            let [CurveSurfaceHit::Overlap { t }] = on.as_slice() else {
                panic!("{r} {x:?}: {on:?}");
            };
            // rho^2 = r^2 + 2 r d sin + d^2 is 25 at the ends and more between.
            let sin = (25.0 - r * r - 4e-10) / (2.0 * r * 2e-5);
            assert!(
                (t.length() - (PI - 2.0 * fmath::asin(sin))).abs() < 1e-6,
                "{r} {x:?}: {t:?}"
            );
            let mid = c.point(0.5 * (t.min() + t.max()));
            assert!(mid.y > 5.0 && mid.x.abs() < 1e-5, "{r} {x:?}: {mid:?}");
        }
    }
}

/// Review 1272S of row PF7507: a line along x that rests on a torus's crest (radii 5 and 2),
/// from `1.6e-5` inside the rim at 5 from the axis to `2.6e-5` outside, and the tube range from the
/// outer equator to the crest. `2^38` mm off the model's numbers are 6e-5 apart, so both ends
/// round to one point; the line's own numbers still tell that it goes over the rim, farther from
/// the patch than the tolerance. It is undecided there, either way along; near the origin the
/// part outside the rim is the overlap.
#[test]
fn a_line_over_a_torus_s_rim_is_cut_there_where_the_place_hides_its_motion() {
    let hits = |off: f64, way: f64| {
        let at = Frame::new(Point3::new(off, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        let s = Surface::from(Torus::new(at, len(5.0), len(2.0), Sense::Forward).unwrap());
        let from = Point3::new(off + 5.0, 0.0, 2.0);
        let c = Curve::from(Line::new(from, Vec3::X * way).unwrap());
        let mut over = [-1.6e-5 * way, 2.6e-5 * way];
        over.sort_by(f64::total_cmp);
        intersect_curve(
            &c,
            &Extent1d::new(over[0], over[1]).unwrap(),
            &s,
            &Extent2d::from_bounds(0.0, 0.0, 1.0, 0.25).unwrap(),
            zone(1e-5),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
    };
    for way in [1.0, -1.0] {
        let far = hits(f64::from(1 << 19) * f64::from(1 << 19), way);
        assert!(
            matches!(far, Err(SurfaceError::Undecided { .. })),
            "{way}: {far:?}"
        );
        let near = hits(0.0, way).unwrap();
        let [CurveSurfaceHit::Overlap { t }] = near.as_slice() else {
            panic!("{way}: {near:?}");
        };
        let mut out = [t.min() * way, t.max() * way];
        out.sort_by(f64::total_cmp);
        assert!(
            out[0].abs() < 1e-12 && (out[1] - 2.6e-5).abs() < 1e-12,
            "{way}: {t:?}"
        );
    }
}

/// Review 1275J of row PF7507: a torus's (radii 5 and 2) own meridian circle over a radian that
/// goes over the crest, where the patch ends. In the ordinary turn, and one turn either way, the
/// part up to the crest is the overlap. Some `2^40` along, the doubles are 2.4e-4 apart and none
/// stands for the crest to the tolerance: undecided, on either side of zero, never an end `7.8e-5`
/// off the patch.
#[test]
fn a_meridian_is_cut_at_a_torus_s_rim_only_where_its_angle_can_say_it() {
    let at = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let s = Surface::from(Torus::new(at, len(5.0), len(2.0), Sense::Forward).unwrap());
    let round = Frame::new(Point3::new(5.0, 0.0, 0.0), -Vec3::Y, Vec3::X).unwrap();
    let c = Curve::from(Circle::new(round, len(2.0), Sense::Forward).unwrap());
    let hits = |turns: f64| {
        let from = turns * TAU;
        intersect_curve(
            &c,
            &Extent1d::new(from + 1.0, from + 2.0).unwrap(),
            &s,
            &Extent2d::from_bounds(0.0, 0.0, 1.0, 0.25).unwrap(),
            zone(1e-5),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
    };
    for turns in [0.0, 1.0, -1.0] {
        let on = hits(turns).unwrap();
        let [CurveSurfaceHit::Overlap { t }] = on.as_slice() else {
            panic!("{turns}: {on:?}");
        };
        let from = turns * TAU;
        assert!(
            t.min() == from + 1.0 && (t.max() - from - 0.5 * PI).abs() < 1e-12,
            "{turns}: {t:?}"
        );
    }
    let many = (f64::from(1 << 20) * f64::from(1 << 20) / TAU).round();
    for turns in [many, -many] {
        let far = hits(turns);
        assert!(
            matches!(far, Err(SurfaceError::Undecided { .. })),
            "{turns}: {far:?}"
        );
    }
}
