// Written for solidcorex. Apache-2.0.
//! The geometry records (research 63 RE2): every curve and surface kind round-trips to the
//! bit in binary and in text, from seeded samples built by the constructors and the edits
//! (transforms, mirrors, reversals, knot insertion, splits, degree elevation, rational in
//! both forms); binary → text → binary gives the same bytes; every truncation and
//! single-byte change of a record gives a value or a `ReadError`, never a panic, and a
//! value only when the changed input is that value's own spelling; and invalid geometry is
//! refused with the constructor's own cause.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::panic,
    clippy::unwrap_used
)]

use std::sync::Arc;

use scx_base::hash::Rng;
use scx_curve::arcs::Arcs;
use scx_curve::{
    AngleAxis, AngleLine2, AngleWave2, BoostLine2, Boosts, Chart, ChartKind, Circle, Circle2,
    Curve, Curve2, CurveError, Degenerate, Ellipse, Ellipse2, Hyperbola, Hyperbola2, Line, Line2,
    OnChart, Parabola, Parabola2, ParamShift,
};
use scx_num::Length;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Frame2, FrameAxis, FrameError, Sense};
use scx_num::math::Affine;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve, NurbsError};
use scx_nurbs_surface::{
    Boundary, Net, NurbsSurface, NurbsSurfaceError, ParamAxis, SideOrigin, WeightCause,
};
use scx_record::{
    ReadCause, ReadError, Reader, Record, Source, TextReader, TextWriter, WriteCause, Writer,
};
use scx_surface::{
    Cone, Cylinder, Offset, Plane, Procedural, ProceduralError, Sphere, Surface, SurfaceError,
    Torus,
};
use scx_testkit::sample::{self, Knots, Spec, Weights};

// ---- encoding helpers ------------------------------------------------------------------

fn bin<T: Record>(v: &T) -> Vec<u8> {
    let mut w = Writer::new();
    v.put(&mut w).unwrap();
    w.finish()
}

fn txt<T: Record>(v: &T) -> String {
    let mut w = TextWriter::new();
    v.put(&mut w).unwrap();
    w.finish()
}

fn from_bin<T: Record>(bytes: &[u8]) -> Result<T, ReadError> {
    let mut r = Reader::new(bytes);
    let v = T::take(&mut r)?;
    r.finish()?;
    Ok(v)
}

fn from_txt<T: Record>(text: &str) -> Result<T, ReadError> {
    let mut r = TextReader::new(text);
    let v = T::take(&mut r)?;
    r.finish()?;
    Ok(v)
}

/// `Debug` prints each `f64` as its shortest round-trip spelling, so equal `Debug` text is
/// equal bits (no value here holds a NaN); `PartialEq` alone would let `-0 == 0` through.
fn same<T: core::fmt::Debug + PartialEq>(a: &T, b: &T) -> bool {
    a == b && format!("{a:?}") == format!("{b:?}")
}

/// The value back to the bit in both encodings, and binary → text → binary equal bytes.
fn round_trip<T: Record + core::fmt::Debug + PartialEq>(v: &T) {
    let b = bin(v);
    let back: T = from_bin(&b).unwrap_or_else(|e| panic!("binary {e:?} for {v:?}"));
    assert!(same(&back, v), "binary changed {v:?} into {back:?}");
    assert_eq!(bin(&back), b);
    let t = txt(v);
    let back: T = from_txt(&t).unwrap_or_else(|e| panic!("text {e:?} for {v:?}\n{t}"));
    assert!(same(&back, v), "text changed {v:?} into {back:?}");
    assert_eq!(txt(&back), t);
    let via: T = from_txt(&txt(&from_bin::<T>(&b).unwrap())).unwrap();
    assert_eq!(bin(&via), b);
}

// ---- seeded values ---------------------------------------------------------------------

fn signed(rng: &mut Rng, scale: f64) -> f64 {
    rng.next_signed_unit() * scale
}

fn vec3(rng: &mut Rng, scale: f64) -> Vec3 {
    Vec3::new(signed(rng, scale), signed(rng, scale), signed(rng, scale))
}

fn point3(rng: &mut Rng) -> Point3 {
    Point3::new(signed(rng, 50.0), signed(rng, 50.0), signed(rng, 50.0))
}

fn length(rng: &mut Rng, lo: f64, hi: f64) -> Length {
    Length::from_mm(lo + rng.next_f64() * (hi - lo))
}

fn sense(rng: &mut Rng) -> Sense {
    if rng.next_u64() & 1 == 0 {
        Sense::Forward
    } else {
        Sense::Reversed
    }
}

fn frame(rng: &mut Rng) -> Frame {
    loop {
        if let Some(f) = Frame::new(point3(rng), vec3(rng, 1.0), vec3(rng, 1.0)) {
            return f;
        }
    }
}

fn frame2(rng: &mut Rng) -> Frame2 {
    loop {
        let o = Point2::new(signed(rng, 50.0), signed(rng, 50.0));
        if let Some(f) = Frame2::new(o, Vec2::new(signed(rng, 1.0), signed(rng, 1.0))) {
            return f;
        }
    }
}

/// A rotation about a random axis, a translation, or a mirror in a random plane.
fn affine(rng: &mut Rng) -> Affine {
    match rng.next_u64() % 3 {
        0 => loop {
            if let Ok(a) = Affine::rotation(point3(rng), vec3(rng, 1.0), signed(rng, 3.0)) {
                return a;
            }
        },
        1 => Affine::translation(vec3(rng, 20.0)),
        _ => Affine::from_axes(
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, -1.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Point3::new(0.0, 0.0, 0.0),
        ),
    }
}

fn spec(rng: &mut Rng, knots: Knots) -> Spec {
    let degree = 1 + (rng.next_u64() % 4) as usize;
    let count = degree + 1 + (rng.next_u64() % 5) as usize;
    Spec {
        degree,
        count,
        knots,
    }
}

const KNOTS: [Knots; 4] = [
    Knots::Uniform,
    Knots::Random,
    Knots::Clustered,
    Knots::Multiple,
];
const WEIGHTS: [Weights; 3] = [Weights::Unit, Weights::Moderate, Weights::NearZero];

/// A NURBS curve from the sampler, through `new` or (rational) `from_homogeneous`.
fn nurbs<const D: usize>(rng: &mut Rng, i: usize) -> Option<NurbsCurve<D>> {
    let s = spec(rng, KNOTS[i % 4]);
    let data = sample::curve::<D>(rng, s, WEIGHTS[(i / 4) % 3]);
    let knots = KnotVector::new(data.degree, data.knots).ok()?;
    match data.weights {
        Some(w) if i % 2 == 1 => {
            let wp: Vec<[f64; D]> = data
                .points
                .iter()
                .zip(&w)
                .map(|(p, &w)| p.map(|x| x * w * 1.1))
                .collect();
            NurbsCurve::from_homogeneous(knots, wp, w).ok()
        }
        w => NurbsCurve::new(knots, data.points, w).ok(),
    }
}

/// The curve after one of the edits.
fn edited<const D: usize>(c: NurbsCurve<D>, rng: &mut Rng) -> NurbsCurve<D> {
    let k = c.knots();
    let (a, b) = (k[c.degree()], k[k.len() - 1 - c.degree()]);
    let t = a + (0.2 + 0.6 * rng.next_f64()) * (b - a);
    match rng.next_u64() % 5 {
        0 => c.insert_knot(t, 1).unwrap_or(c),
        1 => c.split(t).map(|(l, _)| l).unwrap_or(c),
        2 => c.split(t).map(|(_, r)| r).unwrap_or(c),
        3 => c.elevate(1).unwrap_or(c),
        _ => c.reversed(),
    }
}

fn nurbs_surface(rng: &mut Rng, i: usize) -> Option<NurbsSurface<3>> {
    let su = spec(rng, KNOTS[i % 4]);
    let sv = spec(rng, KNOTS[(i / 4) % 4]);
    let data = sample::surface::<3>(rng, (su, sv), WEIGHTS[(i / 2) % 3]);
    let u = KnotVector::new(data.degrees.0, data.knots_u).ok()?;
    let v = KnotVector::new(data.degrees.1, data.knots_v).ok()?;
    let (rows, cols) = (su.count, sv.count);
    match data.weights {
        Some(w) if i % 2 == 1 => {
            let wp: Vec<[f64; 3]> = data
                .points
                .iter()
                .zip(&w)
                .map(|(p, &w)| p.map(|x| x * w * 1.1))
                .collect();
            let (wp, w) = (
                Net::new(rows, cols, wp).ok()?,
                Net::new(rows, cols, w).ok()?,
            );
            NurbsSurface::from_homogeneous(u, v, wp, w).ok()
        }
        w => {
            let w = match w {
                Some(w) => Some(Net::new(rows, cols, w).ok()?),
                None => None,
            };
            NurbsSurface::new(u, v, Net::new(rows, cols, data.points).ok()?, w).ok()
        }
    }
}

fn axis(rng: &mut Rng) -> ParamAxis {
    if rng.next_u64() & 1 == 0 {
        ParamAxis::U
    } else {
        ParamAxis::V
    }
}

fn edited_surface(s: NurbsSurface<3>, rng: &mut Rng) -> NurbsSurface<3> {
    let ax = axis(rng);
    let k = s.knots(ax);
    let p = s.degree(ax);
    let (a, b) = (k[p], k[k.len() - 1 - p]);
    let t = a + (0.2 + 0.6 * rng.next_f64()) * (b - a);
    match rng.next_u64() % 6 {
        0 => s.insert_knot(ax, t, 1).unwrap_or(s),
        1 => s.split(ax, t).map(|(l, _)| l).unwrap_or(s),
        2 => s.elevate(ax, 1).unwrap_or(s),
        3 => s.reversed(ax),
        4 => s.swapped(),
        _ => s.transformed(&affine(rng)).unwrap_or(s),
    }
}

fn curves(seed: u64, n: usize) -> Vec<Curve> {
    let mut rng = Rng::new(seed);
    let mut out = Vec::new();
    for i in 0..n {
        let f = frame(&mut rng);
        let s = sense(&mut rng);
        let c = match i % 6 {
            0 => Curve::Line(Line::new(point3(&mut rng), vec3(&mut rng, 10.0)).unwrap()),
            1 => Curve::Circle(Circle::new(f, length(&mut rng, 0.01, 30.0), s).unwrap()),
            2 => Curve::Ellipse(
                Ellipse::new(
                    f,
                    length(&mut rng, 0.01, 30.0),
                    length(&mut rng, 0.01, 30.0),
                    s,
                )
                .unwrap(),
            ),
            3 => Curve::Parabola(Parabola::new(f, length(&mut rng, 0.01, 30.0), s).unwrap()),
            4 => Curve::Hyperbola(
                Hyperbola::new(
                    f,
                    length(&mut rng, 0.01, 30.0),
                    length(&mut rng, 0.01, 30.0),
                    s,
                )
                .unwrap(),
            ),
            _ => match nurbs::<3>(&mut rng, i / 6) {
                Some(c) => {
                    let c = if i % 4 == 0 { edited(c, &mut rng) } else { c };
                    Curve::Nurbs(Arc::new(c))
                }
                None => continue,
            },
        };
        out.push(c.clone());
        // Every third value also through a rotation, translation or mirror, and reversed.
        if i % 3 == 0
            && let Ok((t, _)) = c.transformed(&affine(&mut rng))
        {
            out.push(t.reversed());
            out.push(t);
        }
    }
    out
}

fn curves2(seed: u64, n: usize) -> Vec<Curve2> {
    let mut rng = Rng::new(seed);
    let mut out = Vec::new();
    for i in 0..n {
        let f = frame2(&mut rng);
        let s = sense(&mut rng);
        let arcs = if rng.next_u64() & 1 == 0 {
            Arcs::half()
        } else {
            Arcs::turn(0.5 + 10.0 * rng.next_f64())
        };
        let c = match i % 10 {
            0 => Curve2::Line(
                Line2::new(
                    Point2::new(signed(&mut rng, 5.0), signed(&mut rng, 5.0)),
                    Vec2::new(signed(&mut rng, 2.0), 0.5 + rng.next_f64()),
                )
                .unwrap(),
            ),
            1 => Curve2::Circle(Circle2::new(f, length(&mut rng, 0.01, 30.0), s).unwrap()),
            2 => Curve2::Ellipse(
                Ellipse2::new(
                    f,
                    length(&mut rng, 0.01, 30.0),
                    length(&mut rng, 0.01, 30.0),
                    s,
                )
                .unwrap(),
            ),
            3 => Curve2::Parabola(Parabola2::new(f, length(&mut rng, 0.01, 30.0), s).unwrap()),
            4 => Curve2::Hyperbola(
                Hyperbola2::new(
                    f,
                    length(&mut rng, 0.01, 30.0),
                    length(&mut rng, 0.01, 30.0),
                    s,
                )
                .unwrap(),
            ),
            5 => match nurbs::<2>(&mut rng, i / 8) {
                Some(c) => {
                    let c = if i % 3 == 0 { edited(c, &mut rng) } else { c };
                    Curve2::Nurbs(Arc::new(c))
                }
                None => continue,
            },
            6 => Curve2::AngleLine(
                AngleLine2::new(
                    arcs,
                    if i % 16 < 8 {
                        AngleAxis::U
                    } else {
                        AngleAxis::V
                    },
                    signed(&mut rng, 4.0),
                    s,
                    signed(&mut rng, 4.0),
                    signed(&mut rng, 3.0),
                )
                .unwrap(),
            ),
            8 => {
                let kind = match i % 5 {
                    0 => ChartKind::Plane,
                    1 => ChartKind::Cylinder {
                        radius: length(&mut rng, 0.01, 30.0),
                    },
                    2 => ChartKind::Cone,
                    3 => ChartKind::Sphere,
                    _ => ChartKind::Torus {
                        major: length(&mut rng, 0.01, 30.0),
                    },
                };
                let chart = Chart::new(frame(&mut rng), s, kind).unwrap();
                let circle = Circle::new(frame(&mut rng), length(&mut rng, 0.01, 30.0), s);
                let start = signed(&mut rng, 3.0);
                let over = Extent1d::new(start, start + 0.1 + rng.next_f64()).unwrap();
                let mut end = || Point2::new(signed(&mut rng, 4.0), signed(&mut rng, 4.0));
                let ends = [end(), end()];
                let made = OnChart::new(Curve::Circle(circle.unwrap()), chart, over, ends).unwrap();
                // Every third one is seen through a parameter shift, so the
                // shifted tag round-trips too.
                let j = i / 9;
                let made = match ParamShift::try_affine(
                    0.25 * (j % 7) as f64 - 0.5,
                    1.0 + 0.5 * (j % 5) as f64,
                ) {
                    Some(shift) if j % 3 == 0 => made.reparametrized(shift).unwrap(),
                    _ => made,
                };
                Curve2::from(made)
            }
            9 => {
                let t0 = signed(&mut rng, 3.0);
                let t1 = t0 + 0.1 + 4.0 * rng.next_f64();
                #[allow(clippy::cast_possible_truncation)] // i % 7 + 1 <= 7
                let pieces = (i % 7 + 1) as u32;
                Curve2::BoostLine(
                    BoostLine2::new(
                        Boosts::new(t0, t1, pieces).unwrap(),
                        if i % 20 < 10 {
                            AngleAxis::U
                        } else {
                            AngleAxis::V
                        },
                        signed(&mut rng, 2.0),
                        s,
                        signed(&mut rng, 4.0),
                        if i % 3 == 0 {
                            0.0
                        } else {
                            signed(&mut rng, 3.0)
                        },
                    )
                    .unwrap(),
                )
            }
            _ => Curve2::AngleWave(
                AngleWave2::new(
                    arcs,
                    signed(&mut rng, 4.0),
                    s,
                    signed(&mut rng, 1.0),
                    signed(&mut rng, 0.5),
                    if i % 16 < 8 {
                        0.0
                    } else {
                        signed(&mut rng, 0.5)
                    },
                )
                .unwrap(),
            ),
        };
        if i % 2 == 0 {
            out.push(c.reversed());
        }
        out.push(c);
    }
    out
}

fn surfaces(seed: u64, n: usize) -> Vec<Surface> {
    let mut rng = Rng::new(seed);
    let mut out = Vec::new();
    for i in 0..n {
        let f = frame(&mut rng);
        let s = sense(&mut rng);
        let v = match i % 6 {
            0 => Surface::Plane(Plane::new(f)),
            1 => Surface::Cylinder(Cylinder::new(f, length(&mut rng, 0.01, 30.0), s).unwrap()),
            2 => Surface::Cone(
                Cone::new(
                    f,
                    length(&mut rng, 0.0, 30.0),
                    signed(&mut rng, 1.5).clamp(-1.5, 1.5) + if i % 12 < 6 { 0.01 } else { -0.01 },
                    s,
                )
                .unwrap_or_else(|_| Cone::new(f, Length::from_mm(1.0), 0.5, s).unwrap()),
            ),
            3 => Surface::Sphere(Sphere::new(f, length(&mut rng, 0.01, 30.0), s).unwrap()),
            4 => {
                let minor = length(&mut rng, 0.01, 10.0);
                let major = Length::from_mm(minor.mm() + 0.01 + 20.0 * rng.next_f64());
                Surface::Torus(Torus::new(f, major, minor, s).unwrap())
            }
            _ => match nurbs_surface(&mut rng, i / 6) {
                Some(n) => {
                    let n = if i % 4 == 0 {
                        edited_surface(n, &mut rng)
                    } else {
                        n
                    };
                    Surface::Nurbs(Arc::new(n))
                }
                None => continue,
            },
        };
        out.push(v.clone());
        if i % 3 == 0 {
            out.push(v.reversed(axis(&mut rng)).0);
            if let Ok((t, _)) = v.transformed(&affine(&mut rng)) {
                out.push(t);
            }
        }
    }
    out
}

fn tally<T: core::fmt::Debug>(values: &[T]) -> std::collections::BTreeMap<String, usize> {
    let mut kinds = std::collections::BTreeMap::new();
    for v in values {
        let name: String = format!("{v:?}")
            .chars()
            .take_while(|c| c.is_alphanumeric())
            .collect();
        *kinds.entry(name).or_insert(0) += 1;
    }
    kinds
}

// ---- round trips -----------------------------------------------------------------------

#[test]
fn frames_round_trip_to_the_bit() {
    let mut rng = Rng::new(0xf4a3e);
    for _ in 0..2000 {
        let f = frame(&mut rng);
        round_trip(&f);
        if let Some((t, _)) = f.transformed(&affine(&mut rng)) {
            round_trip(&t);
        }
        round_trip(&f.half_turn_about_x());
        round_trip(&frame2(&mut rng));
    }
}

#[test]
fn every_curve_kind_round_trips_to_the_bit() {
    let all = curves(0xc0e7e, 600);
    let kinds = tally(&all);
    for k in [
        "Line",
        "Circle",
        "Ellipse",
        "Parabola",
        "Hyperbola",
        "Nurbs",
    ] {
        assert!(kinds.get(k).copied().unwrap_or(0) >= 20, "{k}: {kinds:?}");
    }
    for c in &all {
        round_trip(c);
    }
}

#[test]
fn every_curve2_kind_round_trips_to_the_bit() {
    let all = curves2(0xc0e72, 800);
    let kinds = tally(&all);
    for k in [
        "Line",
        "Circle",
        "Ellipse",
        "Parabola",
        "Hyperbola",
        "Nurbs",
        "AngleLine",
        "AngleWave",
        "BoostLine",
        "OnChart",
    ] {
        assert!(kinds.get(k).copied().unwrap_or(0) >= 20, "{k}: {kinds:?}");
    }
    for c in &all {
        round_trip(c);
    }
}

#[test]
fn every_surface_kind_round_trips_to_the_bit() {
    let all = surfaces(0x5af4ce, 600);
    let kinds = tally(&all);
    for k in ["Plane", "Cylinder", "Cone", "Sphere", "Torus", "Nurbs"] {
        assert!(kinds.get(k).copied().unwrap_or(0) >= 20, "{k}: {kinds:?}");
    }
    for s in &all {
        round_trip(s);
    }
}

/// Rational values in both forms, and their edits, each with one spelling.
#[test]
fn rational_nurbs_in_both_forms_round_trip() {
    let mut rng = Rng::new(0x4a710);
    let (mut points, mut homogeneous) = (0, 0);
    for i in 0..3000 {
        let Some(c) = nurbs::<3>(&mut rng, i) else {
            continue;
        };
        let c = if i % 3 == 0 { edited(c, &mut rng) } else { c };
        if c.weights().is_some() {
            match txt(&Curve::Nurbs(Arc::new(c.clone()))).contains("homogeneous") {
                true => homogeneous += 1,
                false => points += 1,
            }
        }
        round_trip(&c);
        round_trip(&c.reversed());
    }
    assert!(points > 100 && homogeneous > 100, "{points} {homogeneous}");
    for i in 0..600 {
        if let Some(s) = nurbs_surface(&mut rng, i) {
            round_trip(&edited_surface(s.clone(), &mut rng));
            round_trip(&s);
        }
    }
}

/// A trim whose last span is shorter than the pin's knot zero (#23969: the trim of a hole on a
/// plane of NIST `nist_ftc_09_asme1_rd.stp` #5384, cut a hair past a knot of its circle's form,
/// and the pin's degree 1 case). The pin's kernel made the span's knots one, leaving a knot
/// more than degree + 1 times and control points of no support, which its record then had to
/// drop; here a knot vector is kept as given (none is merged, and none repeating more than
/// degree + 1 times is built), so the curve keeps every point and round-trips to the bit.
#[test]
fn a_span_shorter_than_the_pins_knot_zero_is_kept() {
    let e = 1.282_418_615_744_518_3e-12;
    let d = 2.000_000_000_001_278_5;
    let pw = [
        [
            71.959_728_485_207_44,
            5.653_398_447_428_232,
            0.999_999_999_999_248_8,
        ],
        [
            49.891_024_484_297_68,
            3.005_368_878_934_202,
            0.707_106_781_186_923_2,
        ],
        [69.153_398_447_429_95, 5.653_398_447_435_025, 1.0],
        [
            47.906_649_484_272_99,
            4.989_743_878_930_806,
            std::f64::consts::FRAC_1_SQRT_2,
        ],
        [69.153_398_447_429_95, 8.459_728_485_269_135, 1.0],
        [
            69.153_398_447_405_32,
            8.459_728_485_267_236,
            0.999_999_999_999_625_5,
        ],
        [
            69.153_398_447_380_7,
            8.459_728_485_265_337,
            0.999_999_999_999_251,
        ],
    ];
    let knots = vec![e, e, e, 1.0, 1.0, 2.0, 2.0, d, d, d];
    let trim = NurbsCurve::<2>::from_homogeneous(
        KnotVector::new(2, knots.clone()).unwrap(),
        pw.iter().map(|q| [q[0], q[1]]).collect(),
        pw.iter().map(|q| q[2]).collect(),
    )
    .unwrap();
    assert_eq!(trim.knots(), &knots[..]);
    assert_eq!(trim.points().len(), 7);
    round_trip(&trim);
    let t = 1.278_532_835_158_330_3e-12;
    let line = NurbsCurve::<2>::new(
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0 + t, 1.0 + t]).unwrap(),
        vec![[0.0, 0.0], [1.0, 0.0], [1.0 + t, 0.0]],
        None,
    )
    .unwrap();
    assert_eq!(line.knots(), [0.0, 0.0, 1.0, 1.0 + t, 1.0 + t]);
    round_trip(&line);
    // What the pin's knot fix-up made of it (knot 1 three times at degree 1) is refused.
    assert!(matches!(
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0, 1.0]),
        Err(NurbsError::Multiplicity { .. })
    ));
}

/// The wall of a cylinder (its u round the axis, closed), its ends `gap` apart.
fn closed_wall(gap: f64) -> NurbsSurface<3> {
    let knots = vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 4.0, 4.0, 4.0];
    let ring = [
        [5.0, 0.0],
        [5.0, 5.0],
        [0.0, 5.0],
        [-5.0, 5.0],
        [-5.0, 0.0],
        [-5.0, -5.0],
        [0.0, -5.0],
        [5.0, -5.0],
        [5.0, gap],
    ];
    let (p, w): (Vec<[f64; 3]>, Vec<f64>) = ring
        .iter()
        .enumerate()
        .flat_map(|(k, &[x, y])| {
            let w = if k % 2 == 1 { 0.5f64.sqrt() } else { 1.0 };
            [([x, y, 0.0], w), ([x, y, 4.0], w)]
        })
        .unzip();
    NurbsSurface::new(
        KnotVector::new(2, knots).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(9, 2, p).unwrap(),
        Some(Net::new(9, 2, w).unwrap()),
    )
    .unwrap()
}

/// A net keeps the period it has recorded (PF717; versions up to 3 lost it): in u, in v, in
/// both, rational or not, moved far off and back so that its ends are apart by more than the
/// rounding the period was proved to.
#[test]
fn a_recorded_period_round_trips_to_the_bit() {
    let wall = closed_wall(0.0).with_period(ParamAxis::U).unwrap();
    let flat = Net::new(2, 2, vec![[1.0, 2.0, 3.0]; 4]).unwrap();
    let line = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let both = NurbsSurface::new(line(), line(), flat, None)
        .unwrap()
        .with_periods();
    assert!(both.period(ParamAxis::U).is_some() && both.period(ParamAxis::V).is_some());
    let turn = Affine::rotation(Point3::new(1.0, 2.0, 3.0), Vec3::new(1.0, 2.0, 2.0), 0.7).unwrap();
    // Its ends 5e-9 apart: within the rounding scale, 6e-9, and 7.5e-9 once moved to where the
    // numbers are that far apart and back.
    let mut back = closed_wall(5e-9).with_period(ParamAxis::U).unwrap();
    for by in [5e7, -5e7] {
        let by = Affine::translation(Vec3::new(0.0, by, 0.0));
        back = back.transformed(&by).unwrap();
    }
    assert!(back.clone().with_period(ParamAxis::U).is_err());
    for s in [
        wall.swapped(),
        wall.reversed(ParamAxis::U),
        back.transformed(&turn).unwrap(),
        back,
        both,
        wall,
    ] {
        round_trip(&s);
        round_trip(&Surface::Nurbs(Arc::new(s)));
    }
}

/// A period a record states for a net whose ends do not meet is refused, not believed.
#[test]
fn a_period_stated_for_an_open_net_is_refused() {
    let good = txt(&closed_wall(0.0).with_period(ParamAxis::U).unwrap());
    for (text, axis) in [
        (good.replace("periodic_u", "periodic_v"), ParamAxis::V),
        (good.replace("periodic_u", "periodic_uv"), ParamAxis::V),
        (
            txt(&closed_wall(1e-5)).replacen("points", "periodic_u\npoints", 1),
            ParamAxis::U,
        ),
    ] {
        let e = from_txt::<NurbsSurface<3>>(&text).unwrap_err();
        let want = SurfaceError::Nurbs(NurbsSurfaceError::NotClosed { axis });
        assert_eq!(e.cause, ReadCause::Surface(Box::new(want)), "{text}");
    }
}

/// A recorded net whose knots are too few for its degree is refused with the constructor's own
/// cause, kept whole down the `source()` chain: the pin's
/// `prepare_retains_the_original_surface_evaluation_error` (its record `Face` with a degree-one
/// spline of two u knots, whose evaluation error `prepare` must keep as the error's source).
/// scx's surface cannot exist with such knots, so the refusal comes as the record is read and
/// names the axis and the counts.
#[test]
fn a_recorded_net_with_too_few_knots_keeps_its_cause_down_the_source_chain() {
    use std::error::Error;
    let line = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let flat = Net::new(2, 2, vec![[0.0; 3]; 4]).unwrap();
    let good = txt(&NurbsSurface::new(line(), line(), flat, None).unwrap());
    let (first, rest) = good.split_once('\n').unwrap();
    let (knots, rest) = rest.split_once('\n').unwrap();
    // The u knots `[0, 1]` for degree one: two where four are needed.
    let short = knots.replacen("0 0 1 1", "0 1", 1).replacen('4', "2", 1);
    let bad = format!("{first}\n{short}\n{rest}");
    let e = from_txt::<NurbsSurface<3>>(&bad).unwrap_err();
    let want = SurfaceError::Nurbs(NurbsSurfaceError::BadKnots {
        axis: ParamAxis::U,
        cause: NurbsError::TooFewKnots {
            count: 2,
            needed: 4,
        },
    });
    assert_eq!(e.cause, ReadCause::Surface(Box::new(want)), "{bad}");
    let cause = e
        .source()
        .and_then(Error::source)
        .and_then(Error::source)
        .and_then(Error::source)
        .and_then(|c| c.downcast_ref::<NurbsError>());
    assert_eq!(
        cause,
        Some(&NurbsError::TooFewKnots {
            count: 2,
            needed: 4
        })
    );
}

// ---- corruption ------------------------------------------------------------------------

fn corrupt_bin<T: Record + core::fmt::Debug>(good: &[u8]) -> usize {
    let mut decoded = 0;
    for len in 0..good.len() {
        let e = from_bin::<T>(&good[..len]).unwrap_err();
        assert!(e.at <= len);
    }
    let mut b = good.to_vec();
    for i in 0..b.len() {
        let orig = b[i];
        for v in 0..=u8::MAX {
            if v == orig {
                continue;
            }
            b[i] = v;
            match from_bin::<T>(&b) {
                Ok(s) => {
                    assert_eq!(bin(&s), b, "byte {i} = {v}: another spelling");
                    decoded += 1;
                }
                Err(e) => assert!(e.at <= b.len()),
            }
        }
        b[i] = orig;
    }
    decoded
}

fn corrupt_txt<T: Record + core::fmt::Debug>(good: &str) -> usize {
    let mut decoded = 0;
    for len in 0..good.len() {
        let e = from_txt::<T>(&good[..len]).unwrap_err();
        assert!(e.at <= len);
    }
    let mut b = good.as_bytes().to_vec();
    for i in 0..b.len() {
        let orig = b[i];
        for v in 0..=u8::MAX {
            if v == orig {
                continue;
            }
            b[i] = v;
            let Ok(t) = core::str::from_utf8(&b) else {
                continue;
            };
            match from_txt::<T>(t) {
                Ok(s) => {
                    assert_eq!(txt(&s), t, "byte {i} = {v}: another spelling");
                    decoded += 1;
                }
                Err(e) => assert!(e.at <= t.len()),
            }
        }
        b[i] = orig;
    }
    decoded
}

fn first_of_each<T: core::fmt::Debug + Clone>(all: &[T], per_kind: usize) -> Vec<T> {
    let mut seen = std::collections::BTreeMap::<String, usize>::new();
    let mut out = Vec::new();
    for v in all {
        let k: String = format!("{v:?}")
            .chars()
            .take_while(|c| c.is_alphanumeric())
            .collect();
        let n = seen.entry(k).or_insert(0);
        if *n < per_kind {
            *n += 1;
            out.push(v.clone());
        }
    }
    out
}

#[test]
fn corrupted_records_never_panic() {
    let mut decoded = 0;
    // Small NURBS keep the sweep short: degree 1-2 with few points.
    for c in first_of_each(&curves(0xbad1, 60), 2) {
        if format!("{c:?}").len() > 2000 {
            continue;
        }
        decoded += corrupt_bin::<Curve>(&bin(&c));
        decoded += corrupt_txt::<Curve>(&txt(&c));
    }
    for c in first_of_each(&curves2(0xbad2, 80), 2) {
        if format!("{c:?}").len() > 2000 {
            continue;
        }
        decoded += corrupt_bin::<Curve2>(&bin(&c));
        decoded += corrupt_txt::<Curve2>(&txt(&c));
    }
    for s in first_of_each(&surfaces(0xbad3, 60), 2) {
        if format!("{s:?}").len() > 3000 {
            continue;
        }
        decoded += corrupt_bin::<Surface>(&bin(&s));
        decoded += corrupt_txt::<Surface>(&txt(&s));
    }
    // Changed number bytes mostly give another valid value; that each one re-encodes to its
    // input is what the sweep checks.
    assert!(decoded > 0);
}

// ---- refusals --------------------------------------------------------------------------

/// The text with the one word `old` changed to `new`.
fn swap_word(text: &str, old: &str, new: &str) -> String {
    let mut hits = 0;
    let out: String = text
        .split_inclusive([' ', '\n'])
        .map(|w| {
            let (word, sep) = w.split_at(w.trim_end_matches([' ', '\n']).len());
            if word == old {
                hits += 1;
                format!("{new}{sep}")
            } else {
                w.to_owned()
            }
        })
        .collect();
    assert_eq!(hits, 1, "{old} in {text}");
    out
}

/// The bytes with the one `f64` `old` changed to `new`.
fn swap_f64(bytes: &[u8], old: f64, new: f64) -> Vec<u8> {
    for (o, n) in [
        (old.to_le_bytes(), new.to_le_bytes()),
        (old.to_be_bytes(), new.to_be_bytes()),
    ] {
        let at: Vec<usize> = (0..=bytes.len() - 8)
            .filter(|&i| bytes[i..i + 8] == o)
            .collect();
        if at.len() == 1 {
            let mut b = bytes.to_vec();
            b[at[0]..at[0] + 8].copy_from_slice(&n);
            return b;
        }
    }
    panic!("{old} not found once");
}

/// Both encodings of `v` with `old` changed to `new`, read back: the two causes.
fn refused<T: Record + core::fmt::Debug>(v: &T, old: f64, new: f64) -> [ReadCause; 2] {
    let b = from_bin::<T>(&swap_f64(&bin(v), old, new)).unwrap_err();
    let t = from_txt::<T>(&swap_word(&txt(v), &old.to_string(), &new.to_string())).unwrap_err();
    assert_eq!(b.cause, t.cause);
    [b.cause, t.cause]
}

fn plain_frame() -> Frame {
    Frame::from_axes(
        Point3::new(0.25, 0.5, 0.75),
        Vec3::new(0.6, 0.8, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    )
    .unwrap()
}

#[test]
fn a_zero_radius_circle_is_refused_with_the_constructors_cause() {
    let c =
        Curve::Circle(Circle::new(plain_frame(), Length::from_mm(1.375), Sense::Forward).unwrap());
    for cause in refused(&c, 1.375, 0.0) {
        let ReadCause::Curve(e) = cause else {
            panic!("{cause:?}")
        };
        assert_eq!(
            *e,
            CurveError::Degenerate(Degenerate::Radius { radius: 0.0 })
        );
    }
    let s = Surface::Sphere(
        Sphere::new(plain_frame(), Length::from_mm(1.375), Sense::Forward).unwrap(),
    );
    for cause in refused(&s, 1.375, -1.0) {
        assert!(matches!(cause, ReadCause::Surface(_)), "{cause:?}");
    }
}

#[test]
fn a_non_unit_axis_is_refused() {
    let c =
        Curve::Circle(Circle::new(plain_frame(), Length::from_mm(1.375), Sense::Forward).unwrap());
    for cause in refused(&c, 0.6, 0.7) {
        let ReadCause::Frame(FrameError::NotUnit { axis, .. }) = cause else {
            panic!("{cause:?}")
        };
        assert_eq!(axis, FrameAxis::X);
    }
    // Unit but not square: x = (0.6, 0.8, 0), z = (0, 0.6, 0.8) after both changes.
    let f = Frame::from_axes(
        Point3::new(0.25, 0.5, 0.75),
        Vec3::new(0.6, 0.8, 0.0),
        Vec3::new(0.0, -0.0, 1.0),
    )
    .unwrap();
    let t = swap_word(&swap_word(&txt(&f), "-0", "0.6"), "1", "0.8");
    let e = from_txt::<Frame>(&t).unwrap_err();
    assert!(
        matches!(e.cause, ReadCause::Frame(FrameError::NotSquare { .. })),
        "{e:?}"
    );
}

fn plain_curve(weights: bool) -> NurbsCurve<3> {
    let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.25, 0.75, 1.0, 1.0, 1.0]).unwrap();
    let points = vec![
        [1.5, 2.5, 3.5],
        [4.5, 5.5, 6.5],
        [7.5, 8.5, 9.5],
        [10.5, 11.5, 12.5],
        [13.5, 14.5, 15.5],
    ];
    let w = weights.then(|| vec![2.0, 0.625, 4.0, 8.0, 16.0]);
    NurbsCurve::new(knots, points, w).unwrap()
}

#[test]
fn decreasing_knots_are_refused() {
    let c = Curve::Nurbs(Arc::new(plain_curve(false)));
    for cause in refused(&c, 0.25, 0.875) {
        let ReadCause::Curve(e) = cause else {
            panic!("{cause:?}")
        };
        assert!(
            matches!(*e, CurveError::Nurbs(NurbsError::KnotsDecrease { .. })),
            "{e:?}"
        );
    }
}

#[test]
fn a_weight_not_positive_is_refused() {
    let c = Curve::Nurbs(Arc::new(plain_curve(true)));
    for new in [0.0, -0.625] {
        for cause in refused(&c, 0.625, new) {
            let ReadCause::Curve(e) = cause else {
                panic!("{cause:?}")
            };
            assert_eq!(
                *e,
                CurveError::Nurbs(NurbsError::Weight {
                    index: 1,
                    weight: new
                })
            );
        }
    }
    let u = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let points = Net::new(2, 2, vec![[1.5; 3], [2.5; 3], [3.5; 3], [4.5; 3]]).unwrap();
    let weights = Net::new(2, 2, vec![1.0, 2.0, 0.625, 4.0]).unwrap();
    let s = Surface::Nurbs(Arc::new(
        NurbsSurface::new(u.clone(), u, points, Some(weights)).unwrap(),
    ));
    for cause in refused(&s, 0.625, -0.625) {
        let ReadCause::Surface(e) = cause else {
            panic!("{cause:?}")
        };
        assert!(
            matches!(
                *e,
                SurfaceError::Nurbs(NurbsSurfaceError::BadWeights(WeightCause::NotPositive {
                    row: 1,
                    col: 0,
                    ..
                }))
            ),
            "{e:?}"
        );
    }
}

#[test]
fn a_second_spelling_of_a_rational_value_is_refused() {
    // Weights 0.625 and powers of two: the stored points read as homogeneous points give
    // points `P / w` whose products with `w` are exact, so the value those numbers build
    // is already spelled as points, and the homogeneous record is a second spelling.
    let c = plain_curve(true);
    let t = txt(&c);
    assert!(t.contains("points") && !t.contains("homogeneous"));
    let e = from_txt::<NurbsCurve<3>>(&swap_word(&t, "points", "homogeneous")).unwrap_err();
    assert!(matches!(e.cause, ReadCause::NonCanonical { .. }), "{e:?}");
}

#[test]
fn a_single_arc_angle_line_round_trips() {
    let a = Curve2::AngleLine(
        AngleLine2::on_arc(
            Arcs::mobius(1.3).unwrap(),
            4.25,
            AngleAxis::V,
            -0.7,
            Sense::Reversed,
            0.25,
        )
        .unwrap(),
    );
    round_trip(&a);
}

#[test]
fn a_period_not_positive_is_refused() {
    let a = Curve2::AngleLine(
        AngleLine2::new(
            Arcs::turn(6.25),
            AngleAxis::U,
            0.5,
            Sense::Forward,
            1.5,
            2.5,
        )
        .unwrap(),
    );
    for new in [0.0, -6.25] {
        for cause in refused(&a, 6.25, new) {
            let ReadCause::Curve(e) = cause else {
                panic!("{cause:?}")
            };
            assert_eq!(
                *e,
                CurveError::Degenerate(Degenerate::Period { period: new })
            );
        }
    }
}

/// `n` as a record of format `version` holds it, its bytes read with that version named.
fn read_as(version: u16, n: &NurbsSurface<3>) -> NurbsSurface<3> {
    let bytes = bin(n);
    let mut r = Reader::new(&bytes);
    r.set_version(version);
    let got = NurbsSurface::take(&mut r).unwrap();
    r.finish().unwrap();
    got
}

/// `n` from its homogeneous numbers alone: what a record before format 36 held of it.
fn numbers(n: &NurbsSurface<3>) -> NurbsSurface<3> {
    let knots = |a| n.knot_vector(a).clone();
    NurbsSurface::from_homogeneous(
        knots(ParamAxis::U),
        knots(ParamAxis::V),
        n.weighted_points().unwrap().clone(),
        n.weights().unwrap().clone(),
    )
    .unwrap()
}

/// The ball about `(31.7, -84.3, 12.9)` of radius 7.3: a piece of its octant, the pole a side of it.
fn piece_of_a_ball() -> (NurbsSurface<3>, Point3, f64) {
    let (o, r) = ([31.7, -84.3, 12.9], 7.3);
    let k = || KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let c = core::f64::consts::FRAC_1_SQRT_2;
    let (mut p, mut w) = (Vec::new(), Vec::new());
    for ([x, y], wu) in [([1.0, 0.0], 1.0), ([1.0, 1.0], c), ([0.0, 1.0], 1.0)] {
        for ([out, up], wv) in [([0.0, 1.0], 1.0), ([1.0, 1.0], c), ([1.0, 0.0], 1.0)] {
            p.push([o[0] + r * x * out, o[1] + r * y * out, o[2] + r * up]);
            w.push(wu * wv);
        }
    }
    let (p, w) = (Net::new(3, 3, p).unwrap(), Net::new(3, 3, w).unwrap());
    let octant = NurbsSurface::new(k(), k(), p, Some(w)).unwrap();
    let uv = Extent2d::from_bounds(0.2, 0.0, 0.7, 0.8).unwrap();
    (
        octant.restrict(&uv).unwrap(),
        Point3::new(o[0], o[1], o[2]),
        r,
    )
}

/// The sheet of row `PF7215` whose side `v = 0` is an edge under `1e-16` long, the numerators the rounded
/// products of 0.1 with the weights 1 and 1.5: its own normal at that side's first corner is z, about
/// one point it would be x.
fn sheet_with_a_short_edge() -> NurbsSurface<3> {
    let k = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let h = vec![
        [0.1, 0.0, 0.0],
        [0.1, 1.0, 0.0],
        [1.5 * 0.1, 0.0, 0.0],
        [0.1, 0.0, 1.0],
    ];
    let w = Net::new(2, 2, vec![1.0, 1.0, 1.5, 1.0]).unwrap();
    NurbsSurface::from_homogeneous(k(), k(), Net::new(2, 2, h).unwrap(), w).unwrap()
}

/// The offset of all of `n` by 0.25, nothing fitted.
fn implicit(n: &NurbsSurface<3>) -> Result<Offset, ProceduralError> {
    let base = Surface::Nurbs(Arc::new(n.clone()));
    Offset::implicit(base, Length::from_mm(0.25), n.domain())
}

/// Row `PF7215`: a net says which of its sides is a point, and a record keeps the word, again and
/// again, so the offset of a ball's piece stands over the pole after a save. The numbers alone do not
/// say it: without the word the offset is refused by name.
#[test]
fn a_side_that_is_a_point_is_saved_as_one() {
    let (piece, c, r) = piece_of_a_ball();
    let at = piece.side_origins()[2].point().unwrap();
    assert_eq!(at, [31.7, -84.3, 12.9 + 7.3]);
    let mut n = piece.clone();
    for _ in 0..3 {
        let bytes = bin(&n);
        n = from_bin(&bytes).unwrap();
        assert_eq!((&n, bin(&n)), (&piece, bytes));
        assert_eq!(n.side_origins(), piece.side_origins());
        let text = txt(&n);
        let t = from_txt::<NurbsSurface<3>>(&text).unwrap();
        assert_eq!(t.side_origins(), piece.side_origins());
        let o = implicit(&n).unwrap();
        assert_eq!(o.rests_on(), None);
        let o = Procedural::new(o).unwrap();
        for u in [0.2, 0.45, 0.7] {
            let p = o.point(Point2::new(u, 0.0));
            assert!(
                ((p.distance(c) - r).abs() - 0.25).abs() < 1e-9,
                "{u}: {p:?}"
            );
        }
    }
    let plain = numbers(&piece);
    let got = from_bin::<NurbsSurface<3>>(&bin(&plain)).unwrap();
    assert_eq!(got.side_origins(), &[SideOrigin::Unstated; 4]);
    assert!(matches!(
        implicit(&got),
        Err(ProceduralError::PoleUnstated {
            side: Boundary::VMin
        })
    ));
}

/// Row `PF7215`: a record's word that a side is a point is dropped where the numbers contradict it, the
/// net kept to the bit, and nothing is guessed in its place: another point, a point that is not finite, a
/// side that is none.
#[test]
fn a_false_word_of_a_point_is_dropped() {
    let (piece, _, _) = piece_of_a_ball();
    let a = piece.side_origins()[2].point().unwrap();
    let plain = numbers(&piece);
    let up = [a[0], a[1], a[2].next_up()];
    let none = &[SideOrigin::Unstated; 4];
    for points in [
        [None, None, Some(up), None],
        [None, None, Some([f64::INFINITY; 3]), None],
        [None, None, None, Some(a)],
        [Some(a), None, None, None],
    ] {
        let n = plain.clone().with_stated_points(points);
        assert_eq!((&n, n.side_origins()), (&plain, none), "{points:?}");
    }
    let n = plain
        .clone()
        .with_stated_points([Some(a), None, Some(a), None]);
    assert_eq!((&n, n.side_origins()), (&piece, piece.side_origins()));
    // and through the record's own text
    let text = txt(&piece);
    let line = text.lines().find(|l| l.contains("pole_points")).unwrap();
    let z = format!("{:?}", a[2]);
    assert!(line.contains(&z), "{line}");
    let other = text.replace(line, &line.replace(&z, &format!("{:?}", up[2])));
    let n = from_txt::<NurbsSurface<3>>(&other).unwrap();
    assert_eq!((&n, n.side_origins()), (&plain, none));
    assert!(matches!(
        implicit(&n),
        Err(ProceduralError::PoleUnstated { .. })
    ));
}

/// Row `PF7215`: a net saved before format 36 opens with every number as it was, its side that is a point
/// to rounding marked as read by the older rule, saved again as that, twice, and after a cut: never a
/// stated point. So for a ball's piece, whose side is a point, and for a sheet whose side is a very short
/// edge. The same numbers in a record of format 36 that says nothing are not guessed at.
#[test]
fn a_net_of_an_older_format_stays_an_estimate() {
    let (ball, c, r) = piece_of_a_ball();
    let older = [
        SideOrigin::Unstated,
        SideOrigin::Unstated,
        SideOrigin::Older,
        SideOrigin::Unstated,
    ];
    for n in [numbers(&ball), sheet_with_a_short_edge()] {
        assert_eq!(read_as(36, &n).side_origins(), &[SideOrigin::Unstated; 4]);
        for version in [1, 19, 35] {
            let mut got = read_as(version, &n);
            for _ in 0..3 {
                assert_eq!((&got, got.side_origins()), (&n, &older), "{version}");
                assert!(got.pole_factors().is_empty(), "no proof of a pole");
                let o = implicit(&got).unwrap();
                assert_eq!(o.rests_on(), Some(Owed::LegacyPole));
                got = from_bin(&bin(&got)).unwrap();
            }
            let d = got.domain();
            let at = d.x_min() + 0.4 * (d.x_max() - d.x_min());
            let part = Extent2d::from_bounds(d.x_min(), d.y_min(), at, d.y_max()).unwrap();
            let cut = got.restrict(&part).unwrap();
            let by_line = n.split_rounded(ParamAxis::U, at).unwrap().0;
            assert_eq!(cut, by_line, "no pole is written");
            let again = from_bin::<NurbsSurface<3>>(&bin(&cut)).unwrap();
            assert_eq!(again.side_origins(), &older);
        }
    }
    let o = Procedural::new(implicit(&read_as(35, &numbers(&ball))).unwrap()).unwrap();
    let p = o.point(Point2::new(0.45, 0.0));
    assert!(((p.distance(c) - r).abs() - 0.25).abs() < 1e-9, "{p:?}");
}

/// Rows `PF7215`, `PF8721`: a net with a side of one point, cut, given a knot or raised along that side
/// or across it, twice too, is saved and read back, every bit. The side is of equal points (an octant of
/// a ball off the origin), or of proportional homogeneous points alone.
#[test]
fn an_edited_net_with_a_pole_is_saved() {
    use ParamAxis::{U, V};
    let k = |d: usize| KnotVector::new(d, [vec![0.0; d + 1], vec![1.0; d + 1]].concat()).unwrap();
    let r = core::f64::consts::FRAC_1_SQRT_2;
    let circle = [([1.0, 0.0], 1.0), ([1.0, 1.0], r), ([0.0, 1.0], 1.0)];
    let (mut p, mut w) = (Vec::new(), Vec::new());
    for ([x, y], wu) in circle {
        for ([out, up], wv) in circle {
            p.push([10.1 + 2.3 * x * out, 3.3 + 2.3 * y * out, 0.7 + 2.3 * up]);
            w.push(wu * wv);
        }
    }
    let (p, w) = (Net::new(3, 3, p).unwrap(), Net::new(3, 3, w).unwrap());
    let octant = NurbsSurface::new(k(2), k(2), p, Some(w)).unwrap();
    let x = 1.875 + f64::EPSILON;
    let h = vec![
        [0.0, 0.0, x],
        [0.0, 3.0, 2.0 * x],
        [0.0, 0.0, 2.0 * x],
        [3.0, 3.0, 2.0 * x],
    ];
    let (h, w) = (
        Net::new(2, 2, h).unwrap(),
        Net::new(2, 2, vec![1.5, 3.0, 3.0, 3.0]).unwrap(),
    );
    let proportional = NurbsSurface::from_homogeneous(k(1), k(1), h, w).unwrap();
    for s in [octant, proportional] {
        for axis in [U, V] {
            let (low, high) = s.split(axis, 0.3).unwrap();
            for n in [
                low.split(U, 0.17).unwrap().1,
                high.split(V, 0.7).unwrap().0,
                low,
                high,
                s.insert_knot(axis, 0.3, 1).unwrap(),
                s.elevate(axis, 1).unwrap(),
            ] {
                round_trip(&Surface::Nurbs(Arc::new(n)));
            }
        }
    }
}

/// Row `PF8721`: the halves of a cut are saved and read back, every bit, and with them the one
/// curve they share, where one of them cannot be written again with its pole: nets with a side `v =
/// 0` of one point, all weights 1.5, their homogeneous points at the height `X = 1.875 + e`, `e =
/// 2^-52`, whose quotient times 1.5 is `X + e`: with an edge `u = 1` whose quotients alone are
/// equal, with `u = 1` one point too, and with one coordinate at `u = 1` under the range the kept
/// products are bounded in; and one of other weights whose pole is one point as cut at 3/4 and not as
/// cut at 1/2 first. At a scale of `2^40` a rounding of the height is `2.4e-4`. By both
/// cuts, either way up.
#[test]
fn the_halves_of_a_cut_beside_a_pole_are_saved_with_one_curve() {
    use ParamAxis::{U, V};
    let k = |d: usize| KnotVector::new(d, [vec![0.0; d + 1], vec![1.0; d + 1]].concat()).unwrap();
    let nets = |scale: f64| {
        let e = f64::EPSILON;
        let (x, y) = ((1.875 + e) * scale, (1.875 + 2.0 * e) * scale);
        let weighted = |du: usize, dv: usize, h: Vec<[f64; 3]>, ws: Vec<f64>| {
            let ws = Net::new(du + 1, dv + 1, ws).unwrap();
            let h = Net::new(du + 1, dv + 1, h).unwrap();
            NurbsSurface::from_homogeneous(k(du), k(dv), h, ws).unwrap()
        };
        let net = |du, dv, h: Vec<_>| {
            let ws = vec![1.5; h.len()];
            weighted(du, dv, h, ws)
        };
        let edge = |last: f64| {
            let rows = [
                [[0.0, 0.0, x], [1.5, 0.0, x], [0.0, 1.5, x]],
                [[0.0, 0.0, x], [1.5, 1.5, x], [0.0, 3.0, x]],
                [[0.0, 0.0, x], [0.0, 0.0, x], [0.0, 0.0, last]],
            ];
            net(2, 2, rows.concat())
        };
        let far = net(
            1,
            1,
            vec![
                [0.0, 0.0, x],
                [1.5, 0.0, x],
                [0.0, 0.0, x],
                [1e-285, 1.5, x],
            ],
        );
        let before = weighted(
            1,
            1,
            vec![
                [0.05, 0.0, 0.0],
                [1.5, 0.0, x],
                [0.1 * 1.75, 0.0, 0.0],
                [0.0, 1.5, x],
            ],
            vec![0.5, 1.5, 1.75, 1.5],
        );
        [
            ("edge", edge(y)),
            ("point", edge(x)),
            ("range", far),
            ("cut before", before),
        ]
    };
    let bits = |s: &NurbsSurface<3>, axis: ParamAxis, last: bool| {
        let Surface::Nurbs(s) =
            from_bin::<Surface>(&bin(&Surface::Nurbs(Arc::new(s.clone())))).unwrap()
        else {
            panic!("a net")
        };
        let (h, w) = (s.weighted_points().unwrap(), s.weights().unwrap());
        let (rows, cols) = (h.nrows(), h.ncols());
        let mut out = Vec::new();
        for i in 0..rows {
            for j in 0..cols {
                let (k, end) = match axis {
                    U => (i, rows - 1),
                    V => (j, cols - 1),
                };
                if k == if last { end } else { 0 } {
                    let [x, y, z] = *h.get(i, j).unwrap();
                    out.push([x, y, z, *w.get(i, j).unwrap()].map(f64::to_bits));
                }
            }
        }
        out
    };
    let whole = |a: f64, b: f64, axis: ParamAxis| match axis {
        U => Extent2d::from_bounds(a, 0.0, b, 1.0).unwrap(),
        V => Extent2d::from_bounds(0.0, a, 1.0, b).unwrap(),
    };
    for scale in [1.0, 1_099_511_627_776.0] {
        for (what, s) in nets(scale) {
            for (s, u) in [(s.clone(), U), (s.swapped(), V)] {
                for (how, (low, high)) in [
                    ("split", s.split(u, 0.5).unwrap()),
                    (
                        "direct",
                        (
                            s.restrict_direct(&whole(0.0, 0.5, u)).unwrap(),
                            s.restrict_direct(&whole(0.5, 1.0, u)).unwrap(),
                        ),
                    ),
                ] {
                    for n in [&low, &high] {
                        round_trip(&Surface::Nurbs(Arc::new(n.clone())));
                    }
                    let (l, h) = (bits(&low, u, true), bits(&high, u, false));
                    assert_eq!(l, h, "{what}, {scale}, {u:?}, {how}");
                }
                // and cut again beyond that line, on either side, or the other way: each piece on its own
                for (v, [start, t, end]) in [
                    ([0.0, 0.5], [0.0, 0.5, 1.0]),
                    ([0.5, 1.0], [0.0, 0.5, 1.0]),
                    ([0.0, 1.0], [0.0, 0.5, 0.75]),
                    ([0.0, 1.0], [0.5, 0.75, 1.0]),
                ] {
                    let window = |a: f64, b: f64| match u {
                        U => Extent2d::from_bounds(a, v[0], b, v[1]).unwrap(),
                        V => Extent2d::from_bounds(v[0], a, v[1], b).unwrap(),
                    };
                    let (a, b) = (window(start, t), window(t, end));
                    for (how, low, high) in [
                        ("restrict", s.restrict(&a), s.restrict(&b)),
                        ("direct", s.restrict_direct(&a), s.restrict_direct(&b)),
                    ] {
                        let (low, high) = (low.unwrap(), high.unwrap());
                        for n in [&low, &high] {
                            round_trip(&Surface::Nurbs(Arc::new(n.clone())));
                        }
                        let (l, h) = (bits(&low, u, true), bits(&high, u, false));
                        assert_eq!(
                            l, h,
                            "{what}, {scale}, {u:?}, {start}, {t}, {end}, {v:?}, {how}"
                        );
                    }
                }
            }
        }
    }
}

/// A curve scaled by 1.25, its points and its homogeneous points each as stored: neither gives the other
/// back, so it is not written. With its points made the quotients it is the same curve, and is.
#[test]
fn a_curve_whose_points_rounded_apart_is_not_written() {
    let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let c = NurbsCurve::new(knots, vec![[0.9, 0.1], [1.1, 0.7]], Some(vec![0.3, 0.7])).unwrap();
    round_trip(&c);
    round_trip(&c.scaled([-2.0, 0.5]).unwrap());
    let apart = c.scaled([1.25, 0.75]).unwrap();
    let cause = WriteCause::MixedRational { record: "nurbs" };
    assert_eq!(apart.put(&mut Writer::new()).unwrap_err().cause, cause);
    assert_eq!(apart.put(&mut TextWriter::new()).unwrap_err().cause, cause);
    assert_eq!(cause.name(), "mixed_rational");
    let whole = NurbsCurve::from_homogeneous(
        apart.knot_vector().clone(),
        apart.weighted_points().unwrap().to_vec(),
        apart.weights().unwrap().to_vec(),
    )
    .unwrap();
    round_trip(&whole);
}

#[test]
fn read_errors_stay_small() {
    assert!(size_of::<ReadError>() <= 32, "{}", size_of::<ReadError>());
}

// ---- refusals of degenerate analytic kinds and rational pcurves (TP-small-a) -------------

fn surface_refusal(v: &Surface, old: f64, new: f64) -> [SurfaceError; 2] {
    refused(v, old, new).map(|cause| {
        let ReadCause::Surface(e) = cause else {
            panic!("{cause:?}")
        };
        *e
    })
}

/// A cone of half-angle zero is a cylinder and one of `pi/2` or more is a plane: each has
/// its own kind, so a record that names one as a cone is refused, whatever the sign. A
/// half-angle a hair off zero is still a cone, and reads back to the bit.
#[test]
fn a_cone_that_is_a_cylinder_or_a_plane_is_refused() {
    let f = plain_frame();
    let cone = Surface::Cone(Cone::new(f, Length::from_mm(1.375), 0.4375, Sense::Forward).unwrap());
    for flat in [
        0.0,
        -0.0,
        core::f64::consts::FRAC_PI_2,
        -core::f64::consts::FRAC_PI_2,
        3.0,
    ] {
        for e in surface_refusal(&cone, 0.4375, flat) {
            assert!(
                matches!(e, SurfaceError::Degenerate { value, .. } if value.to_bits() == flat.to_bits()),
                "{flat}: {e:?}"
            );
        }
    }
    for hair in [1e-13, -1e-13] {
        let c = Surface::Cone(Cone::new(f, Length::from_mm(1.375), hair, Sense::Forward).unwrap());
        round_trip(&c);
    }
}

/// A torus whose tube is wider than its ring crosses itself: the record is refused with the
/// constructor's cause. A tube exactly as wide as the ring is a horn torus, which reads back.
#[test]
fn a_torus_that_crosses_itself_is_refused() {
    let t = Surface::Torus(
        Torus::new(
            plain_frame(),
            Length::from_mm(4.5),
            Length::from_mm(1.375),
            Sense::Forward,
        )
        .unwrap(),
    );
    round_trip(&t);
    round_trip(&Surface::Torus(
        Torus::horn(plain_frame(), Length::from_mm(4.5), Sense::Forward).unwrap(),
    ));
    for minor in [5.0, 1000.0] {
        for e in surface_refusal(&t, 1.375, minor) {
            assert!(
                matches!(e, SurfaceError::SelfIntersecting { .. }),
                "{minor}: {e:?}"
            );
        }
    }
}

/// A rational curve in the plane (a pcurve): a weight that is zero or negative is refused
/// with its index, and a coordinate that is not finite is refused as such, in both encodings.
#[test]
fn a_rational_plane_curve_refuses_a_bad_weight_or_coordinate() {
    let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let c =
        NurbsCurve::<2>::new(knots, vec![[0.0, 0.0], [1.5, 2.5]], Some(vec![2.0, 0.625])).unwrap();
    round_trip(&c);
    for new in [0.0, -0.625] {
        for cause in refused(&c, 0.625, new) {
            let ReadCause::Curve(e) = cause else {
                panic!("{cause:?}")
            };
            assert_eq!(
                *e,
                CurveError::Nurbs(NurbsError::Weight {
                    index: 1,
                    weight: new
                })
            );
        }
    }
    let b = from_bin::<NurbsCurve<2>>(&swap_f64(&bin(&c), 1.5, f64::NAN)).unwrap_err();
    assert_eq!(b.cause, ReadCause::NonFinite);
    let t = from_txt::<NurbsCurve<2>>(&swap_word(&txt(&c), "1.5", "NaN")).unwrap_err();
    assert_eq!(t.cause, ReadCause::NonFinite);
}

// ---- a net's canal (format 19, row PF4452) ---------------------------------------------

/// The circle of radius `r` about `c` in the plane, rational quadratic on nine points.
fn circle(c: [f64; 2], r: f64) -> NurbsCurve<2> {
    let s = core::f64::consts::FRAC_1_SQRT_2;
    let unit = [
        [1.0, 0.0],
        [1.0, 1.0],
        [0.0, 1.0],
        [-1.0, 1.0],
        [-1.0, 0.0],
        [-1.0, -1.0],
        [0.0, -1.0],
        [1.0, -1.0],
        [1.0, 0.0],
    ];
    let knots = vec![
        0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
    ];
    NurbsCurve::new(
        KnotVector::new(2, knots).unwrap(),
        unit.iter()
            .map(|p| [c[0] + r * p[0], c[1] + r * p[1]])
            .collect(),
        Some(vec![1.0, s, 1.0, s, 1.0, s, 1.0, s, 1.0]),
    )
    .unwrap()
}

/// A torus net of tube 3 about the circle of radius 10, proved on its canal about that
/// circle.
fn canal_net() -> NurbsSurface<3> {
    let net =
        NurbsSurface::swung(&circle([10.0, 0.0], 3.0), &circle([0.0, 0.0], 1.0), 1.0).unwrap();
    let c = circle([0.0, 0.0], 10.0);
    let spine = NurbsCurve::new(
        c.knot_vector().clone(),
        c.points().iter().map(|p| [p[0], p[1], 0.0]).collect(),
        c.weights().map(<[f64]>::to_vec),
    )
    .unwrap();
    let map = scx_nurbs_surface::SpineMap {
        a: 0.0,
        b: 1.0,
        along_v: true,
    };
    net.with_proved_canal(spine, map, 3.0).unwrap()
}

#[test]
fn a_nets_canal_survives_its_record_proved_again_on_read() {
    let net = canal_net();
    let want = net.canal().unwrap().clone();
    round_trip(&net);
    for back in [
        from_bin::<NurbsSurface<3>>(&bin(&net)).unwrap(),
        from_txt::<NurbsSurface<3>>(&txt(&net)).unwrap(),
    ] {
        assert_eq!(back.canal(), Some(&want));
    }
    assert!(txt(&net).contains("canal"));
    // a net without a canal writes none
    let plain =
        NurbsSurface::swung(&circle([10.0, 0.0], 3.0), &circle([0.0, 0.0], 1.0), 1.0).unwrap();
    assert!(!txt(&plain).contains("canal"));
    assert!(
        from_bin::<NurbsSurface<3>>(&bin(&plain))
            .unwrap()
            .canal()
            .is_none()
    );
}

/// `t`, a net's text, with the radius of its canal written as `radius`: the last word before the
/// net's own form (the spine's stands before it).
fn with_canal_radius(t: &str, radius: &str) -> String {
    let heads = ["polynomial", "points", "homogeneous"];
    let head = heads.iter().filter_map(|h| t.rfind(h)).max().unwrap();
    let words = t[..head].trim_end();
    let last = words.rfind(char::is_whitespace).unwrap() + 1;
    assert_eq!(&words[last..], "3");
    format!("{}{radius}{}", &t[..last], &t[words.len()..])
}

/// The proof is paid from the reader's budget and ended by its stop. The read ends with it then: the
/// net isn't handed on without its canal, as one that is off it would be.
#[test]
fn a_nets_canal_is_proved_again_within_the_readers_budget() {
    let net = canal_net();
    let bytes = bin(&net);
    let read = |limit: u64, stop: &Stop| {
        let mut r = Reader::new(&bytes).within(Budget::new(limit), stop);
        let back = NurbsSurface::<3>::take(&mut r);
        (back, r.work().0.used())
    };
    let (go, set) = (Stop::new(), Stop::new());
    set.set();
    let (back, used) = read(u64::MAX, &go);
    assert_eq!(back.unwrap().canal(), net.canal());
    assert!(used > 0);
    assert_eq!(read(used, &go).0.unwrap().canal(), net.canal());
    let e = read(used - 1, &go).0.unwrap_err();
    assert_eq!(e.kind(), ErrorKind::Exhausted, "{e:?}");
    let e = read(u64::MAX, &set).0.unwrap_err();
    assert_eq!(e.kind(), ErrorKind::Cancelled, "{e:?}");

    // a claim refused before its proof starts is dropped, and a stop or a spent budget ends that
    // read too: a spine that is not clamped, and a radius of zero
    let text = txt(&net);
    let claim = text.find("canal").unwrap();
    let word = |from: usize| {
        let at = from + text[from..].find(|c: char| !c.is_whitespace()).unwrap();
        at..at + text[at..].find(char::is_whitespace).unwrap()
    };
    // the first knot is the word after the count of twelve
    let mut count = word(claim);
    while &text[count.clone()] != "12" {
        count = word(count.end);
    }
    let knot = word(count.end);
    assert_eq!(&text[knot.clone()], "0");
    let loose = format!("{}-1{}", &text[..knot.start], &text[knot.end..]);
    let flat = with_canal_radius(&text, "0");
    for text in [loose, flat] {
        let read = |limit: u64, stop: &Stop| {
            let mut r = TextReader::new(&text).within(Budget::new(limit), stop);
            NurbsSurface::<3>::take(&mut r)
        };
        let back = read(u64::MAX, &go).unwrap();
        assert!(back.canal().is_none() && back == net, "{text}");
        let e = read(u64::MAX, &set).unwrap_err();
        assert_eq!(e.kind(), ErrorKind::Cancelled, "{e:?}");
        let e = read(0, &go).unwrap_err();
        assert_eq!(e.kind(), ErrorKind::Exhausted, "{e:?}");
    }
}

#[test]
fn a_canal_the_net_is_off_is_dropped_on_read_and_the_net_kept() {
    let net = canal_net();
    let t = txt(&net);
    let bad = with_canal_radius(&t, "3.5");
    assert_ne!(bad, t);
    let back = from_txt::<NurbsSurface<3>>(&bad).unwrap();
    assert!(back.canal().is_none());
    assert_eq!(back, net);
}

/// Row `PF7215`: a cut that rounds the estimated side of an older record's net onto one point leaves it an
/// estimate through a save too: both halves of a cut either way, the side at any of the four places.
#[test]
fn the_halves_of_an_older_net_are_saved_as_estimates() {
    use ParamAxis::{U, V};
    let k = |d: usize| KnotVector::new(d, [vec![0.0; d + 1], vec![1.0; d + 1]].concat()).unwrap();
    let points = vec![
        [1.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0_f64.next_up(), 0.0, 0.0],
        [2.0, 0.0, 0.0],
        [2.0, 1.0, 0.0],
        [1.0, 1.0, 0.0],
    ];
    let net = NurbsSurface::new(k(1), k(2), Net::new(2, 3, points).unwrap(), None).unwrap();
    let mut shown = 0;
    for (at, side) in Boundary::ALL.into_iter().enumerate() {
        let s = read_as(35, &net.unturned(side));
        for axis in [U, V] {
            let (lo, hi) = s.knot_vector(axis).ends();
            let halves = |s: &NurbsSurface<3>| {
                let (rounded, kept) = (
                    s.split_rounded(axis, 0.5 * (lo + hi)).unwrap(),
                    s.split(axis, 0.5 * (lo + hi)).unwrap(),
                );
                [rounded.0, rounded.1, kept.0, kept.1]
            };
            for (i, half) in halves(&s).into_iter().enumerate() {
                let end = [Boundary::UMin, Boundary::VMin].contains(&side);
                let has = side.along() == axis || (i % 2 == 0) == end;
                let mut want = [SideOrigin::Unstated; 4];
                if has {
                    want[at] = SideOrigin::Older;
                }
                let mut half = half;
                for _ in 0..3 {
                    assert_eq!(half.side_origins(), &want, "{side:?}, {axis:?}, {i}");
                    assert!(half.pole_factors().is_empty(), "{side:?}, {axis:?}, {i}");
                    half = from_bin(&bin(&half)).unwrap();
                }
            }
            // the same cut of the same numbers with nothing known of them
            shown += halves(&numbers_of(&s))
                .iter()
                .map(|h| h.pole_factors().len())
                .sum::<usize>();
        }
    }
    assert!(shown > 0, "a half's own numbers are one point");
}

/// [`numbers`] of a polynomial net.
fn numbers_of(n: &NurbsSurface<3>) -> NurbsSurface<3> {
    let knots = |a| n.knot_vector(a).clone();
    let points = n.points().clone();
    NurbsSurface::new(knots(ParamAxis::U), knots(ParamAxis::V), points, None).unwrap()
}
