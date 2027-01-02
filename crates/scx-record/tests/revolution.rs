// Written for solidcorex. Apache-2.0.
//! The procedural surface of revolution's record (row `PF1086`): a spindle torus's outer arc
//! revolved (scx-make's exact revolution of the arc, a rational quadratic generator) and a
//! cubic B-spline profile read back as the same procedural surface, to the bit, in binary
//! and in text, and so do their reversals in either direction; so do a skew line's
//! hyperboloid, a tilted circle's whole turn and an ellipse half in a meridian, as a STEP file
//! revolves them on no quadric (row PF1509).

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::panic,
    clippy::unwrap_used
)]

use std::sync::Arc;

use scx_curve::{Circle, Curve, Ellipse, Line};
use scx_num::extent1d::Extent1d;
use scx_num::fmath::sin_cos;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::ParamAxis;
use scx_record::{ReadCause, ReadError, Reader, Record, Source, TextReader, TextWriter, Writer};
use scx_surface::{Procedural, ProceduralError, Revolution, Surface, SurfaceError};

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

fn revolved(generator: Curve, range: (f64, f64), origin: Point3, axis: Vec3) -> Surface {
    let range = Extent1d::new(range.0, range.1).unwrap();
    let r = Revolution::new(&generator, range, origin, axis).unwrap();
    Surface::Procedural(Arc::new(Procedural::new(r).unwrap()))
}

/// The outer arc of a spindle torus in the `xz` meridian plane, as scx-make's revolve
/// writes it: the circle of radius 1 about `(0.5, 0, 0)` from angle 0 to 120 degrees, where
/// it meets the axis, as rational quadratic pieces of at most a quarter turn.
fn spindle_arc() -> Curve {
    let (c, r) = ([0.5, 0.0], 1.0);
    let at = |a: f64, k: f64| {
        let (sin, cos) = sin_cos(a);
        [c[0] + k * r * cos, 0.0, c[1] + k * r * sin]
    };
    let step = (120.0_f64).to_radians() / 2.0;
    let w = sin_cos(0.5 * step).1;
    let pts = vec![
        at(0.0, 1.0),
        at(0.5 * step, 1.0 / w),
        at(step, 1.0),
        at(1.5 * step, 1.0 / w),
        at(2.0 * step, 1.0),
    ];
    let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0]).unwrap();
    let n = NurbsCurve::new(knots, pts, Some(vec![1.0, w, 1.0, w, 1.0])).unwrap();
    Curve::Nurbs(Arc::new(n))
}

/// A cubic B-spline profile, polynomial, about a tilted axis far from the origin.
fn cubic() -> Curve {
    let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 0.4, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let pts = vec![
        [1204.0, -2117.0, 600.0],
        [1204.6, -2117.2, 600.3],
        [1205.1, -2116.8, 600.2],
        [1205.4, -2117.1, 600.9],
        [1205.9, -2117.0, 601.4],
    ];
    Curve::Nurbs(Arc::new(NurbsCurve::new(knots, pts, None).unwrap()))
}

fn surfaces() -> Vec<(&'static str, Surface)> {
    let tilted = Vec3::new(1.0, 2.0, 3.0).normalized().unwrap().as_vec();
    vec![
        (
            "spindle arc",
            revolved(spindle_arc(), (0.0, 2.0), Point3::ORIGIN, Vec3::Z),
        ),
        (
            "skew line (a hyperboloid, as a STEP file revolves it)",
            revolved(
                Curve::Line(
                    Line::new(Point3::new(4.0, 0.0, 0.0), Vec3::new(0.0, 0.6, 1.0)).unwrap(),
                ),
                (0.0, 5.0),
                Point3::ORIGIN,
                Vec3::Z,
            ),
        ),
        (
            "tilted circle, whole turn",
            revolved(
                Curve::Circle(
                    Circle::new(
                        Frame::new(
                            Point3::new(6.0, 0.0, 1.0),
                            Vec3::new(0.3, 1.0, 0.0),
                            Vec3::X,
                        )
                        .unwrap(),
                        Length::from_mm(2.0),
                        Sense::Forward,
                    )
                    .unwrap(),
                ),
                (0.0, core::f64::consts::TAU),
                Point3::ORIGIN,
                Vec3::Z,
            ),
        ),
        (
            "ellipse half, in a meridian",
            revolved(
                Curve::Ellipse(
                    Ellipse::new(
                        Frame::new(Point3::new(7.0, 0.0, 0.0), Vec3::Y, Vec3::X).unwrap(),
                        Length::from_mm(3.0),
                        Length::from_mm(1.5),
                        Sense::Forward,
                    )
                    .unwrap(),
                ),
                (-core::f64::consts::FRAC_PI_2, core::f64::consts::FRAC_PI_2),
                Point3::ORIGIN,
                Vec3::Z,
            ),
        ),
        (
            "cubic",
            revolved(
                cubic(),
                (0.0, 1.0),
                Point3::new(1200.0, -2120.0, 598.0),
                tilted,
            ),
        ),
    ]
}

fn reversed(s: &Surface, axis: ParamAxis) -> Surface {
    let Surface::Procedural(p) = s else {
        panic!("not procedural")
    };
    Surface::Procedural(Arc::new(p.reversed(axis).0))
}

/// Each revolution, and each reversal of it, reads back to the bit and writes the same
/// record again.
#[test]
fn a_revolution_reads_back_to_the_bit() {
    for (name, s) in surfaces() {
        let u = reversed(&s, ParamAxis::U);
        let v = reversed(&s, ParamAxis::V);
        let uv = reversed(&u, ParamAxis::V);
        for (how, s) in [("as made", s), ("u", u), ("v", v), ("both", uv)] {
            let b = bin(&s);
            let back: Surface = from_bin(&b).unwrap();
            assert_eq!(back, s, "{name} {how}");
            assert_eq!(bin(&back), b, "{name} {how}");
            let t = txt(&s);
            let back: Surface = from_txt(&t).unwrap();
            assert_eq!(back, s, "{name} {how} (text)");
            assert_eq!(txt(&back), t, "{name} {how} (text)");
        }
    }
}

/// Every record that reads is the writer's: each revolution's record with its reversals
/// restated is refused as not canonical or reads as a face written as that same record.
#[test]
fn every_revolution_record_that_reads_is_the_writers() {
    let states = ["false false", "true false", "false true", "true true"];
    let mut refused = 0;
    for (name, s) in surfaces() {
        let t = txt(&s);
        let made = states.iter().find(|f| t.contains(*f)).unwrap();
        for f in states.iter().filter(|f| *f != made) {
            let restated = t.replacen(made, f, 1);
            match from_txt::<Surface>(&restated) {
                Ok(back) => assert_eq!(txt(&back), restated, "{name} {f}"),
                Err(e) => {
                    let want = ReadCause::NonCanonical {
                        record: "revolution",
                    };
                    assert_eq!(e.cause, want, "{name} {f}");
                    refused += 1;
                }
            }
        }
    }
    assert!(refused > 0);
}

/// A record is read to its end before its numbers are judged: cut off, it is `Truncated`,
/// whatever its range and its axis are. Whole, its axis is judged before its range.
#[test]
fn a_record_cut_off_is_truncated_whatever_its_numbers() {
    let (_, s) = surfaces().swap_remove(1);
    let b = bin(&s);
    // the record ends with the range, the axis's point and the axis
    let (range, axis) = (b.len() - 64, b.len() - 24);
    let mut turned = b.clone();
    turned[range..range + 8].copy_from_slice(&b[range + 8..range + 16]);
    turned[range + 8..range + 16].copy_from_slice(&b[range..range + 8]);
    let mut long = turned.clone();
    long[axis + 16..].copy_from_slice(&2.0_f64.to_le_bytes());
    for bad in [&turned, &long] {
        for n in range..b.len() {
            let e = from_bin::<Surface>(&bad[..n]).unwrap_err();
            assert_eq!(e.cause, ReadCause::Truncated, "{n}");
        }
    }
    let e = from_bin::<Surface>(&turned).unwrap_err();
    let want = SurfaceError::Procedural(ProceduralError::Range { min: 5.0, max: 0.0 });
    assert_eq!(e.cause, ReadCause::Surface(Box::new(want)));
    let e = from_bin::<Surface>(&long).unwrap_err();
    let want = ReadCause::NonCanonical {
        record: "revolution",
    };
    assert_eq!(e.cause, want);
}
