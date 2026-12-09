// Written for solidcorex. Apache-2.0.
//! The drafted wall's record (row `PF1498`): a tapered extrusion's wall over a line, a
//! circle, an ellipse and a rational NURBS arc reads back as the same procedural surface,
//! to the bit, in binary and in text, and so do its reversals in either direction and the
//! wall a rigid motion has placed. Records the writer never makes (a direction not unit to
//! the bit, the identity stated as a placement, a reversal an earlier choice reaches) are
//! refused as not canonical.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::panic,
    clippy::unwrap_used
)]

use core::f64::consts::FRAC_1_SQRT_2;
use std::sync::Arc;

use scx_curve::{Circle, Curve, Ellipse, Line};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::ParamAxis;
use scx_record::{
    ReadCause, ReadError, Reader, Record, Source, TextReader, TextWriter, WriteCause, Writer,
};
use scx_surface::{DraftWall, Procedural, Surface};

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

fn ext(a: f64, b: f64) -> Extent1d {
    Extent1d::new(a, b).unwrap()
}

/// A coarse resolution: each record is read back by fitting the wall's net again, and a
/// coarse aim keeps the nets (and the test) small.
fn res() -> Resolution {
    Resolution::new(Length::from_mm(0.2)).unwrap()
}

/// `g` over `range` raised along `up` over `0..h`, leaning `slope` to its left.
fn wall(g: Curve, range: (f64, f64), up: Vec3, slope: f64, h: f64) -> Surface {
    let w = DraftWall::new(
        &g,
        ext(range.0, range.1),
        up,
        slope,
        ext(0.0, h),
        res().approx(),
    )
    .unwrap();
    Surface::Procedural(Arc::new(Procedural::new(w).unwrap()))
}

/// The quarter circle of radius `r` from `(r, 0)` to `(0, r)` as a rational quadratic.
fn nurbs_quarter(r: f64) -> Curve {
    let k = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let pts = vec![[r, 0.0, 0.0], [r, r, 0.0], [0.0, r, 0.0]];
    let w = vec![1.0, FRAC_1_SQRT_2, 1.0];
    Curve::Nurbs(Arc::new(NurbsCurve::new(k, pts, Some(w)).unwrap()))
}

fn surfaces() -> Vec<(&'static str, Surface)> {
    let frame = Frame::new(
        Point3::new(12.5, -3.25, 4.0),
        Vec3::Z,
        Vec3::new(0.6, 0.8, 0.0),
    )
    .unwrap();
    let line = Line::new(Point3::new(1.0, 2.0, 0.0), Vec3::new(3.0, -1.0, 0.0)).unwrap();
    let circle = Circle::new(frame, Length::from_mm(7.5), Sense::Forward).unwrap();
    let ellipse = Ellipse::new(
        Frame::WORLD,
        Length::from_mm(9.0),
        Length::from_mm(4.0),
        Sense::Forward,
    )
    .unwrap();
    vec![
        (
            "line",
            wall(Curve::Line(line), (0.0, 1.5), Vec3::Z, 0.1, 6.0),
        ),
        (
            "circle quarter, leaning out",
            wall(
                Curve::Circle(circle),
                (0.0, core::f64::consts::FRAC_PI_2),
                Vec3::Z,
                -0.2,
                3.0,
            ),
        ),
        (
            "ellipse whole turn",
            wall(
                Curve::Ellipse(ellipse),
                (0.0, core::f64::consts::TAU),
                Vec3::Z,
                0.05,
                5.0,
            ),
        ),
        (
            "rational quarter",
            wall(nurbs_quarter(10.0), (0.0, 1.0), Vec3::Z, 0.15, 4.0),
        ),
    ]
}

fn procedural(s: &Surface) -> &Procedural {
    let Surface::Procedural(p) = s else {
        panic!("not procedural")
    };
    p
}

fn reversed(s: &Surface, axis: ParamAxis) -> Surface {
    Surface::Procedural(Arc::new(procedural(s).reversed(axis).0))
}

fn placed(s: &Surface, a: &Affine) -> Surface {
    Surface::Procedural(Arc::new(procedural(s).transformed(a).unwrap().0))
}

fn reads_back(name: &str, s: &Surface) {
    let b = bin(s);
    let back: Surface = from_bin(&b).unwrap();
    assert_eq!(&back, s, "{name}");
    assert_eq!(bin(&back), b, "{name}");
    let t = txt(s);
    let back: Surface = from_txt(&t).unwrap();
    assert_eq!(&back, s, "{name} (text)");
    assert_eq!(txt(&back), t, "{name} (text)");
}

/// Each wall, and each reversal of it, reads back to the bit and writes the same record
/// again.
#[test]
fn a_drafted_wall_reads_back_to_the_bit() {
    for (name, s) in surfaces() {
        let u = reversed(&s, ParamAxis::U);
        let v = reversed(&s, ParamAxis::V);
        let uv = reversed(&u, ParamAxis::V);
        for (how, s) in [("as made", s), ("u", u), ("v", v), ("both", uv)] {
            reads_back(&format!("{name} {how}"), &s);
        }
    }
}

/// A wall a rigid motion has placed (a moved or patterned body's face) reads back to the
/// bit: its net is the unplaced net mapped once, which the reader maps again.
#[test]
fn a_placed_drafted_wall_reads_back_to_the_bit() {
    let turn =
        Affine::rotation(Point3::new(1.0, -2.0, 0.5), Vec3::new(0.3, 0.4, 1.0), 0.7).unwrap();
    let mirror = Affine::reflection(Point3::new(0.0, 5.0, 0.0), Vec3::new(0.0, 1.0, 0.2)).unwrap();
    for (name, s) in surfaces() {
        for (how, a) in [("turned", &turn), ("mirrored", &mirror)] {
            let p = placed(&s, a);
            reads_back(&format!("{name} {how}"), &p);
            reads_back(&format!("{name} {how}, u"), &reversed(&p, ParamAxis::U));
        }
    }
}

/// A wall placed twice keeps the net mapped twice; where that differs from the net mapped
/// once by the composite, the face has no record (nothing is written that would not read
/// back to the bit); where it does not, it reads back.
#[test]
fn a_wall_placed_twice_reads_back_or_has_no_record() {
    let a = Affine::rotation(Point3::ORIGIN, Vec3::new(0.0, 1.0, 1.0), 0.3).unwrap();
    let b = Affine::translation(Vec3::new(0.1, 0.7, -3.3));
    for (name, s) in surfaces() {
        let p = placed(&placed(&s, &a), &b);
        match p.put(&mut Writer::new()) {
            Ok(()) => reads_back(name, &p),
            Err(e) => assert!(
                matches!(
                    e.cause,
                    WriteCause::NoRecord {
                        record: "draft_wall"
                    }
                ),
                "{name}: {e:?}"
            ),
        }
    }
}

/// The text record with one field changed, `from` to `to` (each once in the record).
fn edited(text: &str, from: &str, to: &str) -> String {
    assert_eq!(text.matches(from).count(), 1, "{from} in {text}");
    text.replacen(from, to, 1)
}

fn not_canonical(text: &str) {
    let e = from_txt::<Surface>(text).unwrap_err();
    assert!(
        matches!(
            e.cause,
            ReadCause::NonCanonical {
                record: "draft_wall"
            }
        ),
        "{e:?}"
    );
}

/// The writer states no placement for an unplaced wall; a record that states the identity
/// is not the writer's.
#[test]
fn the_identity_stated_as_a_placement_is_not_canonical() {
    let t = txt(&surfaces()[0].1);
    let (head, tail) = t.rsplit_once("false").unwrap();
    not_canonical(&format!("{head}true 1 0 0 0 1 0 0 0 1 0 0 0{tail}"));
}

/// Every record that reads is the writer's: each wall's record with its reversals restated
/// either is refused as not canonical (an earlier choice of reversals reaches the face it
/// reads as) or reads as a face the writer writes as that same record.
#[test]
fn every_record_that_reads_is_the_writers() {
    let states = ["false false", "true false", "false true", "true true"];
    for (name, s) in surfaces() {
        let t = txt(&s);
        let made = states.iter().find(|f| t.contains(*f)).unwrap();
        for f in states.iter().filter(|f| *f != made) {
            let restated = edited(&t, made, f);
            match from_txt::<Surface>(&restated) {
                Ok(back) => assert_eq!(txt(&back), restated, "{name} {f}"),
                Err(e) => assert!(
                    matches!(
                        e.cause,
                        ReadCause::NonCanonical {
                            record: "draft_wall"
                        }
                    ),
                    "{name} {f}: {e:?}"
                ),
            }
        }
    }
}

/// A direction not unit to the bit is not the writer's.
#[test]
fn a_direction_not_unit_is_not_canonical() {
    let s = &surfaces()[0].1;
    let t = txt(s);
    not_canonical(&edited(&t, " 0 0 1 ", " 0 0 2 "));
}
