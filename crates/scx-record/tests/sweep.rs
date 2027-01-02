// Written for solidcorex. Apache-2.0.
//! The screw sweep's record (pin #23522, #23561): a thread's or coil's wall reads back as the
//! same procedural surface, to the bit, in binary and in text, for each generator kind, with
//! and without a radial law, and after the edits that build new sweeps (a reversal in either
//! direction, a similarity). A record whose definition does not build is refused with the
//! constructor's cause, and a record written before the sweep kind existed (format version 1)
//! still loads.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::panic,
    clippy::unwrap_used
)]

mod common;

use std::f64::consts::{FRAC_PI_2, TAU};
use std::sync::Arc;

use common::{body, dec, dec_text};
use scx_curve::{Circle, Curve, Line};
use scx_num::Length;
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::units::Resolution;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::ParamAxis;
use scx_record::{
    ReadCause, ReadError, Reader, Record, Source, TextReader, TextWriter, Writer, encode,
    write_text,
};
use scx_surface::{
    Definition, Motion, NetProof, Procedural, ProceduralError, RadialLaw, Screw, Surface,
    SurfaceError, Sweep,
};
use scx_testkit::bodies::Kind;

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

fn turn(t: f64) -> Extent1d {
    Extent1d::new(0.0, t).unwrap()
}

fn res() -> Resolution {
    Resolution::DEFAULT
}

fn law() -> RadialLaw {
    RadialLaw::new(Vec3::X, vec![0.0, 2.0, 5.0], vec![0.0, 0.4, -0.1]).unwrap()
}

/// A screw about `axis` through `origin`.
fn screw(origin: Point3, axis: Vec3, pitch: f64, turns: f64, law: Option<RadialLaw>) -> Screw {
    Screw::new(origin, axis, pitch, turn(turns * TAU), law, res()).unwrap()
}

fn surface(generator: &Curve, range: Extent1d, motion: Screw) -> Surface {
    let s = Sweep::new(generator, range, motion).unwrap();
    Surface::Procedural(Arc::new(Procedural::new(s).unwrap()))
}

/// A line along the axis at radius 5: a square thread's flank's edge.
fn line() -> (Curve, Extent1d) {
    let l = Line::new(Point3::new(5.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.5)).unwrap();
    (Curve::Line(l), Extent1d::new(0.0, 1.0).unwrap())
}

/// A half circle in a meridian plane: a round thread's crest.
fn circle() -> (Curve, Extent1d) {
    let f = Frame::new(Point3::new(5.5, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let c = Circle::new(f, Length::from_mm(0.5), Sense::Forward).unwrap();
    (
        Curve::Circle(c),
        Extent1d::new(0.0, 2.0 * FRAC_PI_2).unwrap(),
    )
}

/// A rational quadratic in a meridian plane.
fn nurbs() -> (Curve, Extent1d) {
    let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0]).unwrap();
    let pts = vec![
        [4.0, 0.0, 0.0],
        [4.6, 0.0, 0.3],
        [5.1, 0.0, 0.2],
        [5.4, 0.0, 0.9],
    ];
    let n = NurbsCurve::new(knots, pts, Some(vec![1.0, 0.8, 1.3, 1.0])).unwrap();
    let range = n.domain();
    (Curve::Nurbs(Arc::new(n)), range)
}

/// Every generator kind under assorted screws: right and left handed, with and without a
/// law, about a tilted axis far from the origin.
fn sweeps() -> Vec<(String, Surface)> {
    let mut out = Vec::new();
    let tilted = Vec3::new(1.0, 2.0, 3.0).normalized().unwrap().as_vec();
    let tilted_law =
        RadialLaw::new(Vec3::new(3.0, 0.0, -1.0), vec![-1.0, 4.0], vec![0.25, 0.0]).unwrap();
    for (name, (g, range)) in [("line", line()), ("circle", circle()), ("nurbs", nurbs())] {
        let screws = [
            ("plain", screw(Point3::ORIGIN, Vec3::Z, 2.0, 2.0, None)),
            ("left", screw(Point3::ORIGIN, Vec3::Z, -1.5, 1.25, None)),
            ("law", screw(Point3::ORIGIN, Vec3::Z, 2.0, 1.0, Some(law()))),
            (
                "tilted",
                screw(
                    Point3::new(1250.0, -2125.0, 600.0),
                    tilted,
                    3.0,
                    0.75,
                    Some(tilted_law.clone()),
                ),
            ),
        ];
        for (sname, s) in screws {
            out.push((format!("{name} {sname}"), surface(&g, range, s)));
        }
    }
    out
}

/// Both encodings give the surface back to the bit, and each record is its own fixed point.
fn round_trip(s: &Surface, what: &str) {
    let bytes = bin(s);
    let back: Surface = from_bin(&bytes).unwrap_or_else(|e| panic!("{what}: {e} {:?}", e.cause));
    assert_eq!(&back, s, "{what}: binary");
    assert_eq!(bin(&back), bytes, "{what}: binary fixed point");
    let text = txt(s);
    let back: Surface = from_txt(&text).unwrap_or_else(|e| panic!("{what}: {e}"));
    assert_eq!(&back, s, "{what}: text");
    assert_eq!(txt(&back), text, "{what}: text fixed point");
}

#[test]
fn every_screw_sweep_round_trips_to_the_bit() {
    for (what, s) in sweeps() {
        round_trip(&s, &what);
    }
}

#[test]
fn the_record_holds_the_definition_not_the_net() {
    for (what, s) in sweeps() {
        let text = txt(&s);
        assert!(text.starts_with("sweep"), "{what}: {text:.40}");
        let Surface::Procedural(p) = from_txt::<Surface>(&text).unwrap() else {
            panic!("{what}: not procedural");
        };
        let Definition::Sweep(sw) = p.definition() else {
            panic!("{what}: not a sweep");
        };
        assert!(matches!(sw.motion(), Motion::Screw(_)), "{what}");
    }
}

#[test]
fn edited_sweeps_round_trip_to_the_bit() {
    let a = Affine::rotation(Point3::new(1.0, 2.0, 3.0), Vec3::new(1.0, -1.0, 2.0), 0.7).unwrap();
    let scaled = Affine::uniform_scaling(Point3::new(-4.0, 0.5, 2.0), 2.5).unwrap() * a;
    let mirror = Affine::from_axes(
        Vec3::new(-1.0, 0.0, 0.0),
        Vec3::Y,
        Vec3::Z,
        Point3::new(3.0, 0.0, 0.0),
    );
    for (what, s) in sweeps() {
        let Surface::Procedural(p) = &s else {
            unreachable!()
        };
        for axis in [ParamAxis::U, ParamAxis::V] {
            let (r, _) = p.reversed(axis);
            round_trip(
                &Surface::Procedural(Arc::new(r)),
                &format!("{what} reversed {axis:?}"),
            );
        }
        for (name, m) in [("rotated", &a), ("scaled", &scaled), ("mirrored", &mirror)] {
            let (t, _) = p.transformed(m).unwrap();
            round_trip(&Surface::Procedural(Arc::new(t)), &format!("{what} {name}"));
        }
    }
}

/// The surface read is the screw's: a profile point carried by the closed form, a turn
/// about the axis and a rise of `pitch` per turn, is within the net's bound of the surface
/// at the same parameters.
#[test]
fn the_read_surface_is_the_closed_form_screw() {
    let (g, range) = line();
    let s = surface(&g, range, screw(Point3::ORIGIN, Vec3::Z, 2.0, 2.0, None));
    let Surface::Procedural(p) = from_bin::<Surface>(&bin(&s)).unwrap() else {
        unreachable!()
    };
    let Definition::Sweep(sw) = p.definition() else {
        unreachable!()
    };
    let Motion::Screw(sc) = sw.motion() else {
        unreachable!()
    };
    for i in 0..=16 {
        for j in 0..=4 {
            // The net's parameter `u`, and the definition's angle there.
            let u = 2.0 * TAU * f64::from(i) / 16.0;
            let t = sc.turn_at(u);
            let v = f64::from(j) / 4.0;
            let q = g.point(v);
            let (sn, cs) = (scx_num::fmath::sin(t), scx_num::fmath::cos(t));
            let want = Point3::new(
                q.x * cs - q.y * sn,
                q.x * sn + q.y * cs,
                q.z + 2.0 * t / TAU,
            );
            let got = p.point(Point2::new(u, v));
            let d = (got - want).length();
            assert!(d <= p.bound() + 1e-12 * 16.0, "({t}, {v}): {d}");
        }
    }
}

/// The text record of the plain line sweep, its stations' line swapped for `stations`.
fn with_stations(stations: &str) -> String {
    let (g, range) = line();
    let s = surface(&g, range, screw(Point3::ORIGIN, Vec3::Z, 2.0, 1.0, None));
    let text = txt(&s);
    let (head, _) = text.trim_end().rsplit_once('\n').unwrap();
    format!("{head}\n{stations}\n")
}

#[test]
fn a_definition_that_does_not_build_is_refused() {
    // The record as written reads.
    let (g, range) = line();
    let s = surface(&g, range, screw(Point3::ORIGIN, Vec3::Z, 2.0, 1.0, None));
    let text = txt(&s);
    let stations = text.trim_end().rsplit_once('\n').unwrap().1.to_owned();
    assert!(from_txt::<Surface>(&with_stations(&stations)).is_ok());
    for (what, bad) in [
        ("one station", "1 0"),
        ("descending", "3 0 1 0.5"),
        ("a span past a quarter turn", "2 0 2"),
        ("a repeated station", "3 0 0.5 0.5"),
    ] {
        let e = from_txt::<Surface>(&with_stations(bad)).unwrap_err();
        assert!(
            matches!(e.cause, ReadCause::Surface(_)),
            "{what}: {:?}",
            e.cause
        );
        assert_eq!(e.kind(), ErrorKind::Refused, "{what}");
    }
}

/// Review 1218zz63's record: the line sweep on a screw whose law rises 0.001 over
/// `[0.125, 0.126]`, its stations `0.125.next_down()` and 0.126 leaving out the break at
/// 0.125. It read back with the endpoint's radius 5, where the law gives 5.001; it is
/// refused, naming the angle. The same record with the break stationed (`lo` one float
/// below it, or 0.12499999) reads, in text and binary, with the endpoint at the law's radius.
#[test]
fn a_stored_screw_missing_a_law_break_is_refused() {
    let (g, range) = line();
    let law = RadialLaw::new(Vec3::X, vec![0.125, 0.126], vec![0.0, 0.001]).unwrap();
    let want = 5.0 + law.offset(0.126);
    assert!((want - 5.001).abs() <= 1e-12, "{want}");
    for lo in [0.125_f64.next_down(), 0.124_999_99] {
        let stationed = Screw::stationed(
            Point3::ORIGIN,
            scx_num::vector3d::UnitVec3::Z,
            2.0,
            Some(law.clone()),
            vec![lo, 0.125, 0.126],
        )
        .unwrap();
        let s = surface(&g, range, stationed);
        let text = txt(&s);
        let (head, last) = text.trim_end().rsplit_once('\n').unwrap();
        assert_eq!(last, format!("3 {lo:?} 0.125 0.126"), "{lo}");
        let missing = format!("{head}\n2 {lo:?} 0.126\n");
        let e = from_txt::<Surface>(&missing).unwrap_err();
        assert!(
            matches!(
                &e.cause,
                ReadCause::Surface(b) if **b == SurfaceError::Procedural(
                    ProceduralError::UnstationedBreak { angle: 0.125 }
                )
            ),
            "{lo}: {:?}",
            e.cause
        );
        assert_eq!(e.kind(), ErrorKind::Refused, "{lo}");
        for read in [
            from_txt::<Surface>(&text).unwrap(),
            from_bin::<Surface>(&bin(&s)).unwrap(),
        ] {
            let Surface::Procedural(p) = read else {
                unreachable!()
            };
            // `theta(t_i) = t_i`: the net's parameter at the last station is its angle
            let q = p.point(Point2::new(0.126, 0.0));
            let r = scx_num::fmath::hypot(q.x, q.y);
            assert!((r - want).abs() <= 1e-12, "{lo}: {r} against {want}");
        }
    }
}

#[test]
fn an_axis_the_reader_would_normalize_is_not_canonical() {
    let (g, range) = line();
    let s = surface(&g, range, screw(Point3::ORIGIN, Vec3::Z, 2.0, 1.0, None));
    let text = txt(&s);
    // The screw's line: `screw` then origin, axis, pitch and the law's flag.
    let line = text.lines().find(|l| l.starts_with("screw")).unwrap();
    let doubled = line.replacen(" 0 0 1 ", " 0 0 2 ", 1);
    assert_ne!(doubled, line, "{line}");
    let text = text.replacen(line, &doubled, 1);
    let e = from_txt::<Surface>(&text).unwrap_err();
    assert!(
        matches!(e.cause, ReadCause::NonCanonical { .. }),
        "{:?}",
        e.cause
    );
    // judged once the pitch is read: a record cut off before it is truncated
    let pitch = text.find(" 0 0 2 ").unwrap() + " 0 0 2".len();
    let e = from_txt::<Surface>(&text[..pitch]).unwrap_err();
    assert_eq!(e.cause, ReadCause::Truncated);
}

/// Every record that reads is the writer's: each sweep's record with its reversals restated is
/// refused as not canonical or reads as a face written as that same record. The screws are
/// stored without their net, the path with it.
#[test]
fn every_sweep_record_that_reads_is_the_writers() {
    let states = ["false false", "true false", "false true", "true true"];
    let mut refused = [0, 0];
    let mut all = sweeps();
    all.push(("path".to_owned(), cubic_sweep(0.18)));
    for (name, s) in all {
        let t = txt(&s);
        let made = states.iter().find(|f| t.contains(*f)).unwrap();
        for f in states.iter().filter(|f| *f != made) {
            let restated = t.replacen(made, f, 1);
            match from_txt::<Surface>(&restated) {
                Ok(back) => assert_eq!(txt(&back), restated, "{name} {f}"),
                Err(e) => {
                    let want = ReadCause::NonCanonical { record: "sweep" };
                    assert_eq!(e.cause, want, "{name} {f}");
                    refused[usize::from(name == "path")] += 1;
                }
            }
        }
    }
    assert!(refused.iter().all(|&n| n > 0), "{refused:?}");
}

/// A body record written before the sweep kind (format version 1) loads unchanged: versions 2
/// to 14 each add a tag and nothing else, and version 15 the removed list, which an earlier
/// record has none of.
#[test]
fn a_version_1_record_still_loads() {
    for kind in Kind::ALL {
        let b = body(kind, 1, 1);
        let bytes = encode(&b).unwrap();
        assert_eq!(&bytes[4..6], &scx_record::FORMAT_VERSION.to_le_bytes());
        let old = common::as_version(&bytes, 1);
        let back = dec(&old).unwrap_or_else(|e| panic!("{}: {e}", kind.name()));
        assert_eq!(encode(&back).unwrap(), bytes, "{}: binary", kind.name());
        let text = write_text(&b).unwrap();
        let old_text = common::as_version_text(&text, 1);
        assert_ne!(old_text, text);
        let back = dec_text(&old_text).unwrap_or_else(|e| panic!("{}: {e}", kind.name()));
        assert_eq!(write_text(&back).unwrap(), text, "{}: text", kind.name());
    }
}

/// A ring of radius 2 in the plane `z = 0` about the origin, over a whole turn.
fn ring_at_origin() -> (Curve, Extent1d) {
    let f = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let c = Circle::new(f, Length::from_mm(2.0), Sense::Forward).unwrap();
    (Curve::Circle(c), turn(TAU))
}

/// A path sweep (PF1461): the ring carried along a slanted line then a quarter arc, by
/// `carry`, twisted and scaled as given.
fn path_sweep(carry: scx_surface::Carry, twist: f64, end_scale: f64) -> Surface {
    use scx_num::vector3d::UnitVec3;
    use scx_surface::PathMotion;
    use scx_surface::frames::{Path, Piece};
    let d = Vec3::new(3.0, 0.0, 10.0);
    let end = Point3::new(0.0, 0.0, 0.0) + d;
    // the arc leaves `end` along `d`, turning about the y axis
    let axis = UnitVec3::checked(Vec3::new(0.0, 1.0, 0.0)).unwrap();
    let n = Vec3::new(10.0, 0.0, -3.0) * (5.0 / d.length());
    let pieces = [
        Piece::Line {
            from: Point3::new(0.0, 0.0, 0.0),
            to: end,
        },
        Piece::Arc {
            centre: end + n,
            axis,
            start: end,
            angle: FRAC_PI_2,
        },
    ];
    let path = Path::new(&pieces, res()).unwrap();
    let m = PathMotion::carried(path, carry, twist, end_scale, res()).unwrap();
    let (g, range) = ring_at_origin();
    let s = Sweep::new(&g, range, m).unwrap();
    Surface::Procedural(Arc::new(Procedural::new(s).unwrap()))
}

/// The carries a path sweep is tried with.
#[derive(Clone, Copy, Debug)]
enum Carried {
    Minimising,
    Parallel,
    Upright,
}

/// The path sweep carried by `carry`, as it is or reversed along `axis`, round trips to the
/// bit in text or binary. One test per carry, orientation and format (PF1615): each write
/// and read builds the net up to four times, so the eighteen run apart, in parallel.
fn path_sweep_round_trips(carry: Carried, axis: Option<ParamAxis>, text: bool) {
    use scx_num::vector3d::UnitVec3;
    use scx_surface::Carry;
    let s = match carry {
        Carried::Minimising => path_sweep(Carry::Minimising, 0.0, 1.0),
        Carried::Parallel => {
            let z = UnitVec3::checked(Vec3::Z).unwrap();
            path_sweep(Carry::Parallel { normal: z }, 0.0, 1.0)
        }
        Carried::Upright => {
            let y = UnitVec3::checked(Vec3::Y).unwrap();
            path_sweep(Carry::Upright { along: y }, 0.3, 1.5)
        }
    };
    let (s, what) = match axis {
        None => (s, format!("{carry:?}")),
        Some(axis) => {
            let Surface::Procedural(p) = &s else { panic!() };
            let r = Surface::Procedural(Arc::new(p.reversed(axis).0));
            (r, format!("{carry:?} reversed {axis:?}"))
        }
    };
    if text {
        txt_trip(&s, &what);
    } else {
        bin_trip(&s, &what);
    }
}

/// One text write and read: the record reads back to the surface and writes the same text.
fn txt_trip(s: &Surface, what: &str) {
    let text = txt(s);
    let back: Surface = from_txt(&text).unwrap_or_else(|e| panic!("{what}: {e}"));
    assert_eq!(&back, s, "{what}: text");
    assert_eq!(txt(&back), text, "{what}: text fixed point");
}

#[test]
fn a_minimising_path_sweep_round_trips_to_the_bit_in_binary() {
    path_sweep_round_trips(Carried::Minimising, None, false);
}

#[test]
fn a_minimising_path_sweep_round_trips_to_the_bit_in_text() {
    path_sweep_round_trips(Carried::Minimising, None, true);
}

#[test]
fn a_minimising_path_sweep_reversed_in_u_round_trips_to_the_bit_in_binary() {
    path_sweep_round_trips(Carried::Minimising, Some(ParamAxis::U), false);
}

#[test]
fn a_minimising_path_sweep_reversed_in_u_round_trips_to_the_bit_in_text() {
    path_sweep_round_trips(Carried::Minimising, Some(ParamAxis::U), true);
}

#[test]
fn a_minimising_path_sweep_reversed_in_v_round_trips_to_the_bit_in_binary() {
    path_sweep_round_trips(Carried::Minimising, Some(ParamAxis::V), false);
}

#[test]
fn a_minimising_path_sweep_reversed_in_v_round_trips_to_the_bit_in_text() {
    path_sweep_round_trips(Carried::Minimising, Some(ParamAxis::V), true);
}

#[test]
fn a_parallel_path_sweep_round_trips_to_the_bit_in_binary() {
    path_sweep_round_trips(Carried::Parallel, None, false);
}

#[test]
fn a_parallel_path_sweep_round_trips_to_the_bit_in_text() {
    path_sweep_round_trips(Carried::Parallel, None, true);
}

#[test]
fn a_parallel_path_sweep_reversed_in_u_round_trips_to_the_bit_in_binary() {
    path_sweep_round_trips(Carried::Parallel, Some(ParamAxis::U), false);
}

#[test]
fn a_parallel_path_sweep_reversed_in_u_round_trips_to_the_bit_in_text() {
    path_sweep_round_trips(Carried::Parallel, Some(ParamAxis::U), true);
}

#[test]
fn a_parallel_path_sweep_reversed_in_v_round_trips_to_the_bit_in_binary() {
    path_sweep_round_trips(Carried::Parallel, Some(ParamAxis::V), false);
}

#[test]
fn a_parallel_path_sweep_reversed_in_v_round_trips_to_the_bit_in_text() {
    path_sweep_round_trips(Carried::Parallel, Some(ParamAxis::V), true);
}

#[test]
fn an_upright_path_sweep_round_trips_to_the_bit_in_binary() {
    path_sweep_round_trips(Carried::Upright, None, false);
}

#[test]
fn an_upright_path_sweep_round_trips_to_the_bit_in_text() {
    path_sweep_round_trips(Carried::Upright, None, true);
}

#[test]
fn an_upright_path_sweep_reversed_in_u_round_trips_to_the_bit_in_binary() {
    path_sweep_round_trips(Carried::Upright, Some(ParamAxis::U), false);
}

#[test]
fn an_upright_path_sweep_reversed_in_u_round_trips_to_the_bit_in_text() {
    path_sweep_round_trips(Carried::Upright, Some(ParamAxis::U), true);
}

#[test]
fn an_upright_path_sweep_reversed_in_v_round_trips_to_the_bit_in_binary() {
    path_sweep_round_trips(Carried::Upright, Some(ParamAxis::V), false);
}

#[test]
fn an_upright_path_sweep_reversed_in_v_round_trips_to_the_bit_in_text() {
    path_sweep_round_trips(Carried::Upright, Some(ParamAxis::V), true);
}

/// `s` under the maps `maps` in turn, each one a transform of the surface the last gave.
fn placed(s: &Surface, maps: &[Affine]) -> Surface {
    let Surface::Procedural(p) = s else { panic!() };
    let mut p = (**p).clone();
    for a in maps {
        p = p.transformed(a).unwrap().0;
    }
    Surface::Procedural(Arc::new(p))
}

/// One binary write and read: the record reads back to the surface and writes the same bytes.
fn bin_trip(s: &Surface, what: &str) {
    let bytes = bin(s);
    let back: Surface = from_bin(&bytes).unwrap_or_else(|e| panic!("{what}: {e} {:?}", e.cause));
    assert_eq!(&back, s, "{what}: binary");
    assert_eq!(bin(&back), bytes, "{what}: binary fixed point");
}

/// A moved or patterned path sweep (PF1484) round-trips to the bit: three maps in turn (a
/// turn, a mirror and a shift) in both encodings, a map that is not a similarity, and the
/// patterned face reversed. Each write and read fits the unplaced sweep again (about as long
/// as the unplaced round trip above), so the maps are a few that reach each branch, not every
/// carry; the carry is the unplaced sweep's, whose round trip the test above covers.
#[test]
fn a_placed_path_sweep_round_trips_to_the_bit() {
    let base = path_sweep(scx_surface::Carry::Minimising, 0.0, 1.0);
    let shift = Affine::translation(Vec3::new(10.0, -3.0, 7.5));
    let turn = Affine::rotation(Point3::new(1.0, 2.0, 3.0), Vec3::new(1.0, 1.0, 0.2), 0.7).unwrap();
    let mirror = Affine::from_axes(
        Vec3::new(-1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Point3::new(4.0, 0.0, 0.0),
    );
    // not a similarity: a path sweep takes any map
    let squash = Affine::from_axes(
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 2.0, 0.0),
        Vec3::new(0.0, 0.5, 1.0),
        Point3::new(0.0, 0.0, 1.0),
    );
    let patterned = placed(&base, &[turn, mirror, shift]);
    round_trip(&patterned, "three maps");
    bin_trip(&placed(&base, &[squash]), "squashed");
    let Surface::Procedural(p) = &patterned else {
        panic!()
    };
    let r = Surface::Procedural(Arc::new(p.reversed(ParamAxis::V).0));
    bin_trip(&r, "three maps reversed");
}

/// The record of a placed face keeps the placement, and reads back the same placed
/// definition: the unplaced sweep and the map, not the unplaced face.
#[test]
fn a_placed_path_sweep_reads_back_placed() {
    let base = path_sweep(scx_surface::Carry::Minimising, 0.0, 1.0);
    let map = Affine::translation(Vec3::new(10.0, -3.0, 7.5));
    let s = placed(&base, &[map]);
    let Surface::Procedural(back) = from_txt::<Surface>(&txt(&s)).unwrap() else {
        panic!("not procedural");
    };
    let Definition::Sweep(sw) = back.definition() else {
        panic!("not a sweep");
    };
    let Motion::Path(m) = sw.motion() else {
        panic!("not a path");
    };
    assert_eq!(*m.place(), map);
    // the surface itself is the unplaced one moved
    let Surface::Procedural(orig) = &base else {
        panic!()
    };
    let uv = Point2::new(3.0, 1.0);
    let moved = orig.transformed(&map).unwrap().0;
    assert_eq!(back.net(), moved.net());
    let (a, b) = (
        Surface::Procedural(back).point(uv),
        Surface::Procedural(Arc::new(moved)).point(uv),
    );
    assert_eq!(a, b);
}

/// A cubic profile (polynomial, so its sweeps' nets are bounded by their control rows).
fn cubic() -> (Curve, Extent1d) {
    let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let pts = vec![
        [1.0, 0.0, -0.4],
        [1.3, 0.0, -0.1],
        [1.2, 0.0, 0.2],
        [1.6, 0.0, 0.5],
    ];
    let n = NurbsCurve::new(knots, pts, None).unwrap();
    let range = n.domain();
    (Curve::Nurbs(Arc::new(n)), range)
}

/// The cubic carried up a straight line, twisted by `twist` (a gear tooth's wall).
fn cubic_sweep(twist: f64) -> Surface {
    use scx_surface::PathMotion;
    use scx_surface::frames::{Path, Piece};
    let pieces = [Piece::Line {
        from: Point3::new(0.0, 0.0, 0.0),
        to: Point3::new(0.0, 0.0, 10.0),
    }];
    let path = Path::new(&pieces, res()).unwrap();
    let m = PathMotion::carried(path, scx_surface::Carry::Minimising, twist, 1.0, res()).unwrap();
    let (g, range) = cubic();
    let s = Sweep::new(&g, range, m).unwrap();
    Surface::Procedural(Arc::new(Procedural::new(s).unwrap()))
}

/// Records format 16 wrote (before the net form, row PF4175), from the cubic sweeps twisted
/// by 0.18 and 2.5: the definition alone, and moved by (10, -3, 7.5) with its net and bound.
const FORMAT_16: [(&str, f64, &str); 4] = [
    ("cubic", 0.18, include_str!("data/path_v16_poly.txt")),
    ("twisted", 2.5, include_str!("data/path_v16_twisted.txt")),
    (
        "cubic placed",
        0.18,
        include_str!("data/path_v16_poly_placed.txt"),
    ),
    (
        "twisted placed",
        2.5,
        include_str!("data/path_v16_twisted_placed.txt"),
    ),
];

/// A format 16 path sweep still reads: one written as its definition is fitted again, one
/// placed keeps the net and the bound written, proved against the placed definition (not
/// compared with today's fit moved, which need not give the net it was moved from), and
/// either, written again in the net form, reads back to the bit.
#[test]
fn a_format_16_path_sweep_still_reads() {
    let shift = Affine::translation(Vec3::new(10.0, -3.0, 7.5));
    for (name, twist, text) in FORMAT_16 {
        let back: Surface = from_txt(text).unwrap_or_else(|e| panic!("{name}: {e}"));
        let fresh = cubic_sweep(twist);
        let (Surface::Procedural(p), Surface::Procedural(f)) = (&back, &fresh) else {
            panic!("{name}: not procedural");
        };
        if name.ends_with("placed") {
            let (_, written) = text.trim_end().rsplit_once(' ').unwrap();
            let written: f64 = written.parse().unwrap();
            assert_eq!(p.bound(), written, "{name}");
            assert!(matches!(p.proof(), NetProof::Certified { .. }), "{name}");
            let moved = f.transformed(&shift).unwrap().0;
            assert_eq!(p.definition(), moved.definition(), "{name}");
        } else {
            assert_eq!(&back, &fresh, "{name}");
        }
        txt_trip(&back, name);
        bin_trip(&back, name);
    }
}

/// The net form's record with a control point moved 1 mm off is refused: the net is proved on
/// read, not taken on the writer's word.
#[test]
fn a_net_form_off_its_definition_is_refused() {
    let s = placed(
        &cubic_sweep(2.5),
        &[Affine::translation(Vec3::new(10.0, -3.0, 7.5))],
    );
    let text = txt(&s);
    // the net's points are the record's longest line
    let longest = text.lines().max_by_key(|l| l.len()).unwrap();
    let (first, rest) = longest.split_once(' ').unwrap();
    let moved = format!("{} {rest}", first.parse::<f64>().unwrap() + 1.0);
    let bad = text.replacen(longest, &moved, 1);
    let e = from_txt::<Surface>(&bad).unwrap_err();
    assert!(matches!(e.cause, ReadCause::Surface(_)), "{:?}", e.cause);
    assert_eq!(e.kind(), ErrorKind::Refused);
}

/// A net form's record whose bound is less than its net's distance (zero, which every point
/// off the definition is surely past) is refused, not read with a bound the reader cannot
/// prove.
#[test]
fn a_net_form_bound_below_its_distance_is_refused() {
    let s = placed(
        &cubic_sweep(2.5),
        &[Affine::translation(Vec3::new(10.0, -3.0, 7.5))],
    );
    let Surface::Procedural(orig) = &s else {
        panic!()
    };
    let text = txt(&s);
    // the record ends with the bound and why the fit stopped
    let mut parts = text.trim_end().rsplitn(3, ' ');
    let (ended, written, head) = (
        parts.next().unwrap(),
        parts.next().unwrap(),
        parts.next().unwrap(),
    );
    assert_eq!(written.parse::<f64>().unwrap(), orig.bound(), "{text}");
    let e = from_txt::<Surface>(&format!("{head} 0 {ended}\n")).unwrap_err();
    assert!(matches!(e.cause, ReadCause::Surface(_)), "{:?}", e.cause);
    assert_eq!(e.kind(), ErrorKind::Refused);
}

/// Rows PF5521 and PF7718: a sweep carried past its domain by its definition
/// (`scx_surface::extend`, as a round along a side edge carries the walls beside it) reads
/// back to the bit with its whole range: a screw carried past its turn, with and without a
/// law (its record holds its stations), and a path sweep run on past both its path's ends
/// (its net's domain states the range), scaled or not, reversed either way and moved.
#[test]
fn a_sweep_carried_past_its_domain_round_trips() {
    use scx_num::extent2d::Extent2d;
    use scx_num::vector3d::UnitVec3;
    use scx_surface::Carry;
    let past = |s: &Surface, by: f64| {
        let Surface::Procedural(p) = s else { panic!() };
        let e = p.net().domain();
        let (lo, hi) = (e.min(), e.max());
        let to = Extent2d::from_bounds(lo.x - by, lo.y, hi.x + by, hi.y).unwrap();
        let x = scx_surface::extend(s, to).unwrap().surface;
        let Surface::Procedural(q) = &x else { panic!() };
        let got = q.net().domain();
        assert!(got.min().x <= to.min().x && got.max().x >= to.max().x);
        x
    };
    let (g, range) = circle();
    for (name, motion) in [
        ("plain", screw(Point3::ORIGIN, Vec3::Z, 2.0, 0.5, None)),
        ("law", screw(Point3::ORIGIN, Vec3::Z, 2.0, 0.5, Some(law()))),
    ] {
        let x = past(&surface(&g, range, motion), 0.3);
        round_trip(&x, &format!("{name} carried past its turn"));
    }
    let z = UnitVec3::checked(Vec3::Z).unwrap();
    let place = Affine::translation(Vec3::new(7.0, -3.0, 11.0));
    for (name, s) in [
        ("minimising", path_sweep(Carry::Minimising, 0.0, 1.0)),
        (
            "parallel, scaled",
            parallel_scaled(Carry::Parallel { normal: z }),
        ),
    ] {
        let x = past(&s, 1.0);
        txt_trip(&x, name);
        bin_trip(&x, name);
        let Surface::Procedural(p) = &x else { panic!() };
        for axis in [ParamAxis::U, ParamAxis::V] {
            let r = Surface::Procedural(Arc::new(p.reversed(axis).0));
            bin_trip(&r, &format!("{name}, reversed in {axis:?}"));
        }
        let moved = x.transformed(&place).unwrap().0;
        bin_trip(&moved, &format!("{name}, moved"));
    }
}

/// t2 zzIC's sweep (PF5873): the radius 2 ring in the plane `z = 0` carried up the line
/// from the origin to `(3, 0, 10)`, kept parallel to its plane (normal `+z`), scaled to 0.5,
/// untwisted, at the default resolution, by `carry`.
fn parallel_scaled(carry: scx_surface::Carry) -> Surface {
    use scx_surface::PathMotion;
    use scx_surface::frames::{Path, Piece};
    let pieces = [Piece::Line {
        from: Point3::new(0.0, 0.0, 0.0),
        to: Point3::new(3.0, 0.0, 10.0),
    }];
    let path = Path::new(&pieces, res()).unwrap();
    let m = PathMotion::carried(path, carry, 0.0, 0.5, res()).unwrap();
    let (g, range) = ring_at_origin();
    let s = Sweep::new(&g, range, m).unwrap();
    Surface::Procedural(Arc::new(Procedural::new(s).unwrap()))
}

/// The surface's point at the path's end at the ring's angle 0 (its point `(2, 0, 0)`), and
/// the net's bound.
fn end_point(s: &Surface) -> (Point3, f64) {
    let Surface::Procedural(p) = s else {
        panic!("not procedural")
    };
    let end = Vec3::new(3.0, 0.0, 10.0).length();
    (p.point(Point2::new(end, 0.0)), p.bound())
}

/// Records format 21 and earlier wrote a parallel carry (tag `parallel`) scaled about the
/// plane's normal: t2 zzIC's sweep, written by main 6ebee207f8 in text and binary.
const FORMAT_21_PARALLEL_TEXT: &str = include_str!("data/path_v21_parallel_scaled.txt");
const FORMAT_21_PARALLEL_HEX: &str = include_str!("data/path_v21_parallel_scaled.hex");

/// A parallel carry written before PF5873 keeps its meaning (t2 zzIC): read back from main's
/// own text and bytes it is `Carry::ParallelAboutNormal`, scaled about `+z`, so the ring's
/// point `(2, 0, 0)` ends at `(3, 0, 10) + (1, 0, 0)`, with its net proved on read (read as
/// today's parallel carry, about the start tangent, the net was refused `NotAsStated`); it
/// writes the same text and bytes again. Today's parallel carry writes the tag
/// `parallel_start` and reads back to the bit, its point there `(3, 0, 10) + (w . t0) t0 +
/// 0.5 (w - (w . t0) t0)`, `w = (2, 0, 0)`, `t0` the line's unit direction.
#[test]
fn a_parallel_carry_written_before_pf5873_keeps_its_meaning() {
    use scx_num::vector3d::UnitVec3;
    use scx_surface::Carry;
    let z = UnitVec3::checked(Vec3::Z).unwrap();
    let bytes: Vec<u8> = (0..FORMAT_21_PARALLEL_HEX.trim().len())
        .step_by(2)
        .map(|i| u8::from_str_radix(&FORMAT_21_PARALLEL_HEX[i..i + 2], 16).unwrap())
        .collect();
    let legacy = parallel_scaled(Carry::ParallelAboutNormal { normal: z });
    for (what, back) in [
        ("text", from_txt::<Surface>(FORMAT_21_PARALLEL_TEXT)),
        ("binary", from_bin::<Surface>(&bytes)),
    ] {
        let back = back.unwrap_or_else(|e| panic!("{what}: {e}"));
        let (q, bound) = end_point(&back);
        assert!(
            q.distance(Point3::new(4.0, 0.0, 10.0)) <= bound + 1e-12,
            "{what}: {q:?} {bound}"
        );
        // The record holds the net fitted then, and the reader proves it as stated: only the
        // definition is today's (PF8132's certificate takes half the spans across).
        let (Surface::Procedural(read), Surface::Procedural(built)) = (&back, &legacy) else {
            panic!("{what}: not procedural")
        };
        assert_eq!(read.definition(), built.definition(), "{what}");
        assert_eq!(txt(&back), FORMAT_21_PARALLEL_TEXT, "{what}: text");
        assert_eq!(bin(&back), bytes, "{what}: bytes");
    }
    let today = parallel_scaled(Carry::Parallel { normal: z });
    let text = txt(&today);
    assert!(text.contains("parallel_start"), "{text}");
    txt_trip(&today, "parallel today");
    bin_trip(&today, "parallel today");
    let d = Vec3::new(3.0, 0.0, 10.0);
    let t0 = d * (1.0 / d.length());
    let w = Vec3::new(2.0, 0.0, 0.0);
    let along = t0 * w.dot(t0);
    let want = Point3::new(0.0, 0.0, 0.0) + d + along + (w - along) * 0.5;
    let (q, bound) = end_point(&today);
    assert!(q.distance(want) <= bound + 1e-12, "{q:?} {want:?} {bound}");
}

/// Format version 22's body of a square swept parallel along a slanted line and twisted a
/// quarter turn (its four walls procedural, their carry `parallel_start`, tag 3, row PF5873),
/// written in text and binary by main f08d0fc324.
const FORMAT_22_SWEEP_TEXT: &str = include_str!("data/body_v22_sweep_parallel_start.txt");
const FORMAT_22_SWEEP_HEX: &str = include_str!("data/body_v22_sweep_parallel_start.hex");

/// t2 1221zzOP: today's version keeps version 22's sweep carry readable. The body main wrote at
/// format version 22 reads from its own text and bytes, headers and all, and writes the same
/// record again under today's header.
#[test]
fn a_version_22_body_with_a_parallel_start_carry_still_reads() {
    let text = FORMAT_22_SWEEP_TEXT;
    let hex = FORMAT_22_SWEEP_HEX.trim();
    let bytes: Vec<u8> = (0..hex.len())
        .step_by(2)
        .map(|i| u8::from_str_radix(&hex[i..i + 2], 16).unwrap())
        .collect();
    assert!(text.starts_with("SCXB 22 "), "{}", &text[..12]);
    assert_eq!(&bytes[4..6], &22_u16.to_le_bytes());
    assert_eq!(text.matches("parallel_start").count(), 4);
    let back = dec(&bytes).unwrap();
    assert_eq!(encode(&back).unwrap(), common::current(&bytes), "binary");
    let back = dec_text(text).unwrap();
    assert_eq!(
        write_text(&back).unwrap(),
        common::current_text(text),
        "text"
    );
    let walls = back
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Procedural(_)))
        .count();
    assert_eq!(walls, 4);
}

/// Row PF9289: a net form's bound stated under what the reader proves. Whatever is stated, the
/// net is refused, or read with a bound that holds: never under the net's distance at any point,
/// and one that grew on reading is certified only within the sweep's aim (one stated larger than the
/// aim, and proved within, is kept as stated). What was read is written and read again to the bit.
#[test]
fn a_bound_stated_too_small_is_read_true_and_then_stays() {
    use scx_surface::Carry;
    let place = Affine::translation(Vec3::new(10.0, -3.0, 7.5));
    // PR #553's flat wall: a line 12 long, square to the plane of the arc it is carried along
    let flat = {
        use scx_surface::PathMotion;
        use scx_surface::frames::{Path, Piece};
        let fine = Resolution::new(Length::from_mm(1e-5)).unwrap();
        let arc = Piece::Arc {
            centre: Point3::new(40.0, 0.0, 0.0),
            axis: scx_num::vector3d::UnitVec3::checked(Vec3::Y).unwrap(),
            start: Point3::ORIGIN,
            angle: 0.7,
        };
        let m = PathMotion::new(Path::new(&[arc], fine).unwrap(), 0.0, 1.0, fine).unwrap();
        let edge = Line::new(Point3::new(5.0, -6.0, 0.0), Vec3::new(0.0, 12.0, 0.0)).unwrap();
        let s = Sweep::new(&Curve::Line(edge), turn(1.0), m).unwrap();
        Surface::Procedural(Arc::new(Procedural::new(s).unwrap()))
    };
    let mut grew = 0;
    for (what, s) in [
        ("flat", flat),
        ("cubic", cubic_sweep(2.5)),
        ("cubic, placed", placed(&cubic_sweep(2.5), &[place])),
        ("ring", path_sweep(Carry::Minimising, 0.0, 1.0)),
        (
            "ring, twisted and scaled",
            path_sweep(Carry::Minimising, 1.0, 0.5),
        ),
    ] {
        let text = txt(&s);
        let mut parts = text.trim_end().rsplitn(3, ' ');
        let ended = parts.next().unwrap();
        let written: f64 = parts.next().unwrap().parse().unwrap();
        let head = parts.next().unwrap();
        // from a quarter over the bound written down to where the net is refused
        let down = std::iter::successors(Some(written), |b| Some(b * 0.95)).take(120);
        for stated in std::iter::once(1.25 * written).chain(down) {
            let at = format!("{what}, {written:e} stated as {stated:e}");
            let read = match from_txt::<Surface>(&format!("{head} {stated} {ended}\n")) {
                Ok(read) => read,
                Err(e) => {
                    assert!(matches!(e.cause, ReadCause::Surface(_)), "{at}: {e:?}");
                    assert!(stated < written, "{at}: {e:?}");
                    // surely farther than stated, and so than anything smaller
                    break;
                }
            };
            let Surface::Procedural(p) = &read else {
                panic!("{at}")
            };
            let Definition::Sweep(d) = p.definition() else {
                panic!("{at}")
            };
            let Motion::Path(m) = d.motion() else {
                panic!("{at}")
            };
            let aim = m.aim();
            let net = Surface::Nurbs(Arc::new(p.net().clone()));
            assert!(p.bound() >= stated, "{at}: {:e}", p.bound());
            match p.proof() {
                NetProof::Certified { bound } => {
                    assert_eq!(bound, p.bound(), "{at}");
                    // the aim limits what a bound grows to; one stated larger is kept as it is
                    assert!(bound <= aim.max(stated), "{at}: {bound:e} past {aim:e}");
                    grew += usize::from(bound > stated);
                }
                NetProof::Unproven { bound, .. } => assert!(bound > aim, "{at}: {bound:e}"),
                other => panic!("{at}: {other:?}"),
            }
            let e = p.net().domain();
            for (a, b) in (0..=24).flat_map(|a| (0..=24).map(move |b| (a, b))) {
                let q = Point2::new(
                    e.min().x + (e.max().x - e.min().x) * f64::from(a) / 24.0,
                    e.min().y + (e.max().y - e.min().y) * f64::from(b) / 24.0,
                );
                let off = p.point(q).distance(net.point(q));
                assert!(off <= p.bound() + 1e-12, "{at}: {off:e} at {q:?}");
            }
            assert_eq!(
                from_txt::<Surface>(&txt(&read)).unwrap(),
                read,
                "{at}: text"
            );
            assert_eq!(
                from_bin::<Surface>(&bin(&read)).unwrap(),
                read,
                "{at}: binary"
            );
        }
    }
    assert!(grew > 0, "no bound grew on reading");
}
