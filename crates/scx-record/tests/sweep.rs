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
use scx_surface::{Definition, Motion, Procedural, RadialLaw, Screw, Surface, Sweep};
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

#[test]
fn an_axis_the_reader_would_normalize_is_not_canonical() {
    let (g, range) = line();
    let s = surface(&g, range, screw(Point3::ORIGIN, Vec3::Z, 2.0, 1.0, None));
    let text = txt(&s);
    // The screw's line: `screw` then origin, axis, pitch and the law's flag.
    let line = text.lines().find(|l| l.starts_with("screw")).unwrap();
    let doubled = line.replacen(" 0 0 1 ", " 0 0 2 ", 1);
    assert_ne!(doubled, line, "{line}");
    let e = from_txt::<Surface>(&text.replacen(line, &doubled, 1)).unwrap_err();
    assert!(
        matches!(e.cause, ReadCause::NonCanonical { .. }),
        "{:?}",
        e.cause
    );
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

/// A placed path sweep's record whose bound is less than the net's distance from the mapped
/// fit needs is refused, not read with a bound the reader cannot prove.
#[test]
fn a_placed_bound_below_its_proof_is_refused() {
    let base = path_sweep(scx_surface::Carry::Minimising, 0.0, 1.0);
    let s = placed(&base, &[Affine::translation(Vec3::new(10.0, -3.0, 7.5))]);
    let text = txt(&s);
    let body = text.trim_end();
    let (head, bound) = body
        .rsplit_once(' ')
        .or_else(|| body.rsplit_once('\n'))
        .unwrap();
    assert!(bound.parse::<f64>().is_ok_and(|b| b > 0.0), "{bound}");
    let bad = format!("{head} 0\n");
    let e = from_txt::<Surface>(&bad).unwrap_err();
    assert!(matches!(e.cause, ReadCause::Surface(_)), "{:?}", e.cause);
    assert_eq!(e.kind(), ErrorKind::Refused);
}
