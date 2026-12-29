// Written for solidcorex. Apache-2.0.
//! IGES export and import (research 88 PT20, PT24): solids written and read back keep their
//! closed-form volumes; small files written here entity by entity (B-spline patches sewn into a
//! cube, a trimmed plane with a hole, analytic B-rep faces) read to their closed forms; broken
//! files are refused by name; and no damage to a file makes the reader panic. Every file here
//! is written by these tests.

#![allow(
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use scx_brep::op::PlainCx;
use std::f64::consts::PI;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_iges::{
    Body, IgesError, UnitNote, WriteOptions, Written, import, read, to_step, write_bodies,
};
use scx_mass::{RelAccuracy, area, volume};
use scx_num::budget::Stop;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_step::write::Colour;
use scx_step::{ClosedModels, ReadOptions};

/// The text of a certified body's write: its provenance is empty (research 105 §5.3).
fn certified(w: Written) -> String {
    let (text, p) = w.into_parts();
    assert!(p.is_certified(), "{p:?}");
    text
}

type V = [f64; 3];

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn at(o: V) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn doc() -> Document {
    Document::default()
}

fn run<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn vol(b: &Brep) -> f64 {
    run(|cx| {
        volume(
            b,
            RelAccuracy::new(1e-9).unwrap(),
            cx.scratch,
            &mut cx.budget(),
            cx.stop,
        )
        .unwrap()
        .value
    })
}

fn surface_area(b: &Brep) -> f64 {
    run(|cx| {
        area(
            b,
            RelAccuracy::new(1e-9).unwrap(),
            cx.scratch,
            &mut cx.budget(),
            cx.stop,
        )
        .unwrap()
        .value
    })
}

fn close(a: f64, b: f64, rel: f64) {
    assert!((a - b).abs() <= rel * b.abs().max(1.0), "{a} vs {b}");
}

fn write(body: &Brep, name: &str) -> String {
    certified(
        run(|cx| write_bodies(&[Body::new(name, body)], &WriteOptions::default(), cx)).unwrap(),
    )
}

/// Imports `text`: the bodies built, with their names.
fn import_text(text: &str) -> Vec<(String, Brep)> {
    let (imp, tr) = run(|cx| import(text, &ReadOptions::default(), cx)).unwrap();
    assert!(imp.unbuilt.is_empty(), "{:?}", imp.unbuilt);
    assert!(tr.skipped.is_empty(), "{:?}", tr.skipped);
    imp.built.into_iter().map(|b| (b.name, b.body)).collect()
}

fn count(text: &str, typ: i64) -> usize {
    read(text, 1 << 30)
        .unwrap()
        .entities()
        .filter(|e| e.typ == typ)
        .count()
}

#[test]
fn a_box_is_written_as_one_brep_solid_on_eighty_column_lines() {
    let body = scx_make::block(
        &at([1.0, 2.0, 3.0]),
        [mm(10.0), mm(20.0), mm(30.0)],
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let text = write(&body, "Box");
    for (i, line) in text.lines().enumerate() {
        assert_eq!(line.chars().count(), 80, "line {}: {line:?}", i + 1);
        assert!("SGDPT".contains(&line[72..73]), "line {}: {line:?}", i + 1);
    }
    // Topology from the box itself: one shell, six faces each with one loop, twelve edges and
    // eight vertices in single lists.
    assert_eq!(count(&text, 186), 1);
    assert_eq!(count(&text, 514), 1);
    assert_eq!(count(&text, 510), 6);
    assert_eq!(count(&text, 508), 6);
    assert_eq!(count(&text, 504), 1);
    assert_eq!(count(&text, 502), 1);
    let f = read(&text, 1 << 30).unwrap();
    let edges = f.entities().find(|e| e.typ == 504).unwrap();
    let verts = f.entities().find(|e| e.typ == 502).unwrap();
    assert_eq!(edges.int(1).unwrap(), 12);
    assert_eq!(verts.int(1).unwrap(), 8);
    // The writer is deterministic.
    assert_eq!(text, write(&body, "Box"));
}

#[test]
fn analytic_solids_round_trip_to_their_closed_form_volumes() {
    let frame = at([0.5, -1.0, 2.0]);
    let cases: Vec<(&str, Brep, f64)> = vec![
        (
            "Block",
            scx_make::block(
                &frame,
                [mm(3.0), mm(4.0), mm(5.0)],
                &mut PlainCx::new().cx(&doc()),
            )
            .unwrap()
            .body,
            60.0,
        ),
        (
            "Cylinder",
            scx_make::cylinder(&frame, mm(2.0), mm(5.0), &mut PlainCx::new().cx(&doc()))
                .unwrap()
                .body,
            PI * 4.0 * 5.0,
        ),
        (
            "Frustum",
            scx_make::cone(
                &frame,
                [mm(3.0), mm(1.0)],
                mm(4.0),
                &mut PlainCx::new().cx(&doc()),
            )
            .unwrap()
            .body,
            PI * 4.0 / 3.0 * (9.0 + 3.0 + 1.0),
        ),
        (
            "Cone",
            scx_make::cone(
                &frame,
                [mm(3.0), mm(0.0)],
                mm(4.0),
                &mut PlainCx::new().cx(&doc()),
            )
            .unwrap()
            .body,
            PI * 9.0 * 4.0 / 3.0,
        ),
        (
            "Ball",
            scx_make::sphere(&frame, mm(2.5), &mut PlainCx::new().cx(&doc()))
                .unwrap()
                .body,
            4.0 / 3.0 * PI * (2.5 * 2.5 * 2.5),
        ),
        (
            "Torus",
            scx_make::torus(&frame, mm(5.0), mm(1.5), &mut PlainCx::new().cx(&doc()))
                .unwrap()
                .body,
            2.0 * PI * PI * 5.0 * 1.5 * 1.5,
        ),
    ];
    for (name, body, truth) in cases {
        let text = write(&body, name);
        let built = import_text(&text);
        assert_eq!(built.len(), 1, "{name}");
        assert_eq!(built[0].0, name);
        close(vol(&built[0].1), truth, 1e-7);
        // Writing what was read gives the same file (the translation is a fixed point).
        let again = write(&built[0].1, name);
        assert_eq!(import_text(&again).len(), 1, "{name}");
    }
}

/// An IGES file written entity by entity. The defaults are millimetres and resolution 1e-6.
#[derive(Default)]
struct Iges {
    ents: Vec<(i64, i64, i64, String)>,
    /// Directory colour fields, by entity pointer (0 when absent).
    colours: std::collections::BTreeMap<i64, i64>,
}

impl Iges {
    /// Adds an entity (type, form, transformation pointer, parameters after the type) and
    /// returns its directory pointer.
    fn add(&mut self, typ: i64, form: i64, xf: i64, params: &[String]) -> i64 {
        let mut s = typ.to_string();
        for p in params {
            s.push(',');
            s.push_str(p);
        }
        s.push(';');
        self.ents.push((typ, form, xf, s));
        2 * self.ents.len() as i64 - 1
    }
    fn text(&self) -> String {
        self.text_with_units("2,2HMM", "1.0E-6")
    }
    fn text_with_units(&self, units: &str, resolution: &str) -> String {
        let mut out = format!("{:<72}S{:>7}\n", "hand-written", 1);
        let g = format!(
            "1H,,1H;,4Htest,4Htest,4Htest,4Htest,32,38,6,308,15,4Htest,1.0,{units},1,1.0,\
             15H20261202.000000,{resolution},100.0;"
        );
        let gl: Vec<char> = g.chars().collect();
        for (k, c) in gl.chunks(72).enumerate() {
            let c: String = c.iter().collect();
            out += &format!("{c:<72}G{:>7}\n", k + 1);
        }
        let mut p_lines = Vec::new();
        let mut d = String::new();
        for (k, (typ, form, xf, s)) in self.ents.iter().enumerate() {
            let de = 2 * k + 1;
            let first = p_lines.len() + 1;
            let chars: Vec<char> = s.chars().collect();
            let chunks: Vec<String> = chars.chunks(64).map(|c| c.iter().collect()).collect();
            for c in &chunks {
                p_lines.push(format!("{c:<64}{de:>8}P{:>7}", p_lines.len() + 1));
            }
            d += &format!(
                "{typ:>8}{first:>8}{:>8}{:>8}{:>8}{:>8}{xf:>8}{:>8}{:>8}D{:>7}\n",
                0, 0, 0, 0, 0, "00000000", de
            );
            d += &format!(
                "{typ:>8}{:>8}{:>8}{:>8}{form:>8}{:>8}{:>8}{:>8}{:>8}D{:>7}\n",
                0,
                self.colours.get(&(de as i64)).copied().unwrap_or(0),
                chunks.len(),
                "",
                "",
                "",
                0,
                de + 1
            );
        }
        out += &d;
        for l in p_lines {
            out += &l;
            out.push('\n');
        }
        out += &format!("{:<72}T{:>7}\n", "", 1);
        out
    }
    fn reals(xs: &[f64]) -> Vec<String> {
        xs.iter().map(|x| format!("{x:?}")).collect()
    }
    /// A bilinear patch (128) with corners p00, p10, p01, p11.
    fn patch(&mut self, c: [V; 4]) -> i64 {
        let mut p: Vec<f64> = vec![1.0, 1.0, 1.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0];
        p.extend([0.0, 0.0, 1.0, 1.0, 0.0, 0.0, 1.0, 1.0]);
        p.extend([1.0; 4]);
        for q in c {
            p.extend(q);
        }
        p.extend([0.0, 1.0, 0.0, 1.0]);
        self.add(128, 0, 0, &Self::reals(&p))
    }
    fn line(&mut self, a: V, b: V) -> i64 {
        self.add(
            110,
            0,
            0,
            &Self::reals(&[a[0], a[1], a[2], b[0], b[1], b[2]]),
        )
    }
}

#[test]
fn standard_global_units_also_read_by_name() {
    for (flag, name, mm) in [
        ("1", "IN", 25.4),
        ("1.", "inch", 25.4),
        ("0.2E1", "mm", 1.0),
        (" 1 ", "Inches", 25.4),
        ("4", "FEET", 304.8),
        ("5", "MI", 1_609_344.0),
        ("6", "M", 1000.0),
        ("6", "Meter", 1000.0),
        ("6", " metre ", 1000.0),
        ("7", "KM", 1e6),
        ("8", "MIL", 0.0254),
        ("9", "UM", 1e-3),
        ("10", "CM", 10.0),
        ("11", "UIN", 2.54e-5),
    ] {
        for units in [format!("{flag},"), format!("3,{}H{name}", name.len())] {
            let file = read(&square_file(1.0, &units), 1 << 20).unwrap();
            assert_eq!(file.global.unit_mm(), Some(mm), "{units}");
        }
    }
}

fn square_file(s: f64, units: &str) -> String {
    let mut f = Iges::default();
    f.patch([[0.0; 3], [s, 0.0, 0.0], [0.0, s, 0.0], [s, s, 0.0]]);
    f.text_with_units(units, "1.E-7")
}

fn check_square(tr: &scx_iges::Translated, accuracy: f64) {
    let imp = run(|cx| scx_step::import(&tr.exchange, &ReadOptions::default(), cx)).unwrap();
    assert!(tr.skipped.is_empty() && imp.unbuilt.is_empty());
    assert_eq!(imp.built.len(), 1);
    close(surface_area(&imp.built[0].body), 914.4 * 914.4, 1e-9);
    assert_eq!(
        imp.read.bodies[0].context.uncertainty,
        scx_step::Uncertainty::Stated(accuracy)
    );
}

#[test]
fn global_units_scale_both_the_patch_and_its_resolution() {
    // The exchange states at least 1e-5 mm, even for the finer millimetre file.
    for (units, side, scale, accuracy) in [
        ("2,2HMM", 914.4, 1.0, 1e-5),
        ("3,2HMM", 914.4, 1.0, 1e-5),
        ("4,2HFT", 3.0, 304.8, 3.048e-5),
        ("3,2Hft", 3.0, 304.8, 3.048e-5),
    ] {
        let file = read(&square_file(side, units), 1 << 20).unwrap();
        assert_eq!(file.global.unit_mm(), Some(scale));
        assert_eq!(file.global.resolution, 1e-7);
        let tr = to_step(&file).unwrap();
        check_square(&tr, accuracy);
        assert_eq!((tr.unit_mm, tr.unit_notes.len()), (scale, 0));
        assert_eq!(scx_iges::to_step_with_scale(&file, scale).unwrap(), tr);
        // The file's own unit wins over another scale, and the report says so.
        let other = scx_iges::to_step_with_scale(&file, 914.4).unwrap();
        assert_eq!(other.exchange, tr.exchange);
        assert_eq!(other.unit_mm, scale);
        assert_eq!(
            other.unit_notes,
            [UnitNote::ScaleUnused { given_mm: 914.4 }]
        );
    }
}

#[test]
fn unknown_global_units_can_be_resolved_without_rereading() {
    let text = square_file(1.0, "3,2HYD");
    let file = read(&text, 1 << 20).unwrap();
    assert_eq!(file.global.unit_flag, "3");
    assert_eq!(file.global.unit_name, "YD");
    assert_eq!(file.global.resolution, 1e-7);
    assert_eq!(file.global.unit_mm(), None);
    let err = to_step(&file).unwrap_err();
    assert_eq!(
        err,
        IgesError::UnresolvedUnit {
            flag: "3".into(),
            name: "YD".into(),
        }
    );
    assert!(err.to_string().contains("YD"));
    assert_eq!(err.kind(), scx_num::error::ErrorKind::Refused);
    assert_eq!(
        run(|cx| import(&text, &ReadOptions::default(), cx)).unwrap_err(),
        err
    );
    for scale in [0.0, -1.0, f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        assert_eq!(
            scx_iges::to_step_with_scale(&file, scale).unwrap_err(),
            IgesError::InvalidUnitScale
        );
    }
    let tr = scx_iges::to_step_with_scale(&file, 914.4).unwrap();
    check_square(&tr, 1e-7 * 914.4);
    assert_eq!(to_step(&file).unwrap_err(), err);
}

#[test]
fn missing_or_invalid_global_units_do_not_imply_millimetres() {
    // `Mm` is the megametre, and 2.0000000000000001 is 2 only as a double.
    for units in [
        "3,",
        "0,",
        ",2HYD",
        "12,2HYD",
        "X,",
        "2.5,",
        "3,2HMm",
        "3,2HmM",
        ",2HMm",
        "2.0000000000000001,2HYD",
    ] {
        let file = read(&square_file(1.0, units), 1 << 20).unwrap();
        assert_eq!(file.global.unit_mm(), None, "{units}");
        assert_eq!(to_step(&file).unwrap_err().name(), "iges_unresolved_unit");
        let tr = scx_iges::to_step_with_scale(&file, 914.4).unwrap();
        assert_eq!((tr.unit_mm, tr.unit_notes.len()), (914.4, 0), "{units}");
        check_square(&tr, 1e-7 * 914.4);
    }
}

/// Two blank unit fields are inches, the standard's default, and the report says so: solidcore
/// reads millimetres there.
#[test]
fn omitted_global_units_are_inches_with_a_note() {
    let file = read(&square_file(36.0, ","), 1 << 20).unwrap();
    let tr = to_step(&file).unwrap();
    assert_eq!(tr.unit_mm, 25.4);
    assert_eq!(tr.unit_notes, [UnitNote::DefaultInch]);
    check_square(&tr, 1e-5);
}

/// A units name the file does give is used where the flag says nothing, as in solidcore. A
/// flag that says something wins over the name, as the standard asks. Both are reported.
#[test]
fn unclear_global_units_are_scaled_with_a_note() {
    let by_name = UnitNote::FlagUnusable;
    let by_flag = UnitNote::NameDisagrees { name_mm: 25.4 };
    for (units, mm, note) in [
        (",2HMM", 1.0, by_name),
        ("0,2HIN", 25.4, by_name),
        ("12,2HFT", 304.8, by_name),
        ("X,2HCM", 10.0, by_name),
        ("1.0000000000000001,2HMM", 1.0, by_name),
        ("2,2HIN", 1.0, by_flag),
        ("2,2HYD", 1.0, UnitNote::NameUnknown),
        ("2,2HMm", 1.0, UnitNote::NameUnknown),
    ] {
        let file = read(&square_file(914.4 / mm, units), 1 << 20).unwrap();
        let tr = to_step(&file).unwrap();
        assert_eq!((tr.unit_mm, &tr.unit_notes[..]), (mm, &[note][..]));
        check_square(&tr, (1e-7 * mm).max(1e-5));
        // The caller's scale changes nothing but the notes.
        let other = scx_iges::to_step_with_scale(&file, 914.4).unwrap();
        assert_eq!((other.exchange, other.unit_mm), (tr.exchange, mm));
        let unused = UnitNote::ScaleUnused { given_mm: 914.4 };
        assert_eq!(other.unit_notes, [note, unused]);
    }
}

/// A solid written in millimetres, its units then named by an unknown name: the caller's scale
/// takes every length of its analytic faces along.
#[test]
fn a_supplied_scale_carries_a_whole_solid() {
    let rod = scx_make::cylinder(
        &at([3.0, -2.0, 1.0]),
        mm(2.0),
        mm(5.0),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let text = write(&rod, "rod").replacen(",2,2HMM,", ",3,2HYD,", 1);
    let file = read(&text, 1 << 20).unwrap();
    assert_eq!(to_step(&file).unwrap_err().name(), "iges_unresolved_unit");
    let tr = scx_iges::to_step_with_scale(&file, 914.4).unwrap();
    let imp = run(|cx| scx_step::import(&tr.exchange, &ReadOptions::default(), cx)).unwrap();
    assert_eq!((imp.built.len(), imp.unbuilt.len()), (1, 0));
    let want = 20.0 * PI * (914.4 * 914.4 * 914.4);
    close(vol(&imp.built[0].body), want, 1e-9);
}

#[test]
fn six_bspline_patches_are_sewn_into_a_closed_cube() {
    let s = 10.0;
    let p = |i: usize| {
        [
            if i & 1 != 0 { s } else { 0.0 },
            if i & 2 != 0 { s } else { 0.0 },
            if i & 4 != 0 { s } else { 0.0 },
        ]
    };
    let mut f = Iges::default();
    // Faces whose normals disagree: the reader orients them so the shell closes.
    for c in [
        [0, 1, 2, 3],
        [4, 5, 6, 7],
        [0, 1, 4, 5],
        [2, 3, 6, 7],
        [0, 2, 4, 6],
        [1, 3, 5, 7],
    ] {
        f.patch(c.map(p));
    }
    let text = f.text();
    let file = read(&text, 1 << 20).unwrap();
    let tr = to_step(&file).unwrap();
    assert_eq!(tr.items, 1);
    assert!(tr.skipped.is_empty(), "{:?}", tr.skipped);
    let built = import_text(&text);
    assert_eq!(built.len(), 1);
    assert_eq!(built[0].0, "Body1");
    close(vol(&built[0].1).abs(), 1000.0, 1e-9);
}

#[test]
fn a_trimmed_plane_with_a_hole_reads_as_a_sheet_of_its_area() {
    let mut f = Iges::default();
    let base = f.patch([
        [-10.0, -10.0, 0.0],
        [10.0, -10.0, 0.0],
        [-10.0, 10.0, 0.0],
        [10.0, 10.0, 0.0],
    ]);
    let c = [
        [-8.0, -8.0, 0.0],
        [8.0, -8.0, 0.0],
        [8.0, 8.0, 0.0],
        [-8.0, 8.0, 0.0],
    ];
    let sides: Vec<i64> = (0..4).map(|k| f.line(c[k], c[(k + 1) % 4])).collect();
    let mut cp = vec!["4".to_owned()];
    cp.extend(sides.iter().map(i64::to_string));
    let outer_c = f.add(102, 0, 0, &cp);
    let outer = f.add(
        142,
        0,
        0,
        &[
            "1".into(),
            base.to_string(),
            "0".into(),
            outer_c.to_string(),
            "2".into(),
        ],
    );
    // The hole runs clockwise about +z: a full counter-clockwise arc turned over by a 124
    // (a half turn about x).
    let flip = f.add(
        124,
        0,
        0,
        &Iges::reals(&[1.0, 0.0, 0.0, 0.0, 0.0, -1.0, 0.0, 0.0, 0.0, 0.0, -1.0, 0.0]),
    );
    let arc = f.add(
        100,
        0,
        flip,
        &Iges::reals(&[0.0, 0.0, 0.0, 3.0, 0.0, 3.0, 0.0]),
    );
    let hole = f.add(
        142,
        0,
        0,
        &[
            "1".into(),
            base.to_string(),
            "0".into(),
            arc.to_string(),
            "2".into(),
        ],
    );
    f.add(
        144,
        0,
        0,
        &[
            base.to_string(),
            "1".into(),
            "1".into(),
            outer.to_string(),
            hole.to_string(),
        ],
    );
    let built = import_text(&f.text());
    assert_eq!(built.len(), 1);
    close(surface_area(&built[0].1), 256.0 - 9.0 * PI, 1e-9);
}

/// Whether `text` is refused (or every face skipped) with `name`.
fn refused(text: &str) -> IgesError {
    match read(text, 1 << 20).and_then(|f| to_step(&f)) {
        Ok(tr) => panic!("read {} items, skipped {:?}", tr.items, tr.skipped),
        Err(e) => e,
    }
}

#[test]
fn broken_files_are_refused_by_name() {
    assert_eq!(refused("").name(), "iges_no_geometry");
    let line = |c: char| format!("{:<72}{c}{:>7}\n", "", 1);
    assert_eq!(refused(&line('X')).name(), "iges_section");
    assert_eq!(refused(&line('C')).name(), "iges_compressed");
    assert_eq!(read(&line('S'), 10).unwrap_err().name(), "iges_too_large");

    // A patch with a zero weight.
    let mut f = Iges::default();
    let mut p = Iges::reals(&[1.0, 1.0, 1.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0]);
    p.extend(Iges::reals(&[0.0, 0.0, 1.0, 1.0, 0.0, 0.0, 1.0, 1.0]));
    p.extend(Iges::reals(&[1.0, 0.0, 1.0, 1.0]));
    p.extend(Iges::reals(&[0.0; 12]));
    p.extend(Iges::reals(&[0.0, 1.0, 0.0, 1.0]));
    f.add(128, 0, 0, &p);
    assert_eq!(refused(&f.text()).name(), "iges_spline");

    // A trimmed surface whose outer curve is a composite that contains itself.
    let mut f = Iges::default();
    let base = f.patch([[0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [1.0, 1.0, 0.0]]);
    // The composite is entity 3 (directory pointer 3) and names itself.
    let comp = f.add(102, 0, 0, &["1".into(), "3".into()]);
    assert_eq!(comp, 3);
    let cos = f.add(
        142,
        0,
        0,
        &[
            "1".into(),
            base.to_string(),
            "0".into(),
            comp.to_string(),
            "2".into(),
        ],
    );
    f.add(
        144,
        0,
        0,
        &[base.to_string(), "1".into(), "0".into(), cos.to_string()],
    );
    assert_eq!(refused(&f.text()).name(), "iges_cycle");

    // An ellipse not in canonical position.
    let mut f = Iges::default();
    let base = f.patch([[0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [1.0, 1.0, 0.0]]);
    let conic = f.add(
        104,
        1,
        0,
        &Iges::reals(&[1.0, 0.5, 1.0, 0.0, 0.0, -1.0, 0.0, 1.0, 0.0, 1.0, 0.0]),
    );
    let cos = f.add(
        142,
        0,
        0,
        &[
            "1".into(),
            base.to_string(),
            "0".into(),
            conic.to_string(),
            "2".into(),
        ],
    );
    f.add(
        144,
        0,
        0,
        &[base.to_string(), "1".into(), "0".into(), cos.to_string()],
    );
    assert_eq!(refused(&f.text()).name(), "iges_conic");

    // A trimmed surface pointing at nothing.
    let mut f = Iges::default();
    f.add(144, 0, 0, &["99".into(), "0".into(), "0".into()]);
    assert_eq!(refused(&f.text()).name(), "iges_pointer");

    // A solid whose shell is a line.
    let mut f = Iges::default();
    let l = f.line([0.0; 3], [1.0, 0.0, 0.0]);
    f.add(186, 0, 0, &[l.to_string(), "1".into(), "0".into()]);
    assert_eq!(refused(&f.text()).name(), "iges_wrong_type");
}

#[test]
fn damaged_files_never_panic() {
    let body = scx_make::cylinder(
        &at([0.0; 3]),
        mm(2.0),
        mm(5.0),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let text = write(&body, "Cylinder");
    let bytes = text.as_bytes();
    // Cut short anywhere, or with one character changed: read and translate refuse or read,
    // but never panic.
    let mut n = 0;
    for cut in (0..bytes.len()).step_by(37) {
        let t = String::from_utf8_lossy(&bytes[..cut]);
        let _ = read(&t, 1 << 20).and_then(|f| to_step(&f));
        n += 1;
    }
    for (k, at) in (0..bytes.len()).step_by(53).enumerate() {
        let mut b = bytes.to_vec();
        b[at] = b"0-9;,H.E"[k % 8];
        let t = String::from_utf8_lossy(&b);
        let _ = run(|cx| import(&t, &ReadOptions::default(), cx));
        n += 1;
    }
    assert!(n > 100);
}

/// A 10 × 20 × 30 box at x = `x` as six trimmed surfaces (144 over a bilinear 128, bounded by
/// a 142 whose curve is a composite of four lines), each face's patch normal outward. The edge
/// from (0, 0, 0) to (0, 20, 0) stops `gap` short of (0, 20, 0) in both faces that use it.
/// Ported from the pin's `trimmed_box` (iges_in/tests.rs).
fn trimmed_box(f: &mut Iges, x: f64, gap: f64) {
    trimmed_box_with(f, x, gap, &mut |f, a, b| f.line(a, b));
}

/// [`trimmed_box`], the edge that stops short written by `short_edge` from its start and end.
fn trimmed_box_with(
    f: &mut Iges,
    x: f64,
    gap: f64,
    short_edge: &mut dyn FnMut(&mut Iges, V, V) -> i64,
) {
    trimmed_box_sized(f, 1.0, x, gap, short_edge);
}

/// [`trimmed_box_with`], the box `k` times the size.
fn trimmed_box_sized(
    f: &mut Iges,
    k: f64,
    x: f64,
    gap: f64,
    short_edge: &mut dyn FnMut(&mut Iges, V, V) -> i64,
) {
    let c = |i: usize| -> V {
        [
            x + if i & 1 != 0 { 10.0 * k } else { 0.0 },
            if i & 2 != 0 { 20.0 * k } else { 0.0 },
            if i & 4 != 0 { 30.0 * k } else { 0.0 },
        ]
    };
    let short = [x, 20.0 * k - gap, 0.0];
    let quads = [
        [0, 2, 3, 1],
        [4, 5, 7, 6],
        [0, 1, 5, 4],
        [2, 6, 7, 3],
        [0, 4, 6, 2],
        [1, 3, 7, 5],
    ];
    for q in quads {
        let (a, b, cc, d) = (c(q[0]), c(q[1]), c(q[2]), c(q[3]));
        let s = f.patch([a, b, d, cc]);
        let mut lines = vec!["4".to_owned()];
        for (p0, p1) in [(a, b), (b, cc), (cc, d), (d, a)] {
            let piece = if p0 == c(0) && p1 == c(2) {
                short_edge(f, p0, short)
            } else if p0 == c(2) && p1 == c(0) {
                short_edge(f, short, p1)
            } else {
                f.line(p0, p1)
            };
            lines.push(piece.to_string());
        }
        let comp = f.add(102, 0, 0, &lines);
        let cos = f.add(
            142,
            0,
            0,
            &[
                "0".into(),
                s.to_string(),
                "0".into(),
                comp.to_string(),
                "2".into(),
            ],
        );
        f.add(
            144,
            0,
            0,
            &[s.to_string(), "1".into(), "0".into(), cos.to_string()],
        );
    }
}

#[test]
fn trimmed_surfaces_sew_into_a_solid() {
    let mut f = Iges::default();
    trimmed_box(&mut f, 0.0, 0.0);
    let built = import_text(&f.text());
    assert_eq!(built.len(), 1);
    close(vol(&built[0].1), 6000.0, 1e-9);
    close(surface_area(&built[0].1), 2200.0, 1e-9);
}

/// Surfaces that make two boxes that share no edge: two solids, not one shell of two lumps.
#[test]
fn separate_lumps_are_separate_solids() {
    let mut f = Iges::default();
    trimmed_box(&mut f, 0.0, 0.0);
    trimmed_box(&mut f, 100.0, 0.0);
    let built = import_text(&f.text());
    let names: Vec<&str> = built.iter().map(|b| b.0.as_str()).collect();
    assert_eq!(names, ["Body1", "Body1 2"]);
    for (_, b) in &built {
        close(vol(b), 6000.0, 1e-9);
    }
}

/// Trim pieces that miss their corner by a hundredth of a millimetre (far past the file's
/// resolution) are closed onto the corner the other pieces there agree on, exactly; half a
/// millimetre is no corner written loosely and stays open.
#[test]
fn trim_pieces_that_miss_their_corner_are_closed_onto_it() {
    let mut f = Iges::default();
    trimmed_box(&mut f, 0.0, 0.01);
    let tr = to_step(&read(&f.text(), 1 << 20).unwrap()).unwrap();
    assert_eq!(tr.open_gaps, 0);
    let built = import_text(&f.text());
    assert_eq!(built.len(), 1);
    close(vol(&built[0].1), 6000.0, 1e-9);
    close(surface_area(&built[0].1), 2200.0, 1e-9);

    let mut f = Iges::default();
    trimmed_box(&mut f, 0.0, 0.5);
    if let Ok(tr) = read(&f.text(), 1 << 20).and_then(|file| to_step(&file)) {
        let text = scx_p21::write(&tr.exchange).unwrap();
        assert!(!text.contains("CLOSED_SHELL"), "a 0.5 mm gap was closed");
    }
}

/// Imports `text` whole: the build and the translation.
fn import_all(text: &str) -> (scx_step::Import, scx_iges::Translated) {
    run(|cx| import(text, &ReadOptions::default(), cx)).unwrap()
}

/// A part's name in the product tree of `imp`, and the names on the way to it from its root.
fn path(imp: &scx_step::Import, instance: usize) -> Vec<String> {
    let tree = &imp.read.products;
    let mut out = Vec::new();
    let mut at = Some(instance);
    while let Some(i) = at {
        let node = &tree.instances[i];
        out.push(tree.parts[node.part].name.clone());
        at = node.parent;
    }
    out.reverse();
    out
}

/// The box holding `body`'s vertices placed by `world`.
fn placed_box(body: &Brep, world: &scx_step::World) -> (V, V) {
    let a = world.placed().expect("placed");
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    for v in body.vertices() {
        let p = a.apply(v.point());
        for (k, c) in [p.x, p.y, p.z].into_iter().enumerate() {
            lo[k] = lo[k].min(c);
            hi[k] = hi[k].max(c);
        }
    }
    (lo, hi)
}

fn near(a: V, b: V) {
    let d = (0..3).map(|k| (a[k] - b[k]).abs()).fold(0.0, f64::max);
    assert!(d < 1e-6, "{a:?} vs {b:?}");
}

/// The entities of `text` (an exported file) as an [`Iges`] to add to, each at its own pointer
/// with its transformation, text fields written back as Hollerith strings.
fn entities_of(text: &str) -> Iges {
    let f = read(text, 1 << 30).unwrap();
    let mut out = Iges::default();
    for e in f.entities() {
        let params: Vec<String> = e
            .params
            .iter()
            .skip(1)
            .map(|s| {
                let number = s.trim().replace(['D', 'd'], "E").parse::<f64>().is_ok();
                if s.is_empty() || number {
                    s.clone()
                } else {
                    format!("{}H{s}", s.chars().count())
                }
            })
            .collect();
        assert_eq!(out.add(e.typ, e.form, e.xform, &params), e.de as i64);
    }
    out
}

/// A 2 × 3 × 4 box (B-rep solid) held by a subfigure definition "Lead rod", placed twice by
/// instances in the definition "Frame": once moved by (10, 0, 0), once scaled by `scale`,
/// moved by (0, 20, 0) and turned a quarter about z through its own transformation (which
/// moves by (100, 0, 0) too). "Frame" is the one member of a group (402 form `form`) named
/// "Motion" by a name property. Ported from the pin's `assembly_file` (iges_in/tests.rs).
fn assembly_file(form: i64, scale: f64) -> String {
    let body = scx_make::block(
        &at([0.0; 3]),
        [mm(2.0), mm(3.0), mm(4.0)],
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let text = write(&body, "Body1");
    let solid = read(&text, 1 << 30)
        .unwrap()
        .entities()
        .find(|e| e.typ == 186)
        .unwrap()
        .de;
    let mut f = entities_of(&text);
    let definition = f.add(
        308,
        0,
        0,
        &[
            "0".into(),
            "8HLead rod".into(),
            "1".into(),
            solid.to_string(),
        ],
    );
    let first = f.add(
        408,
        0,
        0,
        &[
            definition.to_string(),
            "10.".into(),
            "0.".into(),
            "0.".into(),
            "1.".into(),
        ],
    );
    let rotation = f.add(
        124,
        0,
        0,
        &Iges::reals(&[
            0.0, -1.0, 0.0, 100.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0,
        ]),
    );
    let second = f.add(
        408,
        0,
        rotation,
        &[
            definition.to_string(),
            "0.".into(),
            "20.".into(),
            "0.".into(),
            format!("{scale:?}"),
        ],
    );
    let frame = f.add(
        308,
        0,
        0,
        &[
            "1".into(),
            "5HFrame".into(),
            "2".into(),
            first.to_string(),
            second.to_string(),
        ],
    );
    let property = f.add(406, 15, 0, &["1".into(), "6HMotion".into()]);
    f.add(
        402,
        form,
        0,
        &[
            "1".into(),
            frame.to_string(),
            "0".into(),
            "1".into(),
            property.to_string(),
        ],
    );
    f.text()
}

/// Groups and subfigure instances keep their names, their structure and their placements; the
/// definition's solid is one body placed twice. Ported from the pin's
/// `groups_and_subfigure_instances_keep_names_structure_and_placements`.
#[test]
fn groups_and_subfigure_instances_keep_names_structure_and_placements() {
    for (form, scale) in [(1, 1.0), (7, 2.0), (14, 1.0), (15, 2.0)] {
        let (imp, tr) = import_all(&assembly_file(form, scale));
        assert!(tr.skipped.is_empty(), "{:?}", tr.skipped);
        assert!(imp.unbuilt.is_empty(), "{:?}", imp.unbuilt);
        assert_eq!(imp.built.len(), 1);
        let body = &imp.built[0];
        assert_eq!(body.name, "Body1");
        close(vol(&body.body), 24.0, 1e-9);
        let tree = &imp.read.products;
        let placed: Vec<_> = tree.placements_of(body.entity).collect();
        assert_eq!(placed.len(), 2);
        for p in &placed {
            assert_eq!(
                path(&imp, p.instance),
                ["Import", "Motion", "Frame", "Lead rod"]
            );
        }
        let roots = tree.instances.iter().filter(|i| i.parent.is_none()).count();
        assert_eq!(roots, 1);
        let (lo, hi) = placed_box(&body.body, &placed[0].world);
        near(lo, [10.0, 0.0, 0.0]);
        near(hi, [12.0, 3.0, 4.0]);
        let (lo, hi) = placed_box(&body.body, &placed[1].world);
        near(lo, [80.0 - 3.0 * scale, 0.0, 0.0]);
        near(hi, [80.0, 2.0 * scale, 4.0 * scale]);
    }
}

/// A broken assembly structure refuses the file before any geometry is read: a definition that
/// holds itself, a member that is no entity, a negative or over-limit count, nesting past the
/// limit and too many placements. Ported from the pin's
/// `invalid_assembly_references_and_counts_fail_before_geometry`.
#[test]
fn invalid_assembly_references_and_counts_fail_before_geometry() {
    for (params, name) in [
        ("0,4HLoop,1,1".to_owned(), "iges_cycle"),
        ("0,4HPart,1,999".to_owned(), "iges_pointer"),
        ("0,4HPart,-1".to_owned(), "iges_count"),
        ("0,4HPart,1000001".to_owned(), "iges_limit"),
    ] {
        let mut f = Iges::default();
        let p: Vec<String> = params.split(',').map(str::to_owned).collect();
        f.add(308, 0, 0, &p);
        assert_eq!(refused(&f.text()).name(), name, "{params}");
    }
    let mut f = Iges::default();
    for k in 0..=32 {
        if k == 32 {
            f.add(308, 0, 0, &["0".into(), "4HPart".into(), "0".into()]);
        } else {
            f.add(
                308,
                0,
                0,
                &[
                    "0".into(),
                    "4HPart".into(),
                    "1".into(),
                    (2 * k + 3).to_string(),
                ],
            );
        }
    }
    assert_eq!(
        refused(&f.text()),
        IgesError::Limit {
            what: "assembly nesting"
        }
    );
    let mut f = Iges::default();
    f.add(308, 0, 0, &["0".into(), "4HPart".into(), "0".into()]);
    let mut p = vec!["1".to_owned(), "5HFrame".into(), "100001".into()];
    p.extend(std::iter::repeat_n("1".to_owned(), 100_001));
    f.add(308, 0, 0, &p);
    assert_eq!(
        refused(&f.text()),
        IgesError::Limit {
            what: "assembly placements"
        }
    );
}

/// Surfaces in two subfigure definitions are sewn each within its own and stay separate parts,
/// named by their definitions. Ported from the pin's
/// `surfaces_in_separate_groups_remain_separate_parts`.
#[test]
fn surfaces_in_separate_groups_remain_separate_parts() {
    let mut f = Iges::default();
    for (name, x) in [("Left", 0.0), ("Right", 100.0)] {
        let first = f.ents.len();
        trimmed_box(&mut f, x, 0.0);
        let faces: Vec<String> = (first..f.ents.len())
            .filter(|k| f.ents[*k].0 == 144)
            .map(|k| (2 * k + 1).to_string())
            .collect();
        let mut p = vec![
            "0".to_owned(),
            format!("{}H{name}", name.len()),
            faces.len().to_string(),
        ];
        p.extend(faces);
        f.add(308, 0, 0, &p);
    }
    let (imp, tr) = import_all(&f.text());
    assert!(tr.skipped.is_empty(), "{:?}", tr.skipped);
    let names: Vec<&str> = imp.built.iter().map(|b| b.name.as_str()).collect();
    assert_eq!(names, ["Left", "Right"]);
    let tree = &imp.read.products;
    for (b, x) in imp.built.iter().zip([0.0, 100.0]) {
        close(vol(&b.body), 6000.0, 1e-9);
        close(surface_area(&b.body), 2200.0, 1e-9);
        let placed: Vec<_> = tree.placements_of(b.entity).collect();
        assert_eq!(placed.len(), 1);
        assert_eq!(path(&imp, placed[0].instance), ["Import", b.name.as_str()]);
        let (lo, hi) = placed_box(&b.body, &placed[0].world);
        near(lo, [x, 0.0, 0.0]);
        near(hi, [x + 10.0, 20.0, 30.0]);
    }
}

/// One definition whose surfaces make two boxes: two solids of that part, not one shell of two
/// lumps. Ported from the pin's `separate_lumps_of_one_part_are_separate_solids`.
#[test]
fn separate_lumps_of_one_part_are_separate_solids() {
    let mut f = Iges::default();
    trimmed_box(&mut f, 0.0, 0.0);
    trimmed_box(&mut f, 100.0, 0.0);
    let faces: Vec<String> = (0..f.ents.len())
        .filter(|k| f.ents[*k].0 == 144)
        .map(|k| (2 * k + 1).to_string())
        .collect();
    let mut p = vec!["0".to_owned(), "5HFrame".into(), faces.len().to_string()];
    p.extend(faces);
    f.add(308, 0, 0, &p);
    let built = import_text(&f.text());
    let names: Vec<&str> = built.iter().map(|b| b.0.as_str()).collect();
    assert_eq!(names, ["Frame", "Frame 2"]);
    for (_, b) in &built {
        close(vol(b), 6000.0, 1e-9);
    }
}

/// The total area of what `text` imports.
fn imported_area(text: &str) -> f64 {
    let (imp, _) = import_all(text);
    imp.built.iter().map(|b| surface_area(&b.body)).sum()
}

/// A bare B-spline surface is a root unless a surface pointer names it: the patches' degrees
/// and indices (1, the first patch's pointer) are no references. Ported from the pin's
/// `a_bare_surface_whose_de_number_is_another_surfaces_index_is_still_imported`.
#[test]
fn a_bare_surface_whose_de_number_is_another_surfaces_index_is_still_imported() {
    let mut f = Iges::default();
    f.patch([
        [0.0; 3],
        [10.0, 0.0, 0.0],
        [0.0, 10.0, 0.0],
        [10.0, 10.0, 0.0],
    ]);
    f.patch([
        [20.0, 0.0, 0.0],
        [30.0, 0.0, 0.0],
        [20.0, 10.0, 0.0],
        [30.0, 10.0, 0.0],
    ]);
    close(imported_area(&f.text()), 200.0, 1e-9);
}

/// A curve (126) whose degree is a bare surface's pointer is no reference to it either. Ported
/// from the pin's `a_bare_surface_whose_de_number_is_a_curves_degree_is_still_imported`.
#[test]
fn a_bare_surface_whose_de_number_is_a_curves_degree_is_still_imported() {
    let mut f = Iges::default();
    f.patch([
        [0.0; 3],
        [10.0, 0.0, 0.0],
        [0.0, 10.0, 0.0],
        [10.0, 10.0, 0.0],
    ]);
    let p: Vec<String> = "1,1,0,0,1,0,0.,0.,1.,1.,1.,1.,0.,0.,0.,10.,0.,0.,0.,1.,0.,0.,1"
        .split(',')
        .map(str::to_owned)
        .collect();
    f.add(126, 0, 0, &p);
    close(imported_area(&f.text()), 100.0, 1e-9);
}

/// A B-spline that is only an offset surface's base (140, SURFACE in parameter 5) is no root;
/// the offset surface, which has no reader, is named. Ported from the pin's
/// `a_surface_an_offset_surface_points_at_is_not_a_root`.
#[test]
fn a_surface_an_offset_surface_points_at_is_not_a_root() {
    let mut f = Iges::default();
    f.patch([
        [0.0; 3],
        [10.0, 0.0, 0.0],
        [0.0, 10.0, 0.0],
        [10.0, 10.0, 0.0],
    ]);
    let p: Vec<String> = "0,0,1,2,1".split(',').map(str::to_owned).collect();
    f.add(140, 0, 0, &p);
    assert_eq!(
        refused(&f.text()),
        IgesError::Unsupported { de: 3, typ: 140 }
    );
}

/// A root surface of a kind with no reader of its own is named in what was skipped. Ported from
/// the pin's `a_root_surface_that_cannot_be_read_is_named_in_a_warning`.
#[test]
fn a_root_surface_that_cannot_be_read_is_named_in_a_warning() {
    let mut f = Iges::default();
    f.patch([
        [0.0; 3],
        [10.0, 0.0, 0.0],
        [0.0, 10.0, 0.0],
        [10.0, 10.0, 0.0],
    ]);
    let p: Vec<String> = "1,1,0,0,0".split(',').map(str::to_owned).collect();
    f.add(118, 1, 0, &p);
    let (imp, tr) = import_all(&f.text());
    assert_eq!(tr.skipped, [IgesError::Unsupported { de: 3, typ: 118 }]);
    assert_eq!(imp.built.len(), 1);
}

fn block(o: V, size: V) -> Brep {
    scx_make::block(&at(o), size.map(mm), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

/// The surface look of each styled item of a translation.
fn looks(
    tr: &scx_iges::Translated,
) -> std::collections::BTreeMap<u64, scx_step::presentation::Style> {
    scx_step::presentation::presentation(&tr.exchange).styles
}

/// The directory entries (first lines) of `text` of type `typ`, each with its parameters.
fn entries_of(text: &str, typ: &str) -> Vec<(String, String)> {
    let section = |c: u8| {
        text.lines()
            .filter(move |l| l.as_bytes().get(72) == Some(&c))
            .collect::<Vec<_>>()
    };
    let (d, p) = (section(b'D'), section(b'P'));
    d.chunks(2)
        .filter(|pair| pair[0][..8].trim() == typ)
        .map(|pair| {
            let seq = pair[0][73..].trim().to_owned();
            let params: String = p
                .iter()
                .filter(|l| l[64..72].trim() == seq)
                .map(|l| l[..64].trim_end())
                .collect();
            (pair[0].to_owned(), params)
        })
        .collect()
}

/// A body colour is written as a colour definition (314) IGES 5.3 readers accept: entity use
/// flag 02, "definition", subordinate switch 00 (§2.2.4.4.9, §4.76), and an unnamed colour's
/// CNAME left out rather than written as `0H`. Two colours read back unchanged. Ported from the
/// pin's `colour_definitions_are_unnamed_independent_definitions` and `round_trip`.
#[test]
fn colour_definitions_are_unnamed_independent_definitions() {
    let a = block([0.0; 3], [1.0, 2.0, 3.0]);
    let b = block([5.0, 0.0, 0.0], [1.0, 1.0, 1.0]);
    let (ca, cb) = (
        Colour::opaque([1.0, 0.5, 0.0]).unwrap(),
        Colour::opaque([0.0, 0.25, 1.0]).unwrap(),
    );
    let text = certified(
        run(|cx| {
            write_bodies(
                &[
                    Body {
                        colour: Some(&ca),
                        ..Body::new("A", &a)
                    },
                    Body {
                        colour: Some(&cb),
                        ..Body::new("B", &b)
                    },
                ],
                &WriteOptions::default(),
                cx,
            )
        })
        .unwrap(),
    );
    let defs = entries_of(&text, "314");
    assert_eq!(defs.len(), 2);
    for (d, params) in &defs {
        assert_eq!(&d[64..72], "00000200", "{d}");
        assert!(!params.contains("0H"), "{params}");
        assert_eq!(
            params.trim_end_matches(';').split(',').count(),
            4,
            "{params}"
        );
    }
    let (imp, tr) = import_all(&text);
    let looks = looks(&tr);
    let colours: Vec<[f64; 3]> = imp.built.iter().map(|b| looks[&b.entity].colour).collect();
    assert_eq!(colours, [[1.0, 0.5, 0.0], [0.0, 0.25, 1.0]]);
}

/// A face's own colour marks its face (510) and a named body colour its solid; both read back
/// onto the restated face and solid, the name kept, one definition per colour.
#[test]
fn face_colours_and_named_body_colours_round_trip() {
    let body = block([0.0; 3], [2.0, 3.0, 4.0]);
    let top = body.faces().nth(2).unwrap().id();
    let steel = Colour::new([0.5, 0.5, 0.5], 1.0, "Steel").unwrap();
    let faces = [(top, Colour::opaque([1.0, 0.0, 0.0]).unwrap())];
    let text = certified(
        run(|cx| {
            write_bodies(
                &[Body {
                    colour: Some(&steel),
                    faces: &faces,
                    ..Body::new("Box", &body)
                }],
                &WriteOptions::default(),
                cx,
            )
        })
        .unwrap(),
    );
    assert_eq!(entries_of(&text, "314").len(), 2);
    let (imp, tr) = import_all(&text);
    let looks = looks(&tr);
    let built = &imp.built[0];
    let solid = &looks[&built.entity];
    assert_eq!(
        (solid.colour, solid.name.as_deref()),
        ([0.5, 0.5, 0.5], Some("Steel"))
    );
    let red: Vec<_> = built
        .faces
        .iter()
        .filter(|(e, _)| looks.get(e).is_some_and(|s| s.colour == [1.0, 0.0, 0.0]))
        .collect();
    assert_eq!(red.len(), 1);
    let face = built.body.face(red[0].1).unwrap();
    // The red face is the block's face of the same plane.
    let want = body.face(top).unwrap().bounding_box().unwrap();
    let got = face.bounding_box().unwrap();
    let centre = |b: scx_num::extent3d::Extent3d| {
        let (lo, hi) = (b.min(), b.max());
        [lo.x + hi.x, lo.y + hi.y, lo.z + hi.z].map(|c| c / 2.0)
    };
    near(centre(want), centre(got));
    assert_eq!(looks.len(), 2);
}

/// A face colour naming a face the body does not have is refused, as the STEP writer does.
#[test]
fn a_colour_on_a_face_the_body_does_not_have_is_refused() {
    let small = scx_make::cylinder(
        &at([0.0; 3]),
        mm(1.0),
        mm(1.0),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let other = block([0.0; 3], [1.0, 1.0, 1.0]);
    let missing = other
        .faces()
        .map(|f| f.id())
        .find(|f| small.face(*f).is_none())
        .unwrap();
    let faces = [(missing, Colour::opaque([1.0, 0.0, 0.0]).unwrap())];
    let got = run(|cx| {
        write_bodies(
            &[Body {
                faces: &faces,
                ..Body::new("C", &small)
            }],
            &WriteOptions::default(),
            cx,
        )
    });
    let Err(IgesError::Body { body: 0, cause }) = got else {
        panic!("{got:?}")
    };
    assert_eq!(cause.name(), "step_write_not_its_face");
}

/// Trimmed surfaces read their directory colours: a colour number (2, red), a colour definition
/// (314, percentages clamped, named), and a pointer to something that is no colour definition
/// (no colour, and nothing refused).
#[test]
fn trimmed_surfaces_carry_their_directory_colours() {
    let mut f = Iges::default();
    trimmed_box(&mut f, 0.0, 0.0);
    let faces: Vec<i64> = (0..f.ents.len())
        .filter(|k| f.ents[*k].0 == 144)
        .map(|k| 2 * k as i64 + 1)
        .collect();
    let def = f.add(
        314,
        0,
        0,
        &["0.".into(), "50.".into(), "150.".into(), "4HSea1".into()],
    );
    f.colours.insert(faces[0], 2);
    f.colours.insert(faces[1], -def);
    f.colours.insert(faces[2], -faces[3]);
    let (imp, tr) = import_all(&f.text());
    assert!(tr.skipped.is_empty(), "{:?}", tr.skipped);
    let looks = looks(&tr);
    let mut got: Vec<([f64; 3], Option<String>)> =
        looks.values().map(|s| (s.colour, s.name.clone())).collect();
    got.sort_by(|a, b| a.partial_cmp(b).unwrap());
    assert_eq!(
        got,
        [
            ([0.0, 0.5, 1.0], Some("Sea1".to_owned())),
            ([1.0, 0.0, 0.0], None)
        ]
    );
    let styled = imp.built[0]
        .faces
        .iter()
        .filter(|(e, _)| looks.contains_key(e))
        .count();
    assert_eq!(styled, 2);
    close(vol(&imp.built[0].body), 6000.0, 1e-9);
}

/// The global section's text, its lines' data columns joined.
fn global_text(text: &str) -> String {
    text.lines()
        .filter(|l| l.get(72..73) == Some("G"))
        .map(|l| &l[..72])
        .collect()
}

/// An empty author or organization is written as a null field, not `0H` (a Hollerith count is
/// at least one), and reads back empty; the fields after it keep their places, and a given
/// author and organization read back as written (PF2975).
#[test]
fn an_empty_author_or_organization_is_a_null_global_field() {
    let body = block([0.0; 3], [1.0, 2.0, 3.0]);
    let header = |author: &[&str], organization: &[&str]| scx_p21::exchange::FileName {
        name: "part".into(),
        time_stamp: "2026-12-11T10:20:30".into(),
        author: author.iter().map(|s| (*s).to_owned()).collect(),
        organization: organization.iter().map(|s| (*s).to_owned()).collect(),
        originating_system: "Tester".into(),
        ..Default::default()
    };
    let written = |author: &[&str], organization: &[&str]| {
        let opts = WriteOptions::default().with_file_name(header(author, organization));
        certified(run(|cx| write_bodies(&[Body::new("A", &body)], &opts, cx)).unwrap())
    };
    let empty = written(&[], &[]);
    let g = global_text(&empty);
    // No string field starts with a zero count: `0H` only ever follows a delimiter as a field.
    for (i, _) in g.match_indices("0H") {
        assert!(
            i > 0 && g.as_bytes()[i - 1].is_ascii_digit(),
            "a 0H field at {i}: {g}"
        );
    }
    let f = read(&empty, 1 << 30).unwrap();
    assert_eq!(f.global.author, "");
    assert_eq!(f.global.organization, "");
    assert_eq!(f.global.native_system, "Tester");
    assert_eq!(f.global.unit_mm(), Some(1.0));
    assert_eq!(f.global.resolution, 1e-6);
    // The body still reads back.
    assert_eq!(import_text(&empty).len(), 1);

    let full = read(&written(&["Ada", "Lovelace"], &["Engines"]), 1 << 30).unwrap();
    assert_eq!(full.global.author, "Ada Lovelace");
    assert_eq!(full.global.organization, "Engines");
    let half = read(&written(&[], &["Engines"]), 1 << 30).unwrap();
    assert_eq!(half.global.author, "");
    assert_eq!(half.global.organization, "Engines");
}

/// `b` with every edge's and vertex's own record `basis` (a ported sampled method's records).
fn all_marked(b: &Brep, basis: scx_num::cert::Basis) -> Brep {
    use scx_num::cert::Recorded;
    use scx_num::units::Accuracy;
    let rec = || {
        Some(std::sync::Arc::new(Recorded {
            acc: Accuracy::new(Length::from_mm(2.0e-6)).unwrap(),
            basis,
        }))
    };
    let mut d = b.edit();
    for e in b.edges().map(|e| e.id()).collect::<Vec<_>>() {
        d.edge_mut(e).unwrap().accuracy = rec();
    }
    for v in b.vertices().map(|v| v.id()).collect::<Vec<_>>() {
        d.vertex_mut(v).unwrap().accuracy = rec();
    }
    d.finish(&doc()).unwrap().0
}

/// Research 105 §5.3 (the owner 12-12: export indicates, never rejects): a sampled body writes,
/// its provenance counts what `sampled_warnings` lists (a sphere's collapsed pole edge, which
/// IGES has no form for, included), and the start section's `not certified` lines read back;
/// a certified body's start section is the one line it always was.
#[test]
fn a_sampled_body_is_written_and_marked_in_the_start_section() {
    use scx_brep::op::{WarningKind, sampled_warnings};
    use scx_num::cert::{Basis, Owed};
    use scx_step::write::Provenance;
    let block = scx_make::block(
        &at([0.0; 3]),
        [mm(1.0), mm(2.0), mm(3.0)],
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let sphere = scx_make::sphere(&at([0.0; 3]), mm(2.0), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    // certified: unchanged, one start line, nothing to read
    let text = write(&block, "B");
    let f = read(&text, 1 << 30).unwrap();
    assert_eq!(f.start, ["solidcorex IGES export"]);
    assert_eq!(Provenance::read(&f.start), Ok(None));
    for b in [&block, &sphere] {
        let b = all_marked(
            b,
            Basis::Sampled {
                owed: Owed::RibTrace,
            },
        );
        let n = sampled_warnings(&b)
            .iter()
            .filter(|w| {
                w.kind
                    == WarningKind::Sampled {
                        owed: Owed::RibTrace,
                    }
            })
            .count();
        assert_eq!(n, b.edges().count() + b.vertices().count());
        let (text, p) = run(|cx| write_bodies(&[Body::new("S", &b)], &WriteOptions::default(), cx))
            .unwrap()
            .into_parts();
        assert!(!p.is_certified());
        assert_eq!(p.sampled.get(&Owed::RibTrace), Some(&n));
        for (i, line) in text.lines().enumerate() {
            assert_eq!(line.chars().count(), 80, "line {}: {line:?}", i + 1);
        }
        let f = read(&text, 1 << 30).unwrap();
        assert_eq!(f.start.len(), 2, "{:?}", f.start);
        assert_eq!(Provenance::read(&f.start), Ok(Some(p)));
        // the terminator counts the start lines
        assert!(text.lines().last().unwrap().starts_with("S      2G"));
    }
}

#[test]
fn a_closed_surface_is_a_closed_shell_no_solid_holds_and_reads_back_as_one() {
    // PF7473: the box 40 x 30 x 10 with nothing inside was left out of the file. Its area is
    // 2 (1200 + 400 + 300) = 3800, and the solid another system means by such a shell 12000.
    let solid = scx_make::block(
        &at([0.0; 3]),
        [mm(40.0), mm(30.0), mm(10.0)],
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let material = solid.regions().find(|r| r.is_solid()).unwrap().id();
    let mut draft = solid.edit();
    draft.region_mut(material).unwrap().solid = false;
    let body = draft.finish(&doc()).unwrap().0;

    let text = write(&body, "Hull");
    assert_eq!(count(&text, 186), 0);
    assert_eq!(count(&text, 510), 6);
    let f = read(&text, 1 << 30).unwrap();
    let forms: Vec<i64> = f
        .entities()
        .filter(|e| e.typ == 514)
        .map(|e| e.form)
        .collect();
    assert_eq!(forms, [1]);

    let read_as = |closed| {
        let opts = ReadOptions::default().reading_closed_models(closed);
        let (imp, _) = run(|cx| import(&text, &opts, cx)).unwrap();
        assert!(imp.unbuilt.is_empty(), "{:?}", imp.unbuilt);
        assert_eq!(imp.built.len(), 1);
        assert_eq!(imp.built[0].name, "Hull");
        imp.built.into_iter().next().unwrap().body
    };
    let surface = read_as(ClosedModels::Surfaces);
    assert!(surface.regions().all(|r| !r.is_solid()));
    assert_eq!(surface.regions().count(), 2);
    let skin = run(|cx| {
        let accuracy = RelAccuracy::new(1e-9).unwrap();
        area(&surface, accuracy, cx.scratch, &mut cx.budget(), cx.stop).unwrap()
    });
    close(skin.value, 3800.0, 1e-9);
    close(vol(&read_as(ClosedModels::Solids)), 12000.0, 1e-9);
}

/// The volume each closed shell (514 form 1) of `text` states, in the file's order, from its
/// loops as written: each runs counter-clockwise about its surface's normal, turned where the
/// shell says the face is. Every face is a plane polygon with one loop.
fn stated_volumes(text: &str) -> Vec<f64> {
    let f = read(text, 1 << 30).unwrap();
    let of = |de: &str| f.entities().find(|e| e.de == de.parse().unwrap()).unwrap();
    let at = |s: &str| -> usize { s.parse().unwrap() };
    let mut out = Vec::new();
    for shell in f.entities().filter(|e| e.typ == 514 && e.form == 1) {
        let mut volume = 0.0;
        for k in 0..at(&shell.params[1]) {
            let face = of(&shell.params[2 + 2 * k]);
            assert_eq!(face.params[2], "1", "one loop");
            let run = of(&face.params[4]);
            let ring: Vec<V> = (0..at(&run.params[1]))
                .map(|j| {
                    let edge = &run.params[2 + 5 * j..];
                    let list = of(&edge[1]);
                    let ends = &list.params[2 + 5 * (at(&edge[2]) - 1)..];
                    // (vertex list, index) of the start at 1, of the end at 3.
                    let end = if edge[3] == "1" { 1 } else { 3 };
                    let points = of(&ends[end]);
                    let p = 2 + 3 * (at(&ends[end + 1]) - 1);
                    [0, 1, 2].map(|c| points.params[p + c].replace('D', "E").parse().unwrap())
                })
                .collect();
            let side = if shell.params[3 + 2 * k] == "1" {
                1.0
            } else {
                -1.0
            };
            for j in 0..ring.len() {
                let ([a, b, c], [d, e, g], o) = (ring[j], ring[(j + 1) % ring.len()], ring[0]);
                volume += side
                    * (o[0] * (b * g - c * e) + o[1] * (c * d - a * g) + o[2] * (a * e - b * d))
                    / 6.0;
            }
        }
        out.push(volume);
    }
    out
}

#[test]
fn a_closed_surface_whose_cells_differ_is_written_outward() {
    // The closed surface of the cube [-2, 2]^3 with a solid square bipyramid (32 / 3) inside
    // whose equator lies on its walls: the cells above and below differ, and what the cube's
    // ten faces share is outside it.
    let corners = [
        [-2.0, -2.0, 0.0],
        [2.0, -2.0, 0.0],
        [2.0, 2.0, 0.0],
        [-2.0, 2.0, 0.0],
        [0.0, 0.0, 1.0],
        [0.0, 0.0, -1.0],
    ]
    .map(|[x, y, z]| Point3::new(x, y, z));
    let mut rings = Vec::new();
    for i in 0..4 {
        rings.push([i, (i + 1) % 4, 4]);
        rings.push([(i + 1) % 4, i, 5]);
    }
    let kernel = run(|cx| scx_make::polyhedron(&corners, &rings, cx))
        .unwrap()
        .body;
    let cube = scx_make::block(&at([-2.0; 3]), [mm(4.0); 3], &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    let body = run(|cx| {
        let every = |_: scx_boolean::Membership, _: scx_boolean::Membership| true;
        let rule = scx_boolean::Rule {
            solid: &|m: scx_boolean::Membership| m.bits() & 1 == 1,
            faces: scx_boolean::Faces::Where(&every),
        };
        let merged = scx_boolean::merge(&[&kernel, &cube], cx).unwrap();
        merged.select(&rule, cx).unwrap().body
    });
    let text = write(&body, "Hull");
    let mut volumes = stated_volumes(&text);
    volumes.sort_by(f64::total_cmp);
    assert_eq!(volumes.len(), 2);
    close(volumes[0], 32.0 / 3.0, 1e-9);
    close(volumes[1], 64.0, 1e-9);
    let opts = ReadOptions::default().reading_closed_models(ClosedModels::Surfaces);
    let (imp, _) = run(|cx| import(&text, &opts, cx)).unwrap();
    assert!(imp.unbuilt.is_empty(), "{:?}", imp.unbuilt);
    for b in &imp.built {
        let turned = |n: &scx_step::Note| matches!(n, scx_step::Note::TurnedShell { .. });
        assert!(!b.notes.iter().any(turned), "{:?}", b.notes);
    }
}

/// Every control point of the curves (126) and surfaces (128) of `text`, all of two points a
/// side and of degree 1, and its vertices (502).
fn control_points(text: &str) -> (Vec<V>, Vec<V>, Vec<V>) {
    let (mut curves, mut surfaces, mut vertices) = (Vec::new(), Vec::new(), Vec::new());
    for e in read(text, 1 << 30).unwrap().entities() {
        // Past the type: the counts and flags, the knots and the weights come first.
        let (to, from, count) = match e.typ {
            126 => (&mut curves, 1 + 6 + 4 + 2, 2),
            128 => (&mut surfaces, 1 + 9 + 8 + 4, 4),
            502 => (&mut vertices, 1 + 1, e.params[1].parse().unwrap()),
            _ => continue,
        };
        let at = |i: usize| e.params[from + i].replace('D', "E").parse::<f64>().unwrap();
        to.extend((0..count).map(|k| [0, 1, 2].map(|i| at(3 * k + i))));
    }
    (curves, surfaces, vertices)
}

/// A spline of so little weight that the kernel's points, made of the products with it, are off
/// its control points by more than the resolution the file states: its file has the control
/// points the kernel's points are of. A flat square one corner of whose net is above it, and a
/// block with a spline edge.
#[test]
fn a_spline_of_little_weight_is_written_where_the_body_has_it() {
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_nurbs_surface::{Net, NurbsSurface};
    use std::sync::Arc;

    // 2^-1060 keeps a coordinate to 2^-14 mm. At 2^35 mm along x, 3e-5 mm is four roundings; the
    // reader takes no body that far out, so there the file alone is looked at. The last is of an
    // ordinary weight, whose one rounding there is more than the file states (t2, 1307Q).
    let light = f64::from_bits(1 << 14);
    let far = (1_u64 << 35) as f64;
    for (x, by, height, weight) in [
        (0.0, 0.0, 2e-5, light),
        (0.0, 0.0, -3e-5, light),
        (0.0, 0.0, 0.0, light),
        (far, 0.0, 2e-5, light),
        (far, 0.0, -3e-5, light),
        (far, 1.0 / 65536.0, 0.0, light),
        (19241453486.080006, -1.0 / 262144.0, 0.0, 0.9),
    ] {
        let knots = |a: f64, b: f64| KnotVector::new(1, vec![a, a, b, b]).unwrap();
        // `nurbs_sheet` makes no sheet of the ordinary weight that far out.
        let sheet = (weight == light).then(|| {
            let net = [
                [x, 0.0, 0.0],
                [x, 10.0, 0.0],
                [x + 10.0, 0.0, 0.0],
                [x + 10.0 + by, 10.0, height],
            ];
            let points = Net::new(2, 2, net.to_vec()).unwrap();
            let weights = Net::new(2, 2, vec![weight; 4]).unwrap();
            let one = || knots(0.0, 1.0);
            let s = NurbsSurface::new(one(), one(), points, Some(weights)).unwrap();
            run(|cx| scx_make::nurbs_sheet(s, None, cx)).unwrap().body
        });

        let block = block([x, 0.0, 0.0], [5.0; 3]);
        let on = |p: Point3| p.y == 0.0 && p.z == 0.0;
        let mut edges = block.edges();
        let edge = edges.find(|e| on(e.start().point()) && on(e.end().point()));
        let edge = edge.unwrap();
        let scx_brep::EdgeShape::Curve { interval, .. } = edge.geometry().shape else {
            panic!("no curve")
        };
        let ends = [edge.start(), edge.end()].map(|v| [v.point().x + by, 0.0, height]);
        let over = knots(interval.min(), interval.max());
        let spline = NurbsCurve::new(over, ends.to_vec(), Some(vec![weight; 2])).unwrap();
        let curve = scx_curve::Curve::Nurbs(Arc::new(spline));
        let mut draft = block.edit();
        draft.attach_curve(edge.id(), curve, interval).unwrap();
        let solid = draft.finish(&doc()).unwrap().0;

        let sheet = sheet.iter().map(|b| (b, [4, 1]));
        for (body, splines) in sheet.chain([(&solid, [1, 0])]) {
            let text = write(body, "Light");
            let says = read(&text, 1 << 30).unwrap().global.resolution;
            let (curves, surfaces, vertices) = control_points(&text);
            assert_eq!([curves.len() / 2, surfaces.len() / 4], splines);
            for p in curves.iter().chain(&surfaces) {
                let off = |v: &V| (0..3).map(|i| (p[i] - v[i]).abs()).fold(0.0, f64::max);
                let off = vertices.iter().map(off).fold(f64::INFINITY, f64::min);
                assert!(off <= says, "{x} {by} {height}: {off} mm, {says} stated");
            }
            if x == 0.0 {
                let back = import_text(&text);
                assert_eq!(back.len(), 1);
                close(surface_area(&back[0].1), surface_area(body), 1e-9);
            }
        }
    }
}

/// The first and the last control point of each rational curve of the STEP file `text`, with the
/// weights the same entity gives, in its order.
fn weighted_ends(text: &str) -> Vec<([V; 2], Vec<f64>)> {
    let entity = |id: &str| -> &str {
        let from = text.find(&format!("\n{id}=")).expect("a listed point");
        text[from..].split(';').next().unwrap()
    };
    let list = |e: &str, before: &str| -> Vec<String> {
        let from = e.find(before).expect(before) + before.len();
        let inner = e[from..].split(')').next().unwrap();
        inner.split(',').map(|x| x.trim().to_owned()).collect()
    };
    let numbers = |of: Vec<String>| -> Vec<f64> { of.iter().map(|x| x.parse().unwrap()).collect() };
    text.split(';')
        .filter(|e| e.contains("RATIONAL_B_SPLINE_CURVE("))
        .map(|e| {
            let poles = list(e, "B_SPLINE_CURVE(2,(");
            let at = |id: &String| -> V {
                numbers(list(entity(id), "CARTESIAN_POINT('',("))
                    .try_into()
                    .unwrap()
            };
            let ends = [at(&poles[0]), at(&poles[poles.len() - 1])];
            (ends, numbers(list(e, "RATIONAL_B_SPLINE_CURVE((")))
        })
        .collect()
}

/// A B-spline trim piece that misses its corner by a hundredth of a millimetre is made to end
/// there as a line is, whichever end of it misses and whichever way round the file writes it: a
/// rational piece keeps its weights, and the box is one solid of its own volume. A piece half a
/// millimetre short is not moved: the gap stays open and is counted.
#[test]
fn a_spline_trim_piece_is_closed_onto_its_corner() {
    // The straight edge as a rational quadratic, each of its weights another: 2 at the origin,
    // whichever end the piece begins at.
    let conic = |f: &mut Iges, a: V, b: V| {
        let mid: V = std::array::from_fn(|k| 0.5 * (a[k] + b[k]));
        let mut q: Vec<String> = ["2", "2", "1", "0", "0", "0"].map(str::to_owned).to_vec();
        q.extend(Iges::reals(&[0.0, 0.0, 0.0, 1.0, 1.0, 1.0]));
        let weights = if a[1] < b[1] {
            [2.0, 3.0, 5.0]
        } else {
            [5.0, 3.0, 2.0]
        };
        q.extend(Iges::reals(&weights));
        q.extend(Iges::reals(&[a, mid, b].concat()));
        q.extend(Iges::reals(&[0.0, 1.0, 0.0, 0.0, 1.0]));
        f.add(126, 0, 0, &q)
    };
    // The way round of the piece in the first of its two faces, and in the second.
    for turned in [[false, false], [true, false], [false, true], [true, true]] {
        for (gap, whole) in [(0.0, true), (0.01, true), (0.5, false)] {
            let mut f = Iges::default();
            let mut k = 0;
            trimmed_box_with(&mut f, 0.0, gap, &mut |f, a, b| {
                k += 1;
                if turned[k - 1] {
                    conic(f, b, a)
                } else {
                    conic(f, a, b)
                }
            });
            assert_eq!(k, 2, "the edge is in two faces");
            let what = format!("turned {turned:?}, {gap} short");
            let (imp, tr) = import_all(&f.text());
            assert!(tr.skipped.is_empty(), "{what}: {:?}", tr.skipped);
            let bodies: Vec<&Brep> = imp.built.iter().map(|b| &b.body).collect();
            if whole {
                assert_eq!(tr.open_gaps, 0, "{what}");
                assert_eq!(bodies.len(), 1, "{what}");
                close(vol(bodies[0]), 6000.0, 1e-9);
                close(surface_area(bodies[0]), 2200.0, 1e-9);
                let text = scx_p21::write(&tr.exchange).unwrap();
                let kept = weighted_ends(&text);
                assert!(!kept.is_empty(), "{what}: no rational piece");
                for (ends, weights) in kept {
                    // the end at the origin has the weight 2, the one at the corner 5
                    let (along, of) = if ends[0][1] < ends[1][1] {
                        ([0.0, 20.0], [2.0, 3.0, 5.0])
                    } else {
                        ([20.0, 0.0], [5.0, 3.0, 2.0])
                    };
                    assert_eq!(weights, of, "{what}: the weights from {ends:?}");
                    for (p, y) in ends.iter().zip(along) {
                        assert_eq!(*p, [0.0, y, 0.0], "{what}");
                    }
                }
            } else {
                let text = scx_p21::write(&tr.exchange).unwrap();
                assert!(!text.contains("CLOSED_SHELL"), "{what}: the gap was closed");
                assert_eq!(tr.open_gaps, 2, "{what}: once in each face");
            }
        }
    }
}

/// A gap the reader leaves open is counted in each face it is in, by the two limits: a tenth of a
/// millimetre, and a twentieth of the shorter piece beside it.
#[test]
fn a_gap_left_open_is_counted() {
    for (gap, open) in [
        (0.0, 0),
        (1e-7, 0),
        (0.05, 0),
        (0.099, 0),
        (0.101, 2),
        (0.5, 2),
        (5.0, 2),
    ] {
        let mut f = Iges::default();
        trimmed_box(&mut f, 0.0, gap);
        let (_, tr) = import_all(&f.text());
        assert_eq!(tr.open_gaps, open, "{gap} short");
    }
    // The same box a hundredth the size. A twentieth is 0.005 beside the side of 0.1 in one face,
    // and just under 0.01 in the other, which up to there still makes the ends one vertex for both.
    for (gap, open) in [(0.004, 0), (0.006, 0), (0.01, 2), (0.05, 2)] {
        let mut f = Iges::default();
        trimmed_box_sized(&mut f, 0.01, 0.0, gap, &mut |f, a, b| f.line(a, b));
        let (_, tr) = import_all(&f.text());
        assert_eq!(tr.open_gaps, open, "{gap} short, small");
    }
}

/// A trim gap at an arc is closed by moving the line it meets, since an arc keeps its ends; where
/// two arcs miss each other neither can be moved, and the gap is counted.
#[test]
fn a_gap_at_an_arc_is_closed_by_a_line_and_else_counted() {
    // the arc of radius 6 from `a` to `b`
    let arc = |f: &mut Iges, a: f64, b: f64| {
        let at = |t: f64| [6.0 * fmath::cos(t), 6.0 * fmath::sin(t)];
        let ([ax, ay], [bx, by]) = (at(a), at(b));
        let reals = Iges::reals(&[0.0, 0.0, 0.0, ax, ay, bx, by]);
        f.add(100, 0, 0, &reals)
    };
    for (gap, open) in [(0.0, 0), (0.01, 1)] {
        let short = gap / 6.0;
        for arcs in [false, true] {
            let mut f = Iges::default();
            let base = f.patch([
                [-9.0, -9.0, 0.0],
                [9.0, -9.0, 0.0],
                [-9.0, 9.0, 0.0],
                [9.0, 9.0, 0.0],
            ]);
            let ring = if arcs {
                vec![arc(&mut f, 0.0, PI - short), arc(&mut f, PI, 2.0 * PI)]
            } else {
                vec![
                    f.line([0.0; 3], [6.0, 0.0, 0.0]),
                    arc(&mut f, 0.0, 0.5 * PI - short),
                    f.line([0.0, 6.0, 0.0], [0.0; 3]),
                ]
            };
            trimmed_144(&mut f, base, &ring);
            let tr = to_step(&read(&f.text(), 1 << 20).unwrap()).unwrap();
            let left = if arcs { open } else { 0 };
            assert_eq!(tr.open_gaps, left, "{gap} short, two arcs: {arcs}");
            if !arcs {
                // the sector the arc bounds
                let (area, _) = one_face_area(&f, "2,2HMM");
                close(area, 18.0 * (0.5 * PI - short), 1e-6);
            }
        }
    }
}

/// A curved piece is closed with its own start at the piece before it and its own end at the piece
/// after it, whichever way round the file writes it: a cubic, not the same read backwards, bounds
/// the closed form's area. Its lines come first, so the corners are theirs.
#[test]
fn a_curved_spline_piece_is_closed_at_its_own_ends() {
    let points = [[10.0, 0.0], [10.0, 4.0], [3.0, 9.0], [0.0, 8.0]];
    let cross = |i: usize, j: usize| {
        let ([ax, ay], [bx, by]): ([f64; 2], [f64; 2]) = (points[i], points[j]);
        ax * by - ay * bx
    };
    // half the integral of `x dy - y dx` along the cubic; the two lines run through the origin
    let near = 6.0 * (cross(0, 1) + cross(2, 3)) + 3.0 * (cross(0, 2) + cross(1, 2) + cross(1, 3));
    let area = (near + cross(0, 3)) / 20.0;
    for short in [[0.0, 0.0], [0.01, 0.0], [0.0, 0.01], [0.01, 0.01]] {
        for turned in [false, true] {
            let mut f = Iges::default();
            let base = f.patch([
                [-1.0, -1.0, 0.0],
                [12.0, -1.0, 0.0],
                [-1.0, 12.0, 0.0],
                [12.0, 12.0, 0.0],
            ]);
            let mut q: Vec<V> = points.map(|[x, y]| [x, y, 0.0]).to_vec();
            q[0][1] += short[0];
            q[3][0] += short[1];
            if turned {
                q.reverse();
            }
            let mut c: Vec<String> = ["3", "3", "1", "0", "1", "0"].map(str::to_owned).to_vec();
            c.extend(Iges::reals(&[0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]));
            // equal weights, which the ends keep when they are moved
            c.extend(Iges::reals(&[2.0; 4]));
            c.extend(Iges::reals(&q.concat()));
            c.extend(Iges::reals(&[0.0, 1.0, 0.0, 0.0, 1.0]));
            let ring = [
                f.line([0.0, 8.0, 0.0], [0.0; 3]),
                f.line([0.0; 3], [10.0, 0.0, 0.0]),
                f.add(126, 0, 0, &c),
            ];
            trimmed_144(&mut f, base, &ring);
            let (got, _) = one_face_area(&f, "2,2HMM");
            assert!(
                (got - area).abs() < 1e-7,
                "{short:?}, turned {turned}: {got}, not {area}"
            );
        }
    }
}

/// `surface` trimmed (144) by one curve on it (142) made of `ring`.
fn trimmed_144(f: &mut Iges, surface: i64, ring: &[i64]) {
    let mut c = vec![ring.len().to_string()];
    c.extend(ring.iter().map(i64::to_string));
    let c = f.add(102, 0, 0, &c);
    let on = f.add(142, 0, 0, &[1, surface, 0, c, 2].map(|v| v.to_string()));
    f.add(144, 0, 0, &[surface, 1, 0, on].map(|v| v.to_string()));
}

/// `text` read whole: nothing skipped, no gap left open, one body; its area.
fn one_face_area(f: &Iges, units: &str) -> (f64, Brep) {
    let (imp, tr) = import_all(&f.text_with_units(units, "1.0E-6"));
    assert!(tr.skipped.is_empty(), "{:?}", tr.skipped);
    assert_eq!(
        (tr.open_gaps, imp.unbuilt.len(), imp.built.len()),
        (0, 0, 1)
    );
    let body = imp.built[0].body.clone();
    (surface_area(&body), body)
}

const MM: &str = "2,2HMM";
const INCH: &str = "1,2HIN";

/// The file's units, and the area one of its square units has in square millimetres.
const UNITS: [(&str, f64); 2] = [(MM, 1.0), (INCH, 25.4 * 25.4)];

/// A bounded surface (143) over a boundary (141): the boundary's curves run in their stated
/// sense, 2 for a curve named end to start, whichever of them are (all but one, one, or a
/// composite of two), with or without parameter curves beside them.
#[test]
fn a_bounded_surface_reads_its_boundary_in_each_curves_sense() {
    let c = [
        [0.0; 3],
        [10.0, 0.0, 0.0],
        [10.0, 8.0, 0.0],
        [0.0, 8.0, 0.0],
    ];
    for turned in 0..16_u32 {
        for with_uv in [0, 1, 2] {
            for (units, square) in UNITS {
                let mut f = Iges::default();
                let base = f.patch([c[0], c[1], c[3], c[2]]);
                let uv = f.line([0.0; 3], [1.0, 0.0, 0.0]);
                let mut q = vec![0, 1, base, 4];
                for k in 0..4 {
                    let (a, b) = (c[k], c[(k + 1) % 4]);
                    let back = turned & (1 << k) != 0;
                    let side = if back { f.line(b, a) } else { f.line(a, b) };
                    q.extend([side, if back { 2 } else { 1 }, with_uv]);
                    q.extend(std::iter::repeat_n(uv, with_uv as usize));
                }
                let boundary = f.add(141, 0, 0, &q.iter().map(i64::to_string).collect::<Vec<_>>());
                f.add(143, 0, 0, &[1, base, 1, boundary].map(|v| v.to_string()));
                let (area, _) = one_face_area(&f, units);
                close(area, 80.0 * square, 1e-9);
            }
        }
    }
    // Two sides as one composite curve, named from its end: its pieces run back, last first.
    let mut f = Iges::default();
    let base = f.patch([c[0], c[1], c[3], c[2]]);
    let (one, two) = (f.line(c[2], c[1]), f.line(c[1], c[0]));
    let both = f.add(102, 0, 0, &[2, one, two].map(|v| v.to_string()));
    let (three, four) = (f.line(c[2], c[3]), f.line(c[3], c[0]));
    let q = [0, 1, base, 3, both, 2, 0, three, 1, 0, four, 1, 0];
    let boundary = f.add(141, 0, 0, &q.map(|v: i64| v.to_string()));
    f.add(143, 0, 0, &[1, base, 1, boundary].map(|v| v.to_string()));
    close(one_face_area(&f, MM).0, 80.0, 1e-9);
}

/// A plane given by its equation (108), `a x + b y + c z = d` with a normal of any length: the
/// face lies on it, in the file's units.
#[test]
fn a_plane_by_its_equation_lies_at_its_distance() {
    for (units, square) in UNITS {
        let mm_per = square.sqrt();
        for (n, d) in [
            ([0.0, 0.0, 2.0], 4.0),
            ([0.0, 0.0, -0.5], 1.5),
            ([3.0, 0.0, 4.0], 10.0),
            ([1.0, -2.0, 2.0], 0.0),
        ] {
            let len = f64::sqrt(n.iter().map(|x| x * x).sum());
            let z = n.map(|x: f64| x / len);
            let foot = z.map(|x| x * d / len);
            // Two directions in the plane.
            let u = if z[0].abs() < 0.9 {
                [1.0, 0.0, 0.0]
            } else {
                [0.0, 1.0, 0.0]
            };
            let cross = |a: V, b: V| {
                [
                    a[1] * b[2] - a[2] * b[1],
                    a[2] * b[0] - a[0] * b[2],
                    a[0] * b[1] - a[1] * b[0],
                ]
            };
            let v = cross(z, u);
            let v = v.map(|x| x / f64::sqrt(v.iter().map(|x| x * x).sum()));
            let u = cross(v, z);
            let at =
                |a: f64, b: f64| -> V { std::array::from_fn(|k| foot[k] + a * u[k] + b * v[k]) };
            let c = [at(0.0, 0.0), at(3.0, 0.0), at(3.0, 2.0), at(0.0, 2.0)];
            let mut f = Iges::default();
            let plane = f.add(108, 0, 0, &{
                let mut q = Iges::reals(&[n[0], n[1], n[2], d]);
                q.push("0".into());
                q.extend(Iges::reals(&[0.0; 4]));
                q
            });
            let ring: Vec<i64> = (0..4).map(|k| f.line(c[k], c[(k + 1) % 4])).collect();
            trimmed_144(&mut f, plane, &ring);
            let (area, body) = one_face_area(&f, units);
            close(area, 6.0 * square, 1e-9);
            let face = body.faces().next().unwrap();
            let uv = face.uv_box().unwrap();
            for p in [uv.min(), uv.mid(), uv.max()] {
                let p = face.surface().point(p);
                let off = z[0] * p.x + z[1] * p.y + z[2] * p.z - d / len * mm_per;
                assert!(off.abs() < 1e-9 * mm_per, "{n:?} {d} {units}: {off} off");
            }
        }
    }
}

/// An extrusion (122) of a line, whose end point is where the line's start is carried to, and a
/// line turned about an axis (120): a cylinder's wall and a cone's, half a turn of each. Their
/// areas are the closed forms, in the file's units.
#[test]
fn extruded_and_turned_lines_have_their_closed_form_areas() {
    for (units, square) in UNITS {
        // 10 along x from (1, 2, 3), carried by (0, 3, 4): a rectangle 10 by 5.
        let (a, by) = ([1.0, 2.0, 3.0], [0.0, 3.0, 4.0]);
        let at = |x: f64, k: f64| -> V { [a[0] + x, a[1] + k * by[1], a[2] + k * by[2]] };
        let mut f = Iges::default();
        let line = f.line(at(0.0, 0.0), at(10.0, 0.0));
        let mut q = vec![line.to_string()];
        q.extend(Iges::reals(&at(0.0, 1.0)));
        let wall = f.add(122, 0, 0, &q);
        let ring = [
            f.line(at(0.0, 0.0), at(10.0, 0.0)),
            f.line(at(10.0, 0.0), at(10.0, 1.0)),
            f.line(at(10.0, 1.0), at(0.0, 1.0)),
            f.line(at(0.0, 1.0), at(0.0, 0.0)),
        ];
        trimmed_144(&mut f, wall, &ring);
        close(one_face_area(&f, units).0, 50.0 * square, 1e-9);

        // About z, from (r0, 0, 0) to (r1, 0, 2), over the half turn y >= 0.
        for [r0, r1] in [[1.0, 1.0], [3.0, 1.5], [1.0, 2.5]] {
            let mut f = Iges::default();
            let axis = f.line([0.0; 3], [0.0, 0.0, 1.0]);
            let side = f.line([r0, 0.0, 0.0], [r1, 0.0, 2.0]);
            let mut q = vec![axis.to_string(), side.to_string()];
            q.extend(Iges::reals(&[0.0, PI]));
            let wall = f.add(120, 0, 0, &q);
            let half = |f: &mut Iges, r: f64, z: f64| {
                f.add(100, 0, 0, &Iges::reals(&[z, 0.0, 0.0, r, 0.0, -r, 0.0]))
            };
            let ring = [
                half(&mut f, r0, 0.0),
                f.line([-r0, 0.0, 0.0], [-r1, 0.0, 2.0]),
                half(&mut f, r1, 2.0),
                f.line([r1, 0.0, 2.0], [r0, 0.0, 0.0]),
            ];
            trimmed_144(&mut f, wall, &ring);
            let slant = fmath::hypot(2.0, r1 - r0);
            let (area, _) = one_face_area(&f, units);
            close(area, 0.5 * PI * (r0 + r1) * slant * square, 1e-8);
        }
    }
}

/// An ellipse's arc (104) runs counter-clockwise from its start to its end point: the sector it
/// bounds has the closed form's area, over less than half a turn or more, whichever axis is the
/// longer, and as a circle where they are equal.
#[test]
fn an_ellipse_arc_bounds_its_own_sector() {
    for (units, square) in UNITS {
        for [ra, rb] in [[2.0, 1.0], [1.0, 2.0], [1.5, 1.5]] {
            for [from, sweep] in [
                [0.0, 0.5 * PI],
                [0.4, 1.0],
                [2.0, 1.5 * PI],
                [5.5, 1.2 * PI],
            ] {
                let on = |t: f64| [ra * fmath::cos(t), rb * fmath::sin(t), 0.5];
                let (s, e) = (on(from), on(from + sweep));
                let mut f = Iges::default();
                let base = f.patch(
                    [[-9.0, -9.0], [9.0, -9.0], [-9.0, 9.0], [9.0, 9.0]].map(|[x, y]| [x, y, 0.5]),
                );
                let conic = [1.0 / (ra * ra), 0.0, 1.0 / (rb * rb), 0.0, 0.0, -1.0, 0.5];
                let mut q = Iges::reals(&conic);
                q.extend(Iges::reals(&[s[0], s[1], e[0], e[1]]));
                let o = [0.0, 0.0, 0.5];
                let ring = [f.line(o, s), f.add(104, 1, 0, &q), f.line(e, o)];
                trimmed_144(&mut f, base, &ring);
                let (area, _) = one_face_area(&f, units);
                close(area, 0.5 * ra * rb * sweep * square, 1e-8);
            }
        }
    }
}

/// `m` (rows `[R | t]`) of `p`.
fn mapped(m: &[f64; 12], p: V) -> V {
    [0, 4, 8].map(|r| m[r] * p[0] + m[r + 1] * p[1] + m[r + 2] * p[2] + m[r + 3])
}

/// A sector of the origin's circle or ellipse (semi-axes `ra`, `rb`), from the angle `from` over
/// `sweep`, on a patch: the arc in its own plane, everything placed by `m`, the arc by a 124 of
/// it (or by the chain `m` = `chain[0]` after `chain[1]`).
fn sector(typ: i64, [ra, rb]: [f64; 2], [from, sweep]: [f64; 2], chain: &[[f64; 12]]) -> String {
    let on = |t: f64| [ra * fmath::cos(t), rb * fmath::sin(t), 0.0];
    let place = |q: V| chain.iter().rev().fold(q, |q, m| mapped(m, q));
    let (s, e) = (on(from), on(from + sweep));
    let mut f = Iges::default();
    let base = f.patch(
        [
            [-9.0, -9.0, 0.0],
            [9.0, -9.0, 0.0],
            [-9.0, 9.0, 0.0],
            [9.0, 9.0, 0.0],
        ]
        .map(place),
    );
    let xf = chain
        .iter()
        .fold(0, |outer, m| f.add(124, 0, outer, &Iges::reals(m)));
    let arc = if typ == 100 {
        f.add(
            100,
            0,
            xf,
            &Iges::reals(&[0.0, 0.0, 0.0, s[0], s[1], e[0], e[1]]),
        )
    } else {
        let conic = [1.0 / (ra * ra), 0.0, 1.0 / (rb * rb), 0.0, 0.0, -1.0, 0.0];
        let mut q = Iges::reals(&conic);
        q.extend(Iges::reals(&[s[0], s[1], e[0], e[1]]));
        f.add(104, 1, xf, &q)
    };
    let (o, s, e) = (place([0.0; 3]), place(s), place(e));
    let (out, back) = (f.line(o, s), f.line(e, o));
    let ring = f.add(
        102,
        0,
        0,
        &[
            "3".into(),
            out.to_string(),
            arc.to_string(),
            back.to_string(),
        ],
    );
    let on_face = [
        "1".into(),
        base.to_string(),
        "0".into(),
        ring.to_string(),
        "2".into(),
    ];
    let outer = f.add(142, 0, 0, &on_face);
    f.add(
        144,
        0,
        0,
        &[base.to_string(), "1".into(), "0".into(), outer.to_string()],
    );
    f.text()
}

/// A circle's or an ellipse's arc keeps its own side of the curve under every placement, a
/// mirroring one (a 124 of determinant -1) included: the sector it bounds has the area
/// `ra rb sweep / 2`, less than half a turn or more, not that of the rest of the turn.
#[test]
fn an_arc_placed_by_a_mirror_keeps_its_side() {
    let (c, s) = (0.6, 0.8);
    let placements: [(&str, Vec<[f64; 12]>); 9] = [
        (
            "as it is",
            vec![[1., 0., 0., 0., 0., 1., 0., 0., 0., 0., 1., 0.]],
        ),
        (
            "a turn",
            vec![[c, -s, 0., 3., s, c, 0., -2., 0., 0., 1., 5.]],
        ),
        (
            "a half turn about x",
            vec![[1., 0., 0., 0., 0., -1., 0., 0., 0., 0., -1., 0.]],
        ),
        (
            "a mirror in x",
            vec![[-1., 0., 0., 0., 0., 1., 0., 0., 0., 0., 1., 0.]],
        ),
        (
            "a mirror in y",
            vec![[1., 0., 0., 4., 0., -1., 0., 0., 0., 0., 1., 0.]],
        ),
        (
            "a mirror in the arc's plane",
            vec![[1., 0., 0., 0., 0., 1., 0., 0., 0., 0., -1., 2.]],
        ),
        (
            "through a point",
            vec![[-1., 0., 0., 1., 0., -1., 0., 2., 0., 0., -1., 3.]],
        ),
        (
            "a mirror, tilted",
            vec![[c, 0., s, 1., 0., -1., 0., 2., -s, 0., c, 3.]],
        ),
        (
            "two mirrors",
            vec![
                [-1., 0., 0., 0., 0., 1., 0., 0., 0., 0., 1., 0.],
                [c, s, 0., 0., s, -c, 0., 1., 0., 0., 1., 0.],
            ],
        ),
    ];
    for (name, chain) in &placements {
        for (typ, axes) in [(100, [3.0, 3.0]), (104, [2.0, 1.0]), (104, [1.0, 2.0])] {
            for turn in [
                [0.0, 0.5 * PI],
                [0.4, 1.0],
                [2.0, 1.5 * PI],
                [5.5, 1.2 * PI],
            ] {
                let text = sector(typ, axes, turn, chain);
                let got = imported_area(&text);
                let want = 0.5 * axes[0] * axes[1] * {
                    // the angle the sector's area goes by is the ellipse's own
                    turn[1]
                };
                assert!(
                    (got - want).abs() < 1e-7 * want,
                    "{name}, {typ} {axes:?} {turn:?}: {got}, not {want}"
                );
            }
        }
    }
}
