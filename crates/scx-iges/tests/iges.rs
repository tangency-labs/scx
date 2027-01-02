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

use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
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
        self.text_by("test", units, resolution)
    }
    /// The file as the preprocessor `writer` names itself in it (field 6).
    fn text_by(&self, writer: &str, units: &str, resolution: &str) -> String {
        let mut out = format!("{:<72}S{:>7}\n", "hand-written", 1);
        let g = format!(
            "1H,,1H;,4Htest,4Htest,4Htest,{}H{writer},32,38,6,308,15,4Htest,1.0,{units},1,1.0,\
             15H20261202.000000,{resolution},100.0;",
            writer.len()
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

/// A plate of 2 x 2 inches with a hole of half an inch about its middle, in inches and in millimetres
/// (issue 704): 50.8 x 50.8 less the disc of diameter 12.7, `2453.963130` mm². The hole is two half arcs, and
/// each is written from either of its ends: an arc of the format runs counter-clockwise in its own plane, so the
/// one that runs back is turned over by its placement. Whichever way each of the two runs, and whichever way
/// round the hole goes, it is the same hole.
#[test]
fn a_plate_with_a_hole_in_inches_is_the_one_in_millimetres_whichever_way_its_arcs_run() {
    let want = 50.8 * 50.8 - PI * 12.7 * 12.7 / 4.0;
    close(want, 2453.963130, 1e-9);
    let reals = Iges::reals;
    for (units, inch) in [("1,2HIN", 1.0), ("2,2HMM", 25.4)] {
        for run_back in 0..8_u8 {
            let [lower_back, upper_back, lower_first] = [0, 1, 2].map(|k| run_back >> k & 1 == 1);
            let what = format!("{units}, lower {lower_back}, upper {upper_back}, {lower_first}");
            let mut f = Iges::default();
            let (s, r) = (inch, 0.25 * inch);
            let c = [[-s, -s, 0.0], [s, -s, 0.0], [s, s, 0.0], [-s, s, 0.0]];
            let base = f.patch([c[0], c[1], c[3], c[2]]);
            let sides: Vec<i64> = (0..4).map(|k| f.line(c[k], c[(k + 1) % 4])).collect();
            // A half turn about x: what ran counter-clockwise over the top runs clockwise under it.
            let turned = [1.0, 0.0, 0.0, 0.0, 0.0, -1.0, 0.0, 0.0, 0.0, 0.0, -1.0, 0.0];
            let turned = f.add(124, 0, 0, &reals(&turned));
            // The half from `(from, 0)` over y > 0 (`up`) or y < 0 to `(-from, 0)`.
            let half = |f: &mut Iges, from: f64, up: bool| {
                let placed = if (from > 0.0) == up { 0 } else { turned };
                f.add(
                    100,
                    0,
                    placed,
                    &reals(&[0.0, 0.0, 0.0, from, 0.0, -from, 0.0]),
                )
            };
            // Clockwise the lower half runs from +x to -x, and the upper one back. Each may be written
            // the other way, and either may come first.
            let lower = half(&mut f, if lower_back { -r } else { r }, false);
            let upper = half(&mut f, if upper_back { r } else { -r }, true);
            let halves = if lower_first {
                [lower, upper]
            } else {
                [upper, lower]
            };
            let curve = |f: &mut Iges, pieces: &[i64]| {
                let mut p = vec![pieces.len().to_string()];
                p.extend(pieces.iter().map(i64::to_string));
                let whole = f.add(102, 0, 0, &p);
                let on = [1, base, 0, whole, 2].map(|x| x.to_string());
                f.add(142, 0, 0, &on)
            };
            let (outer, hole) = (curve(&mut f, &sides), curve(&mut f, &halves));
            f.add(144, 0, 0, &[base, 1, 1, outer, hole].map(|x| x.to_string()));
            let text = f.text_with_units(units, "1.0E-6");
            for proofs in [Proofs::Sample, Proofs::Prove] {
                let tr = to_step(&read(&text, 1 << 20).unwrap()).unwrap();
                assert!(tr.skipped.is_empty(), "{what}: {:?}", tr.skipped);
                assert_eq!(tr.open_gaps, 0, "{what}");
                let settings = Settings::new().with_proofs(proofs);
                let (mut scratch, stop) = (Scratch::default(), Stop::new());
                let doc = doc();
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let imp = scx_step::import(&tr.exchange, &ReadOptions::default(), &mut cx).unwrap();
                assert!(imp.unbuilt.is_empty(), "{what}: {:?}", imp.unbuilt);
                assert_eq!(imp.built.len(), 1, "{what}");
                let sheet = &imp.built[0].body;
                assert_eq!(sheet.faces().count(), 1, "{what}");
                close(surface_area(sheet), want, 1e-9);
                let found = &imp.built[0].findings;
                assert!(found.is_clean(), "{what}: {found:?}");
            }
        }
    }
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
    let quarter = [
        0.0, -1.0, 0.0, 100.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0,
    ];
    placed_assembly(form, scale, &quarter)
}

/// [`assembly_file`] with the second instance's transformation `map`.
fn placed_assembly(form: i64, scale: f64, map: &[f64; 12]) -> String {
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
    let rotation = f.add(124, 0, 0, &Iges::reals(map));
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

/// An instance placed by a map that stretches one way as far as it shrinks another keeps its
/// placement: the map's volume scale is 1, whatever the products it is made of come to.
#[test]
fn an_instance_of_an_extreme_stretch_is_placed() {
    for [x, y, z] in [
        [1e110, 1e-110, 1.0],
        [1.0, 1e-110, 1e110],
        [1e-110, 1e110, -1.0],
    ] {
        let map = [x, 0., 0., 0., 0., y, 0., 0., 0., 0., z, 0.];
        let text = placed_assembly(1, 1.0, &map);
        let tr = to_step(&read(&text, 1 << 30).unwrap()).unwrap();
        assert!(tr.skipped.is_empty(), "{map:?}: {:?}", tr.skipped);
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
        for (typ, axes) in [
            (100, [3.0, 3.0]),
            (104, [2.0, 2.0]),
            (104, [2.0, 1.0]),
            (104, [1.0, 2.0]),
        ] {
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

/// A placement that stretches or shears a circle or an ellipse makes another ellipse of it: the
/// sector it bounds has the area of the one it was, as often as the placement makes areas in
/// its plane larger.
#[test]
fn an_arc_placed_by_a_stretch_is_the_stretched_arc() {
    let placements: [(&str, Vec<[f64; 12]>, f64); 8] = [
        (
            "one scale",
            vec![[2., 0., 0., 1., 0., 2., 0., 0., 0., 0., 2., 3.]],
            4.0,
        ),
        (
            "along x",
            vec![[2., 0., 0., 0., 0., 1., 0., 0., 0., 0., 1., 0.]],
            2.0,
        ),
        (
            "along y, a little",
            vec![[1., 0., 0., 0., 0., 1.001, 0., 0., 0., 0., 1., 0.]],
            1.001,
        ),
        (
            "off its plane only",
            vec![[1., 0., 0., 4., 0., 1., 0., 0., 0., 0., 3., 1.]],
            1.0,
        ),
        (
            "sheared in its plane",
            vec![[1., 0.5, 0., 0., 0., 1., 0., 0., 0., 0., 1., 0.]],
            1.0,
        ),
        (
            "sheared out of its plane",
            vec![[1., 0., 0., 0., 0., 1., 0., 0., 0.75, 0., 1., 0.]],
            1.25,
        ),
        (
            "stretched and mirrored",
            vec![[-2., 0., 0., 0., 0., 1., 0., 5., 0., 0., 1., 0.]],
            2.0,
        ),
        (
            "a stretch after a turn",
            vec![
                [1., 0., 0., 0., 0., 3., 0., 0., 0., 0., 1., 0.],
                [0.6, -0.8, 0., 1., 0.8, 0.6, 0., 0., 0., 0., 1., 0.],
            ],
            3.0,
        ),
    ];
    for (name, chain, larger) in &placements {
        for (typ, axes) in [
            (100, [3.0, 3.0]),
            (104, [2.0, 2.0]),
            (104, [2.0, 1.0]),
            (104, [1.0, 2.0]),
        ] {
            for turn in [[0.0, 0.5 * PI], [2.0, 1.5 * PI], [5.5, 1.2 * PI]] {
                let got = imported_area(&sector(typ, axes, turn, chain));
                let want = 0.5 * axes[0] * axes[1] * turn[1] * larger;
                assert!(
                    (got - want).abs() < 1e-6 * want,
                    "{name}, {typ} {axes:?} {turn:?}: {got}, not {want}"
                );
            }
        }
    }
}

/// A 10 mm square of a surface (`plane`: a plane entity) placed by `m`, trimmed by the lines
/// between the placed corners.
fn placed_face(f: &mut Iges, surface: i64, m: &[f64; 12], corners: [V; 4]) {
    let q = corners.map(|p| mapped(m, p));
    let sides = [0, 1, 2, 3].map(|i| f.line(q[i], q[(i + 1) % 4]).to_string());
    let mut ring = vec!["4".to_string()];
    ring.extend(sides);
    let ring = f.add(102, 0, 0, &ring);
    let on = ["1", &surface.to_string(), "0", &ring.to_string(), "2"].map(String::from);
    let outer = f.add(142, 0, 0, &on);
    let face = [&surface.to_string(), "1", "0", &outer.to_string()].map(String::from);
    f.add(144, 0, 0, &face);
}

/// A plane placed by a stretch or a shear is the plane its points go to, which is square to the
/// image of its normal only under a placement that keeps shape.
#[test]
fn a_plane_placed_by_a_stretch_holds_its_points() {
    let corners = [
        [0.0, 0.0, 0.0],
        [10.0, 0.0, 10.0],
        [10.0, 10.0, 10.0],
        [0.0, 10.0, 0.0],
    ];
    for m in [
        [1., 0., 0., 0., 0., 1., 0., 0., 0., 0., 1., 0.],
        [2., 0., 0., 1., 0., 1., 0., 0., 0., 0., 1., 0.],
        [1., 0., 0., 0., 0., 1., 0., 0., 0., 0., 3., -2.],
        [1., 0.5, 0., 0., 0., 1., 0.25, 0., 0., 0., 1., 0.],
        [-2., 0., 0., 0., 0., 1., 0., 0., 0., 0., 1., 4.],
    ] {
        for typ in [108, 190] {
            let mut f = Iges::default();
            let xf = f.add(124, 0, 0, &Iges::reals(&m));
            // the plane x = z
            let plane = if typ == 108 {
                let mut q = Iges::reals(&[1.0, 0.0, -1.0, 0.0]);
                q.push("0".into());
                q.extend(Iges::reals(&[0.0, 0.0, 0.0, 0.0]));
                f.add(108, 0, xf, &q)
            } else {
                let at = f.add(116, 0, 0, &Iges::reals(&[0.0, 0.0, 0.0]));
                let up = f.add(123, 0, 0, &Iges::reals(&[1.0, 0.0, -1.0]));
                f.add(190, 0, xf, &[at.to_string(), up.to_string()])
            };
            placed_face(&mut f, plane, &m, corners);
            let q = corners.map(|p| mapped(&m, p));
            let [u, v] = [q[1], q[3]].map(|p| [p[0] - q[0][0], p[1] - q[0][1], p[2] - q[0][2]]);
            let c = [
                u[1] * v[2] - u[2] * v[1],
                u[2] * v[0] - u[0] * v[2],
                u[0] * v[1] - u[1] * v[0],
            ];
            let want = c.iter().map(|x| x * x).sum::<f64>().sqrt();
            let got = imported_area(&f.text());
            assert!(
                (got - want).abs() < 1e-7 * want,
                "{typ} {m:?}: {got}, not {want}"
            );
        }
    }
}

/// A surface given by its radii or by a turn has no such form once stretched: it is refused by
/// name, not read with a radius between the ones it has.
#[test]
fn a_round_surface_placed_by_a_stretch_is_refused() {
    let turn = [0.6, -0.8, 0., 1., 0.8, 0.6, 0., 0., 0., 0., 1., 0.];
    // off by 6e-7 of any length, more than its digits or single precision explain, but under the
    // tolerance of 1e-5 mm at the small radii
    let rounded = [
        0.6,
        -0.800_000_4,
        0.,
        1.,
        0.799_999_6,
        0.6,
        0.,
        0.,
        0.,
        0.,
        1.,
        0.,
    ];
    let one_scale = [2., 0., 0., 0., 0., 2., 0., 0., 0., 0., 2., 0.];
    let stretch = [2., 0., 0., 0., 0., 1., 0., 0., 0., 0., 1., 0.];
    let shear = [1., 0.1, 0., 0., 0., 1., 0., 0., 0., 0., 1., 0.];
    let flat = [1., 0., 0., 0., 0., 1., 0., 0., 0., 0., 0., 0.];
    for (m, size, kept) in [
        (turn, 1.0, true),
        (turn, 1e5, true),
        (rounded, 1.0, true),
        (rounded, 1e5, false),
        (one_scale, 1.0, true),
        (stretch, 1.0, false),
        (shear, 1.0, false),
        (flat, 1.0, false),
    ] {
        for typ in [192, 194, 196, 198, 120] {
            let mut f = Iges::default();
            let xf = f.add(124, 0, 0, &Iges::reals(&m));
            let at = f.add(116, 0, 0, &Iges::reals(&[0.0, 0.0, 0.0])).to_string();
            let up = f.add(123, 0, 0, &Iges::reals(&[0.0, 0.0, 1.0])).to_string();
            let radii = |r: &[f64]| Iges::reals(&r.iter().map(|x| x * size).collect::<Vec<_>>());
            let q = match typ {
                192 => [vec![at, up], radii(&[3.0])].concat(),
                194 => [vec![at, up], radii(&[3.0]), Iges::reals(&[30.0])].concat(),
                196 => [vec![at], radii(&[3.0])].concat(),
                198 => [vec![at, up], radii(&[5.0, 2.0])].concat(),
                _ => {
                    let axis = f.line([0.0; 3], [0.0, 0.0, 1.0]).to_string();
                    let side = f
                        .line([3.0 * size, 0.0, 0.0], [3.0 * size, 0.0, 5.0])
                        .to_string();
                    [vec![axis, side], Iges::reals(&[0.0, 6.0])].concat()
                }
            };
            let surface = f.add(typ, 0, xf, &q);
            let square = [
                [3.0 * size, 0.0, 0.0],
                [3.0 * size, 0.0, 5.0],
                [3.0 * size, 0.0, 5.0],
                [3.0 * size, 0.0, 0.0],
            ];
            placed_face(&mut f, surface, &m, square);
            // by its name and its entity: the line it is trimmed by here bounds no face
            let said = match read(&f.text(), 1 << 20).and_then(|g| to_step(&g)) {
                Ok(tr) => tr.skipped,
                Err(e) => vec![e],
            };
            let named = said.iter().any(|e| {
                e.name() == "iges_degenerate"
                    && format!("{e:?}").contains(&format!("de: {surface},"))
            });
            assert_eq!(!named, kept, "{typ} {m:?}, size {size}: {said:?}");
        }
    }
}

/// A solid with a void keeps it under a placement or is refused: a round void that is stretched
/// has no form here, and the solid without it would hold more than the file's.
#[test]
fn a_solid_is_not_read_without_its_void() {
    let made = |void: &Brep| {
        let cube = run(|cx| scx_make::block(&at([-5.0; 3]), [mm(10.0); 3], cx))
            .unwrap()
            .body;
        run(|cx| scx_boolean::boolean(&cube, void, scx_boolean::BooleanOp::Subtract, cx))
            .unwrap()
            .body
    };
    let ball = run(|cx| scx_make::sphere(&at([0.0; 3]), mm(2.0), cx))
        .unwrap()
        .body;
    let can = run(|cx| scx_make::cylinder(&at([0.0; 3]), mm(2.0), mm(3.0), cx))
        .unwrap()
        .body;
    let cell = run(|cx| scx_make::block(&at([-1.0; 3]), [mm(2.0); 3], cx))
        .unwrap()
        .body;
    let one_scale = [2., 0., 0., 1., 0., 2., 0., 0., 0., 0., 2., 0.];
    let mirror = [-1., 0., 0., 0., 0., 1., 0., 0., 0., 0., 1., 0.];
    let stretch = [2., 0., 0., 0., 0., 1., 0., 0., 0., 0., 1., 0.];
    for (name, void, holds) in [
        ("ball", ball, 32.0 * PI / 3.0),
        ("can", can, 12.0 * PI),
        ("cell", cell, 8.0),
    ] {
        let text = write(&made(&void), "Hollow");
        for (m, grows) in [(one_scale, 8.0), (mirror, 1.0), (stretch, 2.0)] {
            let what = format!("{name} {m:?}");
            let mut f = entities_of(&text);
            let xf = f.add(124, 0, 0, &Iges::reals(&m));
            let solid = f.ents.iter_mut().find(|e| e.0 == 186).unwrap();
            assert_eq!(solid.2, 0, "{what}");
            solid.2 = xf;
            if grows == 2.0 && name != "cell" {
                let said = match read(&f.text(), 1 << 30).and_then(|g| to_step(&g)) {
                    Ok(tr) => {
                        let text = scx_p21::write(&tr.exchange).unwrap();
                        let solid = ["SOLID_BREP", "BREP_WITH_VOIDS"].map(|s| text.contains(s));
                        assert_eq!(solid, [false; 2], "{what}: a solid is left");
                        tr.skipped
                    }
                    Err(e) => vec![e],
                };
                let named = said.iter().any(|e| e.name() == "iges_degenerate");
                assert!(named, "{what}: {said:?}");
            } else {
                let (imp, tr) = import_all(&f.text());
                assert!(tr.skipped.is_empty(), "{what}: {:?}", tr.skipped);
                assert_eq!(imp.built.len(), 1, "{what}");
                close(vol(&imp.built[0].body), grows * (1000.0 - holds), 1e-9);
            }
        }
    }
}

/// An arc stretched by its own placement turns to the surface its ellipse sweeps, not to the
/// torus or sphere of a circle: a quarter turn of it has the area `PI / 2` times its distance
/// from the axis taken along it. A slight stretch counts as well where the arc is large: by nine
/// parts in a hundred thousand, one of a metre is off its circle by 0.09 mm.
#[test]
fn a_stretched_arc_turned_about_an_axis_is_not_a_torus() {
    for (size, stretch, middle, [from, to]) in [
        (1.0, 1.0, 4.0, [-0.5, 1.0]),
        (1.0, 1.0, 0.0, [0.2, 1.0]),
        (1.0, 2.0, 4.0, [-0.5, 1.0]),
        (1.0, 0.5, 4.0, [-0.5, 1.0]),
        (1.0, 2.0, 0.0, [0.2, 1.0]),
        (1000.0, 1.0, 4.0, [-0.5, 1.0]),
        (1000.0, 1.00009, 4.0, [-0.5, 1.0]),
        (1000.0, 1.00009, 0.0, [0.2, 1.0]),
    ] {
        let what = format!("{size} {stretch} {middle} {from} {to}");
        let mut f = Iges::default();
        // the definition plane's u goes out from the axis, its v up; a quarter turn further
        let first = [stretch, 0., 0., 0., 0., 0., -1., 0., 0., 1., 0., 0.];
        let last = [0., 0., 1., 0., stretch, 0., 0., 0., 0., 1., 0., 0.];
        let arc = {
            let (a, b) = (fmath::sin_cos(from), fmath::sin_cos(to));
            let at = [0.0, middle, 0.0, middle + a.1, a.0, middle + b.1, b.0];
            Iges::reals(&at.map(|x| size * x))
        };
        let [near, far] = [first, last].map(|m| {
            let xf = f.add(124, 0, 0, &Iges::reals(&m));
            f.add(100, 0, xf, &arc)
        });
        let [low, high] = [from, to].map(|t| {
            let (s, c) = fmath::sin_cos(t);
            let r = size * stretch * (middle + c);
            f.add(
                100,
                0,
                0,
                &Iges::reals(&[size * s, 0.0, 0.0, r, 0.0, 0.0, r]),
            )
        });
        let axis = f.line([0.0; 3], [0.0, 0.0, 1.0]);
        let mut turned = vec![axis.to_string(), near.to_string()];
        turned.extend(Iges::reals(&[0.0, 0.5 * PI]));
        let surface = f.add(120, 0, 0, &turned).to_string();
        let ring = [
            "4".into(),
            near.to_string(),
            high.to_string(),
            far.to_string(),
            low.to_string(),
        ];
        let ring = f.add(102, 0, 0, &ring).to_string();
        let on = ["1", &surface, "0", &ring, "2"].map(String::from);
        let outer = f.add(142, 0, 0, &on).to_string();
        f.add(144, 0, 0, &[&surface, "1", "0", &outer].map(String::from));

        let n = 4000;
        let step = (to - from) / f64::from(n);
        let along: f64 = (0..n)
            .map(|k| {
                let (s, c) = fmath::sin_cos(from + (f64::from(k) + 0.5) * step);
                stretch * (middle + c) * (stretch * stretch * s * s + c * c).sqrt() * step
            })
            .sum();
        let (imp, tr) = import_all(&f.text());
        assert!(tr.skipped.is_empty(), "{what}: {:?}", tr.skipped);
        let got: f64 = imp.built.iter().map(|b| surface_area(&b.body)).sum();
        let want = 0.5 * PI * size * size * along;
        assert!(
            (got - want).abs() < 1e-6 * want,
            "{what}: {got}, not {want}"
        );
        let step = scx_p21::write(&tr.exchange).unwrap();
        let round = step.contains("TOROIDAL_SURFACE") || step.contains("SPHERICAL_SURFACE");
        assert_eq!(round, stretch == 1.0, "{what}");
    }
}

/// A plane is placed by a scale or a stretch of any size, on the side its normal is carried to:
/// neither the square of a scale nor its cube need be a number.
#[test]
fn a_plane_placed_by_an_extreme_scale_is_not_degenerate() {
    let point = |text: &str, from: &str, at: usize| -> String {
        let start = text.find(from).expect(from) + from.len();
        let list = text[start..].split([')', ';']).next().unwrap();
        list.split(',').nth(at).unwrap().trim().to_owned()
    };
    let flat = |[x, y, z]: [f64; 3]| [x, 0., 0., 0., y, 0., 0., 0., z];
    for (m, up) in [
        (flat([1e80; 3]), 1.0),
        (flat([1e-90; 3]), 1.0),
        (flat([1e110; 3]), 1.0),
        (flat([1e-110; 3]), 1.0),
        (flat([-1e80; 3]), -1.0),
        (flat([-1e-90; 3]), -1.0),
        (flat([-1e110; 3]), -1.0),
        (flat([-1e-110; 3]), -1.0),
        (flat([1e160, 1.0, 1.0]), 1.0),
        (flat([1e-170, 1.0, 1.0]), 1.0),
        (flat([-1e160, 1.0, 1.0]), 1.0),
        (flat([1.0, 1e-170, -1.0]), -1.0),
        // axes whose images are far from square, and of sizes far apart
        ([1e80, 1e80, 1e80, 0., 1e-90, 0., 0., 0., 1e-90], 1.0),
        ([1e80, 1e80, 1e80, 0., 1e-90, 0., 0., 0., -1e-90], -1.0),
        ([1e-90, 0., 0., 1e80, 1e-90, 0., 0., 0., -1.0], -1.0),
        (flat([1e110, 1e-110, -1.0]), -1.0),
    ] {
        for typ in [108, 190] {
            let mut f = Iges::default();
            let [a, b, c, d, e, g, h, i, j] = m;
            let m = [a, b, c, 0., d, e, g, 0., h, i, j, 0.];
            let xf = f.add(124, 0, 0, &Iges::reals(&m));
            let plane = if typ == 108 {
                f.add(
                    108,
                    0,
                    xf,
                    &Iges::reals(&[0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]),
                )
            } else {
                let o = f.add(116, 0, 0, &Iges::reals(&[0.0, 0.0, 0.0]));
                let up = f.add(123, 0, 0, &Iges::reals(&[0.0, 0.0, 1.0]));
                f.add(190, 0, xf, &[o.to_string(), up.to_string()])
            };
            let unplaced = [1., 0., 0., 0., 0., 1., 0., 0., 0., 0., 1., 0.];
            let corners = [[0.0; 3], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]];
            placed_face(&mut f, plane, &unplaced, corners);
            let tr = to_step(&read(&f.text(), 1 << 20).unwrap()).unwrap();
            let what = format!("{typ} {m:?}");
            assert!(tr.skipped.is_empty(), "{what}: {:?}", tr.skipped);
            let text = scx_p21::write(&tr.exchange).unwrap();
            let axes = point(&text, "=PLANE('',", 0);
            let normal = point(&text, &format!("\n{axes}=AXIS2_PLACEMENT_3D('',"), 1);
            let along = format!("\n{normal}=DIRECTION('',(");
            let got: f64 = point(&text, &along, 2).parse().unwrap();
            assert_eq!(got, up, "{what}");
        }
    }
}

/// An arc stretched by a scale whose cube is no number is not taken for a circle: the file is
/// read, with the arc as a spline or the face left out by its name.
#[test]
fn an_arc_under_an_extreme_stretch_is_no_circle() {
    for k in [1e110, 1e160, 1e300, 1e-110] {
        let mut f = Iges::default();
        let xf = [2.0 * k, 0., 0., 0., 0., k, 0., 0., 0., 0., k, 0.];
        let xf = f.add(124, 0, 0, &Iges::reals(&xf));
        let arc = Iges::reals(&[0.0, 0.0, 0.0, 1.0, 0.0, -1.0, 0.0]);
        let arc = f.add(100, 0, xf, &arc).to_string();
        let back = f
            .line([-2.0 * k, 0.0, 0.0], [2.0 * k, 0.0, 0.0])
            .to_string();
        let up = [0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0];
        let plane = f.add(108, 0, 0, &Iges::reals(&up)).to_string();
        let ring = f.add(102, 0, 0, &["2".into(), arc, back]).to_string();
        let on = ["1", &plane, "0", &ring, "2"].map(String::from);
        let outer = f.add(142, 0, 0, &on).to_string();
        f.add(144, 0, 0, &[&plane, "1", "0", &outer].map(String::from));
        match to_step(&read(&f.text(), 1 << 20).unwrap()) {
            Ok(tr) => {
                let text = scx_p21::write(&tr.exchange).unwrap_or_else(|e| panic!("{k}: {e:?}"));
                assert!(!text.contains("CIRCLE("), "{k}");
                let spline = text.contains("B_SPLINE_CURVE");
                assert!(spline || !tr.skipped.is_empty(), "{k}");
            }
            Err(e) => assert!(e.name().starts_with("iges_"), "{k}: {e:?}"),
        }
    }
}

/// Of a file's two solids the one whose void is not read is left out by name, with nothing of it
/// in the parts; the other is read as if it were alone.
#[test]
fn a_solid_left_out_for_its_void_leaves_the_others() {
    let cube = run(|cx| scx_make::block(&at([-5.0; 3]), [mm(10.0); 3], cx))
        .unwrap()
        .body;
    let ball = run(|cx| scx_make::sphere(&at([0.0; 3]), mm(2.0), cx))
        .unwrap()
        .body;
    let hollow = run(|cx| scx_boolean::boolean(&cube, &ball, scx_boolean::BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let mut f = entities_of(&write(&hollow, "Hollow"));
    let stretch = [2., 0., 0., 0., 0., 1., 0., 0., 0., 0., 1., 0.];
    let xf = f.add(124, 0, 0, &Iges::reals(&stretch));
    let solid = f.ents.iter_mut().find(|e| e.0 == 186).unwrap();
    solid.2 = xf;
    let outer = solid.3.split(',').nth(1).unwrap().to_owned();
    f.add(186, 0, 0, &[outer, "1".into(), "0".into()]);
    let (imp, tr) = import_all(&f.text());
    assert!(!tr.skipped.is_empty());
    assert_eq!(imp.built.len(), 1);
    close(vol(&imp.built[0].body), 1000.0, 1e-9);
}

/// Every void a solid lists is read, however many it says it has: one past the ten thousandth
/// that is not there leaves the solid out as any other does.
#[test]
fn the_last_of_many_voids_is_read_too() {
    let [cube, cell] = [10.0, 2.0].map(|side| {
        run(|cx| scx_make::block(&at([-0.5 * side; 3]), [mm(side); 3], cx))
            .unwrap()
            .body
    });
    let hollow = run(|cx| scx_boolean::boolean(&cube, &cell, scx_boolean::BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let mut f = entities_of(&write(&hollow, "Hollow"));
    let solid = f.ents.iter_mut().find(|e| e.0 == 186).unwrap();
    let own: Vec<&str> = solid.3.trim_end_matches(';').split(',').collect();
    let mut listed = vec![own[0], own[1], own[2], "10001"];
    listed.extend([own[4], own[5]].iter().cycle().take(20_000));
    listed.extend(["999999", "1;"]);
    solid.3 = listed.join(",");
    let left = match read(&f.text(), 1 << 30).and_then(|g| to_step(&g)) {
        Ok(tr) => scx_p21::write(&tr.exchange)
            .unwrap()
            .contains("BREP_WITH_VOIDS"),
        Err(_) => false,
    };
    assert!(!left, "a solid without its last void");
}

/// A cube of 10 with a cell of 2 in it, as written.
fn hollow_cube() -> Iges {
    let [cube, cell] = [10.0, 2.0].map(|side| {
        run(|cx| scx_make::block(&at([-0.5 * side; 3]), [mm(side); 3], cx))
            .unwrap()
            .body
    });
    let hollow = run(|cx| scx_boolean::boolean(&cube, &cell, scx_boolean::BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    entities_of(&write(&hollow, "Hollow"))
}

/// The parameters of entity `de`, its type first.
fn fields(f: &Iges, de: usize) -> Vec<String> {
    let params = f.ents[(de - 1) / 2].3.trim_end_matches(';');
    params.split(',').map(str::to_owned).collect()
}

/// The solid of [`hollow_cube`], its void, and the void's first face.
fn hollow_parts(f: &Iges) -> [usize; 3] {
    let solid = 2 * f.ents.iter().position(|e| e.0 == 186).unwrap() + 1;
    let void: usize = fields(f, solid)[4].parse().unwrap();
    [solid, void, fields(f, void)[2].parse().unwrap()]
}

/// What the file of `f` is refused by, where nothing of it is read: no solid, and no shell of a
/// refused solid as a body of its own.
fn refused_whole(f: &Iges, what: &str) -> Vec<IgesError> {
    match read(&f.text(), 1 << 30).and_then(|g| to_step(&g)) {
        Ok(tr) => {
            let text = scx_p21::write(&tr.exchange).unwrap();
            for of in ["SOLID_BREP", "BREP_WITH_VOIDS", "SURFACE_MODEL"] {
                assert!(!text.contains(of), "{what}: {of} is left");
            }
            tr.skipped
        }
        Err(e) => vec![e],
    }
}

/// A solid whose count of voids counts none, or whose list ends before it, is refused by name, and
/// its void is not a body beside it.
#[test]
fn a_solid_whose_list_of_voids_is_broken_is_refused() {
    for (count, name) in [
        ("-1", "iges_count"),
        ("4294967297", "iges_count"),
        ("1.5", "iges_number"),
        ("2", "iges_missing"),
    ] {
        let mut f = hollow_cube();
        let [solid, ..] = hollow_parts(&f);
        let mut own = fields(&f, solid);
        // its outer shell and one void, and no property after them
        own.truncate(6);
        own[3] = count.to_owned();
        f.ents[(solid - 1) / 2].3 = own.join(",") + ";";
        let said = refused_whole(&f, count);
        let of = format!("de: {solid},");
        let named = |e: &IgesError| e.name() == name && format!("{e:?}").contains(&of);
        assert!(said.iter().any(named), "{count}: {said:?}");
    }
}

/// A face of a void with a loop that is none, or whose lists are broken, costs the solid: beside
/// its other loops it had been passed over.
#[test]
fn a_void_with_a_loop_of_another_kind_costs_its_solid() {
    for broken in ["another kind", "no count", "no kind"] {
        let mut f = hollow_cube();
        let [_, _, face] = hollow_parts(&f);
        let mut own = fields(&f, face);
        let ring: usize = own[4].parse().unwrap();
        let mut edges = fields(&f, ring);
        let (at, name) = match broken {
            "another kind" => {
                // the edge list of its loop as one loop more
                own[2] = "2".to_owned();
                own.insert(5, edges[3].clone());
                f.ents[(face - 1) / 2].3 = own.join(",") + ";";
                (edges[3].clone(), "iges_wrong_type")
            }
            "no count" => {
                edges[1] = "-4".to_owned();
                (ring.to_string(), "iges_count")
            }
            _ => {
                edges[2] = "7".to_owned();
                (ring.to_string(), "iges_wrong_type")
            }
        };
        if broken != "another kind" {
            f.ents[(ring - 1) / 2].3 = edges.join(",") + ";";
        }
        let said = refused_whole(&f, broken);
        let of = format!("de: {at},");
        let named = |e: &IgesError| e.name() == name && format!("{e:?}").contains(&of);
        assert!(said.iter().any(named), "{broken}: {said:?}");
    }
}

/// A void of one face twice, its sides opposite, is read whole and encloses nothing: the solid
/// comes in without it, and with a note.
#[test]
fn a_flat_void_is_left_out_with_a_note() {
    let mut f = hollow_cube();
    let [_, void, face] = hollow_parts(&f);
    f.ents[(void - 1) / 2].3 = format!("514,2,{face},1,{face},0;");
    let (imp, tr) = import_all(&f.text());
    assert!(tr.skipped.is_empty(), "{:?}", tr.skipped);
    assert_eq!(imp.built.len(), 1);
    close(vol(&imp.built[0].body), 1000.0, 1e-9);
    let notes = &imp.built[0].notes;
    let left = |n: &scx_step::Note| matches!(n, scx_step::Note::FlatVoidLeftOut { .. });
    assert!(notes.iter().any(left), "{notes:?}");
}

/// The face on `surface` within the curves `sides`, all placed by the entity `xf` already.
fn face_within(f: &mut Iges, surface: i64, sides: &[i64]) {
    let mut ring = vec![sides.len().to_string()];
    ring.extend(sides.iter().map(i64::to_string));
    let ring = f.add(102, 0, 0, &ring);
    let on = ["1", &surface.to_string(), "0", &ring.to_string(), "2"].map(String::from);
    let outer = f.add(142, 0, 0, &on);
    let face = [&surface.to_string(), "1", "0", &outer.to_string()].map(String::from);
    f.add(144, 0, 0, &face);
}

/// What the file of `f` gives: the area of its one face, or `None` where `surface` is refused.
fn placed_area(f: &Iges, resolution: &str, surface: i64, form: &str) -> Option<f64> {
    let text = f.text_with_units("2,2HMM", resolution);
    match read(&text, 1 << 20).and_then(|g| to_step(&g)) {
        Ok(tr) if tr.skipped.is_empty() => {
            let step = scx_p21::write(&tr.exchange).unwrap();
            assert!(step.contains(form), "no {form}");
            Some(imported_area(&text))
        }
        Ok(tr) => {
            let step = scx_p21::write(&tr.exchange).unwrap();
            assert!(!step.contains(form), "{form} written and refused");
            let of = format!("de: {surface},");
            let named = |e: &IgesError| format!("{e:?}").contains(&of);
            assert!(tr.skipped.iter().any(named), "{:?}", tr.skipped);
            None
        }
        Err(e) => {
            assert!(
                format!("{e:?}").contains(&format!("de: {surface},")),
                "{e:?}"
            );
            None
        }
    }
}

/// An eighth of a sphere of 25 mm, stretched along y by a share: it is the sphere while
/// no point of it is off by more than the file's resolution (1e-5 mm at least), and refused past
/// that, not made with a radius between the two it has.
#[test]
fn a_stretched_sphere_is_held_to_a_length_not_a_share() {
    let r = 25.0;
    // the greatest stretch kept is the resolution over 0.82 of the radius
    for (resolution, share, kept) in [
        ("1.0E-6", 0.0, true),
        ("1.0E-6", 4e-7, true),
        ("1.0E-6", 6e-7, false),
        ("1.0E-6", 5e-5, false),
        ("1.0E-6", 1e-3, false),
        ("1.0E-3", 4e-5, true),
        ("1.0E-3", 6e-5, false),
        ("1.0E-3", 1e-3, false),
    ] {
        let mut f = Iges::default();
        let m = [1., 0., 0., 0., 0., 1. + share, 0., 0., 0., 0., 1., 0.];
        let xf = f.add(124, 0, 0, &Iges::reals(&m));
        let at = f.add(116, 0, 0, &Iges::reals(&[0.0; 3])).to_string();
        let ball = f.add(196, 0, xf, &[vec![at], Iges::reals(&[r])].concat());
        // the quarter circle from x to y, and the same turned to run from y to z and from z to x
        let turns = [
            [1., 0., 0., 0., 0., 1., 0., 0., 0., 0., 1., 0.],
            [0., 0., 1., 0., 1., 0., 0., 0., 0., 1., 0., 0.],
            [0., 1., 0., 0., 0., 0., 1., 0., 1., 0., 0., 0.],
        ];
        let sides = turns.map(|t| {
            let own = f.add(124, 0, xf, &Iges::reals(&t));
            f.add(100, 0, own, &Iges::reals(&[0.0, 0.0, 0.0, r, 0.0, 0.0, r]))
        });
        face_within(&mut f, ball, &sides);
        let got = placed_area(&f, resolution, ball, "SPHERICAL_SURFACE");
        assert_eq!(got.is_some(), kept, "{share} at {resolution}");
        if let Some(got) = got {
            close(got, 0.5 * PI * r * r, 2.0 * share + 1e-7);
        }
    }
}

/// A cone widens: a face of it near its own radius keeps its form under a stretch that a face far
/// out does not.
#[test]
fn a_stretched_cone_is_held_as_far_as_its_face_goes() {
    for (share, far, kept) in [
        (0.0, 1000.0, true),
        (5e-7, 2.0, true),
        (5e-7, 1000.0, false),
        (1e-3, 2.0, false),
    ] {
        let mut f = Iges::default();
        let m = [1., 0., 0., 0., 0., 1. + share, 0., 0., 0., 0., 1., 0.];
        let xf = f.add(124, 0, 0, &Iges::reals(&m));
        let at = f.add(116, 0, 0, &Iges::reals(&[0.0; 3])).to_string();
        let up = f.add(123, 0, 0, &Iges::reals(&[0.0, 0.0, 1.0])).to_string();
        let cone = f.add(
            194,
            0,
            xf,
            &[vec![at, up], Iges::reals(&[1.0, 45.0])].concat(),
        );
        // a quarter of it from radius 1 to `far`
        let mut arc = |r: f64| f.add(100, 0, xf, &Iges::reals(&[r - 1.0, 0., 0., r, 0., 0., r]));
        let (low, high) = (arc(1.0), arc(far));
        let mut line = |a: V, b: V| f.add(110, 0, xf, &Iges::reals(&[a, b].concat()));
        let at_x = line([1.0, 0.0, 0.0], [far, 0.0, far - 1.0]);
        let at_y = line([0.0, 1.0, 0.0], [0.0, far, far - 1.0]);
        face_within(&mut f, cone, &[at_x, high, at_y, low]);
        let got = placed_area(&f, "1.0E-6", cone, "CONICAL_SURFACE");
        assert_eq!(got.is_some(), kept, "{share}, out to {far}");
        if let Some(got) = got {
            let want = 0.25 * PI * (far + 1.0) * (far - 1.0) * 2.0_f64.sqrt();
            close(got, want, 2.0 * share + 1e-7);
        }
    }
}

/// How far a stretched cone's face goes is read from its edges, for each use of one. A loop that has
/// one edge of many points thousands of times is refused by name for it; with a few uses it is read,
/// and under a placement that keeps shape nothing is to be read there.
#[test]
fn what_a_stretched_cone_reads_of_its_edges_is_bounded() {
    let points = 3000_u32;
    for (share, uses, read_whole) in [(0.0, 4000, true), (5e-7, 4, true), (5e-7, 4000, false)] {
        let mut f = Iges::default();
        let m = [1., 0., 0., 0., 0., 1. + share, 0., 0., 0., 0., 1., 0.];
        let xf = f.add(124, 0, 0, &Iges::reals(&m));
        let at = f.add(116, 0, 0, &Iges::reals(&[0.0; 3])).to_string();
        let up = f.add(123, 0, 0, &Iges::reals(&[0.0, 0.0, 1.0])).to_string();
        let cone = f.add(
            194,
            0,
            0,
            &[vec![at, up], Iges::reals(&[1.0, 45.0])].concat(),
        );
        // up the cone from radius 1 to 2, a point at every step
        let last = f64::from(points - 1);
        let steps = || (0..points).map(|i| f64::from(i) / last);
        let mut knots = vec![0.0];
        knots.extend(steps());
        knots.push(1.0);
        let places: Vec<f64> = steps().flat_map(|t| [1.0 + t, 0.0, t]).collect();
        let ones = vec![1.0; points as usize];
        let mut own: Vec<String> = [points - 1, 1, 0, 0, 1, 0].map(|k| k.to_string()).into();
        own.extend(Iges::reals(
            &[knots, ones, places, vec![0., 1., 0., 0., 0.]].concat(),
        ));
        let curve = f.add(126, 0, 0, &own);
        let mut ends = vec!["2".to_owned()];
        ends.extend(Iges::reals(&[1.0, 0.0, 0.0, 2.0, 0.0, 1.0]));
        let ends = f.add(502, 1, 0, &ends);
        let mut whole = |typ: i64, form: i64, xf: i64, of: &[i64]| {
            let of: Vec<String> = of.iter().map(i64::to_string).collect();
            f.add(typ, form, xf, &of)
        };
        let list = whole(504, 1, 0, &[1, curve, ends, 1, ends, 2]);
        let mut ring = vec![uses];
        for _ in 0..uses {
            ring.extend([0, list, 1, 1, 0]);
        }
        let ring = whole(508, 1, 0, &ring);
        let face = whole(510, 1, 0, &[cone, 1, 1, ring]);
        whole(514, 2, xf, &[1, face, 1]);
        let got = to_step(&read(&f.text(), 1 << 30).unwrap());
        let said = match &got {
            Ok(tr) => format!("{:?}", tr.skipped),
            Err(e) => format!("{e:?}"),
        };
        let what = format!("{share}, {uses} uses: {said}");
        assert_eq!(said.contains("cone edges"), !read_whole, "{what}");
        let cones = got.is_ok_and(|tr| {
            let text = scx_p21::write(&tr.exchange).unwrap();
            text.contains("CONICAL_SURFACE")
        });
        assert_eq!(cones, read_whole, "{what}");
    }
}

/// A patch of a ball or a ring as one face of an open shell: the arc of radius `r` about
/// `(middle, 0, 0)` in the plane `y = 0`, from the angle `from` to `to` (from +x towards +z), turned
/// by one radian about the z axis, up (`way` 1) or down (-1), and all of it moved by `far` along x.
struct Patch {
    r: f64,
    middle: f64,
    from: f64,
    to: f64,
    way: f64,
    far: f64,
    /// The chord in place of the arc.
    straight: bool,
    frames: Frames,
}

/// What of a patch is drawn in a frame of its own that mirrors.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Frames {
    /// Nothing.
    Plain,
    /// The arcs: their frames' third axes, which an arc does not use, are turned over.
    Arcs,
    /// The turn: about the axis the other way, in a frame with y turned over. The same patch.
    Turn,
    /// The whole shell, with this coordinate turned over.
    Shell(usize),
}

const FRAMES: [Frames; 6] = [
    Frames::Plain,
    Frames::Arcs,
    Frames::Turn,
    Frames::Shell(0),
    Frames::Shell(1),
    Frames::Shell(2),
];

impl Patch {
    /// How far off the axis the arc is at the angle `t`, towards +x.
    fn off(&self, t: f64) -> f64 {
        self.middle + self.r * fmath::cos(t)
    }

    /// Whether the normal of the 120 is outward by the standard. Along the arc goes
    /// `T = (-sin t, 0, cos t)`, round the axis `V = way off (0, 1, 0)`, and
    /// `T x V = -way off (cos t, 0, sin t)`: against the radius where `way off` is positive. A mirror
    /// of the shell takes `T` and `V` along, and the cross product of the two images is the other
    /// way from the image of theirs, which is the radius' side.
    fn outward(&self) -> bool {
        let plain = self.way * self.off(0.5 * (self.from + self.to)) < 0.0;
        plain != matches!(self.frames, Frames::Shell(_))
    }

    /// Whether the normal of the 120 by the standard is the one STEP's surface has that is made for
    /// it: of an arc, outward. Of a chord it is `(D x q) x T` with `D` the placed axis, so the other
    /// one, but where the turn is mirrored.
    fn agrees(&self) -> bool {
        if self.straight {
            matches!(self.frames, Frames::Turn | Frames::Shell(_))
        } else {
            self.outward()
        }
    }

    fn area(&self) -> f64 {
        if self.straight {
            let chord = 2.0 * self.r * fmath::sin(0.5 * (self.to - self.from));
            return 0.5 * chord * (self.off(self.from) + self.off(self.to)).abs();
        }
        let sines = fmath::sin(self.to) - fmath::sin(self.from);
        self.r * (self.middle * (self.to - self.from) + self.r * sines).abs()
    }

    /// The file, the loop about the normal by the standard or `against` it. An arc that ends at a
    /// pole has no edge there.
    fn file(&self, against: bool) -> Iges {
        let mut f = Iges::default();
        let arc = {
            let ((s0, c0), (s1, c1)) = (fmath::sin_cos(self.from), fmath::sin_cos(self.to));
            let (m, r) = (self.middle, self.r);
            Iges::reals(&[0.0, m, 0.0, m + r * c0, r * s0, m + r * c1, r * s1])
        };
        let [near, next] = [0.0, self.way].map(|turn| {
            let (s, c) = fmath::sin_cos(turn);
            let over = if self.frames == Frames::Arcs {
                -1.0
            } else {
                1.0
            };
            let m = [
                c,
                0.,
                s * over,
                self.far,
                s,
                0.,
                -c * over,
                0.,
                0.,
                1.,
                0.,
                0.,
            ];
            if self.straight {
                let [a, b] = [self.from, self.to].map(|t| {
                    let (off, z) = (self.off(t), self.r * fmath::sin(t));
                    [self.far + off * c, off * s, z]
                });
                return f.line(a, b);
            }
            let xf = f.add(124, 0, 0, &Iges::reals(&m));
            f.add(100, 0, xf, &arc)
        });
        let pole = self.off(self.to).abs() < 1e-12 * self.r;
        let at = |t: f64, turn: f64| {
            let (s, c) = fmath::sin_cos(turn);
            let (off, z) = (self.off(t), self.r * fmath::sin(t));
            [self.far + off * c, off * s, z]
        };
        let corners = [
            at(self.from, 0.0),
            at(self.to, 0.0),
            at(self.to, self.way),
            at(self.from, self.way),
        ];
        let [low, high] = [self.from, self.to].map(|t| {
            let (a, b) = (at(t, self.way.min(0.0)), at(t, self.way.max(0.0)));
            f.add(
                100,
                0,
                0,
                &Iges::reals(&[a[2], self.far, 0.0, a[0], a[1], b[0], b[1]]),
            )
        });
        let (way, placed) = if self.frames == Frames::Turn {
            let over = [1., 0., 0., 0., 0., -1., 0., 0., 0., 0., 1., 0.];
            (-self.way, f.add(124, 0, 0, &Iges::reals(&over)))
        } else {
            (self.way, 0)
        };
        let axis = f.line([self.far, 0.0, 0.0], [self.far, 0.0, way]);
        let mut turned = vec![axis.to_string(), near.to_string()];
        turned.extend(Iges::reals(&[0.0, 1.0]));
        let wall = f.add(120, 0, placed, &turned);
        let mut ends = vec!["4".to_owned()];
        ends.extend(Iges::reals(&corners.concat()));
        let v = f.add(502, 1, 0, &ends);
        let top = if pole { 2 } else { 3 };
        // (curve, from, to), and the loop along the arc and then round the axis.
        let mut edges = vec![(near, 1, 2), (next, 4, top), (low, 1, 4)];
        let mut ring = vec![(1, 1), (2, 0), (3, 0)];
        if !pole {
            edges.push((high, 2, 3));
            ring.insert(1, (4, 1));
        }
        if against {
            ring.reverse();
            for (_, along) in &mut ring {
                *along = 1 - *along;
            }
        }
        let mut whole = |typ: i64, form: i64, of: &[i64]| {
            let of: Vec<String> = of.iter().map(i64::to_string).collect();
            f.add(typ, form, 0, &of)
        };
        let mut list = vec![edges.len() as i64];
        list.extend(edges.iter().flat_map(|&(c, a, b)| [c, v, a, v, b]));
        let list = whole(504, 1, &list);
        let mut uses = vec![ring.len() as i64];
        uses.extend(ring.iter().flat_map(|&(e, along)| [0, list, e, along, 0]));
        let ring = whole(508, 1, &uses);
        let face = whole(510, 1, &[wall, 1, 1, ring]);
        let shell = whole(514, 2, &[1, face, 1]);
        if let Frames::Shell(k) = self.frames {
            let side = |i: usize| if i == k { -1.0 } else { 1.0 };
            let m = [
                side(0),
                0.,
                0.,
                0.,
                0.,
                side(1),
                0.,
                0.,
                0.,
                0.,
                side(2),
                0.,
            ];
            let xf = f.add(124, 0, 0, &Iges::reals(&m));
            f.ents[(shell as usize - 1) / 2].2 = xf;
        }
        f
    }
}

/// The patches: a ball either side of its axis, up to its pole, and a ring's outside and inside,
/// and the cones on their chords, each in every frame.
fn patches(r: f64, half: f64) -> Vec<(String, Patch)> {
    let mut all = Vec::new();
    for (name, middle, from, to) in [
        ("ball", 0.0, -half, half),
        ("ball, other side", 0.0, PI - half, PI + half),
        ("ball to its pole", 0.0, 0.5 * PI - half, 0.5 * PI),
        ("ring", 3.0 * r, -half, half),
        ("ring, inside", 3.0 * r, PI - half, PI + half),
        ("ring, its arc past the axis", -3.0 * r, -half, half),
    ] {
        for way in [1.0, -1.0] {
            for far in [0.0, 9e6] {
                for straight in [false, true] {
                    for frames in FRAMES {
                        let name = format!(
                            "{name}, r {r}, way {way}, at {far}, straight {straight}, {frames:?}"
                        );
                        let patch = Patch {
                            r,
                            middle,
                            from,
                            to,
                            way,
                            far,
                            straight,
                            frames,
                        };
                        all.push((name, patch));
                    }
                }
            }
        }
    }
    all
}

/// The one face `text` gives: its surface's kind, and whether its normal is the surface's.
fn face_side(name: &str, text: &str) -> (&'static str, bool) {
    let tr = to_step(&read(text, 1 << 20).unwrap()).unwrap_or_else(|e| panic!("{name}: {e}"));
    assert!(tr.skipped.is_empty(), "{name}: {:?}", tr.skipped);
    let step = scx_p21::write(&tr.exchange).unwrap();
    let flat: String = step.split_whitespace().collect();
    let faces: Vec<&str> = flat.split("ADVANCED_FACE(").skip(1).collect();
    let [face] = &faces[..] else {
        panic!("{name}: {} faces", faces.len());
    };
    let of = face.split(';').next().unwrap();
    let kinds = [
        "SPHERICAL_SURFACE",
        "TOROIDAL_SURFACE",
        "SURFACE_OF_REVOLUTION",
    ];
    let kind = kinds.into_iter().find(|k| flat.contains(k));
    (kind.unwrap_or("none"), of.ends_with(",.T.)"))
}

/// The side of a ball's or a ring's face is the one of its 120, which runs along the arc first and
/// then round the axis (IGES 5.3 section 4.18), however short the arc and however far out: the arc of
/// 0.00964 mm at 9,000,000 mm bends by less than two of its numbers there. solidcore's files have
/// the other side, and only those: a name that is nearly its own is any other writer's.
#[test]
fn a_turned_arcs_side_is_by_the_standard_wherever_it_is() {
    for (r, half) in [(1.0, 0.00482), (10.0, 0.5)] {
        for (name, patch) in patches(r, half) {
            let kind = match (patch.straight, patch.middle == 0.0) {
                (true, _) => "SURFACE_OF_REVOLUTION",
                (false, true) => "SPHERICAL_SURFACE",
                (false, false) => "TOROIDAL_SURFACE",
            };
            for (writer, theirs) in [
                ("test", false),
                ("SolidCraft IGES 5.3", true),
                (" SolidCraft IGES 5.3 ", true),
                ("SolidCraft IGES 5.4", false),
                ("SolidCraft IGES 5.3b", false),
                ("solidcraft IGES 5.3", false),
                ("SolidCraft", false),
            ] {
                let text = patch.file(theirs).text_by(writer, "2,2HMM", "1.0E-6");
                let name = format!("{name} by {writer:?}");
                let side = patch.agrees() != theirs;
                assert_eq!(face_side(&name, &text), (kind, side), "{name}");
            }
        }
    }
}

/// A shell mirrored in y is the patch turned the other way, and its face is on the same side as
/// that one drawn as it is.
#[test]
fn a_mirrored_turn_is_the_turn_drawn_the_other_way() {
    for (r, half) in [(1.0, 0.00482), (10.0, 0.5)] {
        for (name, patch) in patches(r, half) {
            if patch.frames != Frames::Shell(1) || patch.straight {
                continue;
            }
            for (writer, theirs) in [("test", false), ("SolidCraft IGES 5.3", true)] {
                let drawn = Patch {
                    way: -patch.way,
                    frames: Frames::Plain,
                    ..patch
                };
                let [a, b] = [&patch, &drawn].map(|p| {
                    let text = p.file(theirs).text_by(writer, "2,2HMM", "1.0E-6");
                    face_side(&name, &text)
                });
                assert_eq!(a, b, "{name} by {writer:?}");
            }
        }
    }
}

/// Half a ball, its dome written as an arc turned about the axis (120) and the whole solid (186)
/// placed by a mirror: its volume, and nothing for the full check to find. The arc runs up from the
/// rim, so the turn goes down for the dome's normal to be outward by the standard, and up by
/// solidcore's files.
#[test]
fn a_mirrored_solid_with_a_turned_arc_keeps_its_volume() {
    let frame = |z: f64| Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
    let mm = Length::from_mm;
    let dome = {
        let ball = run(|cx| scx_make::sphere(&frame(0.0), mm(2.0), cx)).unwrap();
        let can = run(|cx| scx_make::cylinder(&frame(0.0), mm(3.0), mm(3.0), cx)).unwrap();
        let common = scx_boolean::BooleanOp::Intersect;
        run(|cx| scx_boolean::boolean(&ball.body, &can.body, common, cx))
            .unwrap()
            .body
    };
    let text = write(&dome, "Dome");
    for frames in [None, Some(0), Some(1), Some(2)] {
        for (writer, theirs) in [("test", false), ("SolidCraft IGES 5.3", true)] {
            let name = format!("mirror {frames:?} by {writer:?}");
            let mut f = entities_of(&text);
            let up = if theirs { 1.0 } else { -1.0 };
            let axis = f.line([0.0; 3], [0.0, 0.0, up]);
            let xf = f.add(
                124,
                0,
                0,
                &Iges::reals(&[1., 0., 0., 0., 0., 0., -1., 0., 0., 1., 0., 0.]),
            );
            let arc = f.add(
                100,
                0,
                xf,
                &Iges::reals(&[0.0, 0.0, 0.0, 2.0, 0.0, 0.0, 2.0]),
            );
            let walls: Vec<usize> = (0..f.ents.len()).filter(|&i| f.ents[i].0 == 196).collect();
            let [wall] = walls[..] else {
                panic!("{name}: {walls:?}");
            };
            f.ents[wall] = (120, 0, 0, format!("120,{axis},{arc},0.0,{:?};", 2.0 * PI));
            if let Some(k) = frames {
                let side = |i: usize| if i == k { -1.0 } else { 1.0 };
                let m = [
                    side(0),
                    0.,
                    0.,
                    0.,
                    0.,
                    side(1),
                    0.,
                    0.,
                    0.,
                    0.,
                    side(2),
                    0.,
                ];
                let xf = f.add(124, 0, 0, &Iges::reals(&m));
                f.ents.iter_mut().find(|e| e.0 == 186).unwrap().2 = xf;
            }
            let (imp, tr) = import_all(&f.text_by(writer, "2,2HMM", "1.0E-6"));
            assert!(tr.skipped.is_empty(), "{name}: {:?}", tr.skipped);
            let [built] = &imp.built[..] else {
                panic!("{name}: {:?}", imp.unbuilt);
            };
            close(vol(&built.body), 16.0 * PI / 3.0, 1e-9);
            let full = run(|cx| scx_check::check(&built.body, cx, scx_check::Scope::Full));
            assert!(full.as_ref().unwrap().list.is_empty(), "{name}: {full:?}");
        }
    }
}

/// The patches near the origin build as they are: their closed forms' areas.
#[test]
fn a_turned_arcs_sheet_has_its_closed_form_area() {
    for (name, patch) in patches(10.0, 0.5).into_iter().filter(|(_, p)| p.far == 0.0) {
        for (writer, theirs) in [("test", false), ("SolidCraft IGES 5.3", true)] {
            let text = patch.file(theirs).text_by(writer, "2,2HMM", "1.0E-6");
            let (imp, tr) = import_all(&text);
            let name = format!("{name} by {writer:?}");
            assert!(tr.skipped.is_empty(), "{name}: {:?}", tr.skipped);
            let [built] = &imp.built[..] else {
                panic!("{name}: {:?}", imp.unbuilt);
            };
            let (got, want) = (surface_area(&built.body), patch.area());
            assert!(
                (got - want).abs() < 1e-7 * want,
                "{name}: {got}, not {want}"
            );
        }
    }
}

/// An arc on both sides of its axis has its normal outward on one and inward on the other: no side
/// is guessed, and the face is left out by its arc.
#[test]
fn a_turned_arc_past_its_axis_is_refused_by_name() {
    for far in [0.0, 9e6] {
        let (from, to) = (1.0, 2.5);
        let patch = Patch {
            r: 10.0,
            middle: 0.0,
            from,
            to,
            way: 1.0,
            far,
            straight: false,
            frames: Frames::Plain,
        };
        let f = read(&patch.file(false).text(), 1 << 20).unwrap();
        let said = match to_step(&f) {
            Ok(tr) => format!("{:?}", tr.skipped),
            Err(e) => format!("{e:?}"),
        };
        assert!(
            said.contains("Unsupported") && said.contains("typ: 100"),
            "{said}"
        );
    }
}

/// A circle lies in the plane its own plane goes to, whatever the placement does off that plane.
#[test]
fn a_circle_lies_in_the_image_of_its_plane() {
    let lean = [1., 0., 9e-6, 0., 0., 1., 9e-6, 0., 0., 0., 1., 0.];
    let (imp, tr) = import_all(&sector(100, [1.0, 1.0], [0.0, 0.5 * PI], &[lean]));
    assert!(tr.skipped.is_empty(), "{:?}", tr.skipped);
    let axes: Vec<[f64; 3]> = imp
        .built
        .iter()
        .flat_map(|b| b.body.edges())
        .filter_map(|e| match e.shape() {
            scx_brep::EdgeShape::Curve {
                curve: scx_curve::Curve::Circle(c),
                ..
            } => Some(c.frame().z().as_vec().to_array()),
            _ => None,
        })
        .collect();
    assert_eq!(axes.len(), 1, "one arc");
    assert!(axes[0][0].abs().max(axes[0][1].abs()) < 1e-12, "{axes:?}");
}

/// The turn by `angle` about the unit `d`, its columns times `stretch`, as nine entries by rows.
fn slanted(d: V, angle: f64, stretch: V) -> [V; 3] {
    let (s, c) = fmath::sin_cos(angle);
    let skew = [[0., -d[2], d[1]], [d[2], 0., -d[0]], [-d[1], d[0], 0.]];
    std::array::from_fn(|i| {
        std::array::from_fn(|j| {
            let one = if i == j { c } else { 0.0 };
            stretch[j] * (one + s * skew[i][j] + (1.0 - c) * d[i] * d[j])
        })
    })
}

/// `m` after a shear by `u` above the diagonal.
fn sheared(m: [V; 3], u: f64) -> [V; 3] {
    m.map(|[a, b, c]| [a, b + u * a, c + u * (a + b)])
}

/// How a file writes its reals.
#[derive(Clone, Copy, Debug)]
enum Digits {
    /// So many after the point, the zeros at the end written.
    After(usize),
    /// So many after the point, the zeros at the end dropped.
    Short(usize),
    /// So many in all, with an exponent.
    InAll(usize),
    /// So many after the point, the rest cut off and not rounded.
    Cut(usize),
    /// Kept in single precision, printed with 15 after the point.
    Single,
}

impl Digits {
    fn matrix(self, m: [V; 3], shift: V) -> Vec<String> {
        let real = |x: f64| match self {
            Digits::After(n) => format!("{x:.n$}"),
            Digits::Short(n) => format!("{x:.n$}").trim_end_matches('0').to_string(),
            Digits::InAll(n) => format!("{x:.0$E}", n - 1).replace('E', "D"),
            Digits::Cut(n) => {
                let long = format!("{x:.15}");
                long[..long.len() - 15 + n].to_string()
            }
            Digits::Single => format!("{:.15}", f64::from(x as f32)),
        };
        (0..3)
            .flat_map(|i| [m[i][0], m[i][1], m[i][2], shift[i]].map(real))
            .collect()
    }
}

/// A file's matrices are rounded: an eighth of a ball of a metre's radius under matrices of six
/// digits is the whole ball's part, wherever they turn it, in a mirror and through two of them,
/// and its radius is the one written. A real stretch by a ten-thousandth stays one.
#[test]
fn a_matrix_of_few_digits_is_the_motion_it_was_rounded_from() {
    let r = 1000.0;
    let (d, e) = ([1.0 / 3.0, 2.0 / 3.0, 2.0 / 3.0], [0.6, 0.0, 0.8]);
    let turn = slanted(d, 0.7, [1.0; 3]);
    let other = slanted(e, -2.1, [1.0; 3]);
    let mirror = slanted(d, 0.7, [1.0, 1.0, -1.0]);
    let double = slanted(d, 0.7, [2.0; 3]);
    let long = 1.0001;
    let along_x = slanted(d, 0.0, [long, 1.0, 1.0]);
    let turned_long = slanted(d, 0.7, [long, 1.0, 1.0]);
    let six = [
        Digits::After(6),
        Digits::Short(6),
        Digits::InAll(6),
        Digits::Cut(6),
        Digits::Single,
    ];
    let mut cases: Vec<(Vec<[V; 3]>, Digits, Option<f64>)> = Vec::new();
    for how in six {
        cases.push((vec![turn], how, Some(1.0)));
        cases.push((vec![mirror], how, Some(1.0)));
        cases.push((vec![double], how, Some(2.0)));
        cases.push((vec![turn, other], how, Some(1.0)));
        cases.push((vec![mirror, other], how, Some(1.0)));
        cases.push((vec![along_x], how, None));
        cases.push((vec![turned_long], how, None));
    }
    cases.push((vec![along_x], Digits::InAll(7), None));
    cases.push((vec![along_x], Digits::Short(4), None));
    // a hundred-thousandth, in numbers of full length
    let slight = [1.00001, 1.0, 1.0];
    for m in [slanted(d, 0.0, slight), slanted(d, 0.7, slight)] {
        cases.push((vec![m], Digits::After(15), None));
    }
    cases.push((vec![turn], Digits::After(4), Some(1.0)));
    cases.push((vec![turn], Digits::After(3), Some(1.0)));
    // A shear by one last digit: every entry, and every pair of rows, is within its digits of a
    // rotation's, but no one rotation is all nine. It is 0.05 mm off one at a metre.
    for n in [3, 4, 5, 6] {
        let u = [1e-3, 1e-4, 1e-5, 1e-6][n - 3];
        let up = [[1.0, u, u], [0.0, 1.0, u], [0.0, 0.0, 1.0]];
        let down = [[1.0, 0.0, 0.0], [u, 1.0, 0.0], [u, u, 1.0]];
        for how in [Digits::After(n), Digits::Short(n), Digits::InAll(n + 1)] {
            cases.push((vec![up], how, None));
            cases.push((vec![down], how, None));
        }
    }
    // the same shear on a turn
    cases.push((vec![sheared(turn, 1e-4)], Digits::After(6), None));
    // one scale as it is written is that scale, as near to 1 as it is: by itself, on a turn by a
    // quarter and in a mirror
    let small = [0.9999; 3];
    let quarter = slanted([0.0, 0.0, 1.0], 0.5 * PI, small);
    for m in [
        slanted(d, 0.0, small),
        quarter,
        slanted(d, 0.0, [0.9999, 0.9999, -0.9999]),
    ] {
        for how in [Digits::After(4), Digits::Short(4), Digits::After(9)] {
            cases.push((vec![m], how, Some(0.9999)));
        }
    }
    // two ones short are a turn by a hair about the third axis; one alone is a stretch
    let hair = slanted([0.0, 0.0, 1.0], 2e-5, [1.0; 3]);
    let flat = slanted(d, 0.0, [0.9999, 1.0, 1.0]);
    for (m, scale) in [(hair, Some(1.0)), (flat, None)] {
        cases.push((vec![m], Digits::Cut(4), scale));
    }
    // rotations about every axis, by a hair and by nearly half a turn
    for i in 0..24 {
        let (s, c) = fmath::sin_cos(2.4 * f64::from(i));
        let z = (f64::from(i) - 11.5) / 12.0;
        let flat = (1.0 - z * z).sqrt();
        let angle = [2e-5, 3e-3, 0.4, 2.9][i as usize % 4];
        let m = slanted([flat * c, flat * s, z], angle, [1.0; 3]);
        for how in [
            Digits::After(4),
            Digits::After(7),
            Digits::InAll(5),
            Digits::Cut(4),
            Digits::Cut(6),
            Digits::Single,
        ] {
            // by a hair and cut off at four places nothing is left of the turn: one scale
            let scale = match how {
                Digits::Cut(4) if angle < 1e-4 => 0.9999,
                _ => 1.0,
            };
            cases.push((vec![m], how, Some(scale)));
        }
    }
    for (chain, how, scale) in cases {
        let what = format!("{chain:?} {how:?}");
        let mut f = Iges::default();
        let mut xf = 0;
        for m in &chain {
            xf = f.add(124, 0, xf, &how.matrix(*m, [30.0, -20.0, 10.0]));
        }
        let at = f.add(116, 0, 0, &Iges::reals(&[0.0; 3])).to_string();
        let ball = f.add(196, 0, xf, &[vec![at], Iges::reals(&[r])].concat());
        let turns = [
            [1., 0., 0., 0., 0., 1., 0., 0., 0., 0., 1., 0.],
            [0., 0., 1., 0., 1., 0., 0., 0., 0., 1., 0., 0.],
            [0., 1., 0., 0., 0., 0., 1., 0., 1., 0., 0., 0.],
        ];
        let sides = turns.map(|t| {
            let own = f.add(124, 0, xf, &Iges::reals(&t));
            f.add(100, 0, own, &Iges::reals(&[0.0, 0.0, 0.0, r, 0.0, 0.0, r]))
        });
        face_within(&mut f, ball, &sides);
        let got = placed_area(&f, "1.0E-6", ball, "SPHERICAL_SURFACE");
        assert_eq!(got.is_some(), scale.is_some(), "{what}");
        if let (Some(got), Some(k)) = (got, scale) {
            // a scale of its own is read from the digits; no scale is none at all
            let rel = if k == 1.0 { 1e-9 } else { 1e-5 };
            close(got, 0.5 * PI * (k * r) * (k * r), rel);
        }
    }
}

/// The rims of a wall of a metre's radius lie on it when one matrix of six digits places both.
#[test]
fn a_rim_stays_on_its_wall_under_a_matrix_of_few_digits() {
    let (r, high) = (1000.0, 50.0);
    let d = [1.0 / 3.0, 2.0 / 3.0, 2.0 / 3.0];
    let written = [Digits::After(6), Digits::Cut(6), Digits::Single];
    for (side, how) in written.into_iter().flat_map(|h| [(1.0, h), (-1.0, h)]) {
        let m = slanted(d, 0.7, [1.0, 1.0, side]);
        let mut f = Iges::default();
        let xf = f.add(124, 0, 0, &how.matrix(m, [30.0, -20.0, 10.0]));
        let at = f.add(116, 0, 0, &Iges::reals(&[0.0; 3])).to_string();
        let up = f.add(123, 0, 0, &Iges::reals(&[0.0, 0.0, 1.0])).to_string();
        let wall = f.add(192, 0, xf, &[vec![at, up], Iges::reals(&[r])].concat());
        let rim = |f: &mut Iges, z: f64| {
            let arc = Iges::reals(&[z, 0.0, 0.0, r, 0.0, 0.0, r]);
            f.add(100, 0, xf, &arc)
        };
        let line = |f: &mut Iges, x: f64, y: f64| {
            f.add(110, 0, xf, &Iges::reals(&[x, y, 0.0, x, y, high]))
        };
        let sides = [
            rim(&mut f, 0.0),
            line(&mut f, 0.0, r),
            rim(&mut f, high),
            line(&mut f, r, 0.0),
        ];
        face_within(&mut f, wall, &sides);
        let (imp, tr) = import_all(&f.text());
        assert!(tr.skipped.is_empty(), "{side} {how:?}: {:?}", tr.skipped);
        assert_eq!(imp.built.len(), 1, "{side} {how:?}");
        let body = &imp.built[0].body;
        close(surface_area(body), 0.5 * PI * r * high, 1e-9);
        let scx_surface::Surface::Cylinder(on) = body.faces().next().unwrap().surface() else {
            panic!("{side} {how:?}: no cylinder");
        };
        close(on.radius().mm(), r, 1e-12);
        let (o, z) = (
            on.frame().origin().to_array(),
            on.frame().z().as_vec().to_array(),
        );
        let mut rims = 0;
        for edge in body.edges() {
            let scx_brep::EdgeShape::Curve {
                curve: scx_curve::Curve::Circle(c),
                ..
            } = edge.shape()
            else {
                continue;
            };
            rims += 1;
            let c0 = c.frame().origin().to_array();
            let [x, y] = [c.frame().x(), c.frame().y()].map(|v| v.as_vec().to_array());
            for k in 0..64 {
                let (s, t) = fmath::sin_cos(PI * f64::from(k) / 32.0);
                let p: V =
                    std::array::from_fn(|i| c0[i] + c.radius().mm() * (t * x[i] + s * y[i]) - o[i]);
                let h: f64 = (0..3).map(|i| p[i] * z[i]).sum();
                let from = (0..3)
                    .map(|i| {
                        let x = p[i] - h * z[i];
                        x * x
                    })
                    .sum::<f64>()
                    .sqrt();
                assert!(
                    (from - r).abs() < 1e-5,
                    "{side} {how:?}: off by {}",
                    from - r
                );
            }
        }
        assert_eq!(rims, 2, "{side} {how:?}");
    }
}

/// The B-spline curve (126) of degree `knots`' own over `span`, its point at `t` the plane point
/// `(t, t^2)`: the control points are the blossoms of the homogeneous curve
/// `(t w, t^2 w, w)`, with `w = 1` at degree 2 and `w = 1 + t` at degree 3. Its parameter is
/// `scale t`.
fn parabola(f: &mut Iges, degree: usize, knots: &[f64], span: [f64; 2], scale: f64) -> i64 {
    let n = knots.len() - degree - 1;
    let (mut weights, mut points) = (vec![], vec![]);
    for i in 0..n {
        let k = &knots[i + 1..=i + degree];
        let (x, y, w) = if degree == 2 {
            (0.5 * (k[0] + k[1]), k[0] * k[1], 1.0)
        } else {
            let one = (k[0] + k[1] + k[2]) / 3.0;
            let two = (k[0] * k[1] + k[0] * k[2] + k[1] * k[2]) / 3.0;
            (one + two, two + k[0] * k[1] * k[2], 1.0 + one)
        };
        weights.push(w);
        points.extend([x / w, y / w, 0.0]);
    }
    let mut q: Vec<String> = [n - 1, degree, 1, 0, usize::from(degree == 2), 0]
        .map(|v| v.to_string())
        .to_vec();
    q.extend(Iges::reals(
        &knots.iter().map(|k| k * scale).collect::<Vec<_>>(),
    ));
    q.extend(Iges::reals(&weights));
    q.extend(Iges::reals(&points));
    q.extend(Iges::reals(&[
        span[0] * scale,
        span[1] * scale,
        0.0,
        0.0,
        1.0,
    ]));
    f.add(126, 0, 0, &q)
}

/// The area read, and the trim gaps left open, for the region under the parabola from `a` to
/// `b`, whose upper side is a [`parabola`]: named in the loop from `a` to `b` or, `turned`, the
/// loop running the other way round.
fn under_parabola(
    degree: usize,
    knots: &[f64],
    span: [f64; 2],
    scale: f64,
    [a, b]: [f64; 2],
    turned: bool,
) -> (f64, usize) {
    let mut f = Iges::default();
    let base = f.patch([
        [-1.0, -1.0, 0.0],
        [9.0, -1.0, 0.0],
        [-1.0, 70.0, 0.0],
        [9.0, 70.0, 0.0],
    ]);
    let top = parabola(&mut f, degree, knots, span, scale);
    let at = |x: f64, y: f64| [x, y, 0.0];
    let mut ring = [
        f.line(at(a, 0.0), at(b, 0.0)),
        f.line(at(b, 0.0), at(b, b * b)),
        top,
        f.line(at(a, a * a), at(a, 0.0)),
    ];
    if turned {
        ring.reverse();
    }
    let mut c = vec!["4".to_owned()];
    c.extend(ring.iter().map(i64::to_string));
    let c = f.add(102, 0, 0, &c);
    let on_face = [1, base, 0, c, 2].map(|v| v.to_string());
    let outer = f.add(142, 0, 0, &on_face);
    f.add(144, 0, 0, &[base, 1, 0, outer].map(|v| v.to_string()));
    let (imp, tr) = import_all(&f.text());
    assert!(tr.skipped.is_empty(), "{:?}", tr.skipped);
    let area = imp.built.iter().map(|b| surface_area(&b.body)).sum();
    (area, tr.open_gaps)
}

/// A B-spline curve (126) is the part of its spline from its start to its end parameter (V0,
/// V1): a longer spline of which a face's side is a part bounds the face by that part, wherever
/// the ends lie among the knots, whatever the knots' scale, clamped or not, rational or not.
#[test]
fn a_spline_curve_runs_from_its_start_to_its_end_parameter() {
    let two = [0., 0., 0., 1., 2., 2., 5., 8., 8., 8.];
    let open = [-2., -1., 0., 1., 2., 5., 8., 9., 11.];
    let three = [0., 0., 0., 0., 1., 2., 5., 5., 8., 8., 8., 8.];
    for (name, degree, knots) in [
        ("degree 2", 2, &two[..]),
        ("not clamped", 2, &open[..]),
        ("rational, degree 3", 3, &three[..]),
    ] {
        for [a, b] in [
            [0.0, 8.0],
            [0.5, 0.75],
            [0.5, 6.0],
            [1.0, 5.0],
            [0.0, 3.0],
            [2.5, 8.0],
            [2.0, 8.0],
        ] {
            for scale in [1.0, 1e-7, 1e-15, 1e3] {
                for turned in [false, true] {
                    let (got, gaps) = under_parabola(degree, knots, [a, b], scale, [a, b], turned);
                    let want = (b * b * b - a * a * a) / 3.0;
                    let what = format!("{name}, [{a}, {b}] of {scale}, turned {turned}");
                    assert_eq!(gaps, 0, "{what}");
                    assert!(
                        (got - want).abs() < 1e-7 * want,
                        "{what}: {got}, not {want}"
                    );
                }
            }
        }
    }
}

/// Start and end parameters that name no part of the spline leave it whole: absent (both 0), the
/// wrong way round, or past its knots' ends. An end within rounding of a knot is that knot.
#[test]
fn a_spline_curve_with_no_range_of_its_own_is_whole() {
    let knots = [2., 2., 2., 3., 4., 4., 4.];
    let whole = (64.0 - 8.0) / 3.0;
    for span in [
        [2.0, 4.0],
        [0.0, 0.0],
        [3.0, 3.0],
        [4.0, 2.0],
        [-5.0, 50.0],
        [2.0 + 1e-13, 4.0 - 1e-13],
    ] {
        let (got, gaps) = under_parabola(2, &knots, span, 1.0, [2.0, 4.0], false);
        assert_eq!(gaps, 0, "{span:?}");
        assert!((got - whole).abs() < 1e-7 * whole, "{span:?}: {got}");
    }
    for (span, [a, b]) in [
        ([3.0 - 1e-13, 50.0], [3.0, 4.0]),
        ([-5.0, 3.0 + 1e-13], [2.0, 3.0]),
    ] {
        let (got, gaps) = under_parabola(2, &knots, span, 1.0, [a, b], false);
        let want = (b * b * b - a * a * a) / 3.0;
        assert_eq!(gaps, 0, "{span:?}");
        assert!(
            (got - want).abs() < 1e-7 * want,
            "{span:?}: {got}, not {want}"
        );
    }
}

/// A B-spline curve (126) of degree 2 over `span` of `knots`, through the points and weights
/// `net`.
fn quadratic(f: &mut Iges, knots: &[f64], net: &[(V, f64)], span: [f64; 2]) -> i64 {
    let mut q: Vec<String> = [net.len() - 1, 2, 0, 0, 0, 0]
        .map(|v| v.to_string())
        .to_vec();
    q.extend(Iges::reals(knots));
    q.extend(net.iter().map(|(_, w)| format!("{w:?}")));
    for (p, _) in net {
        q.extend(Iges::reals(p));
    }
    q.extend(Iges::reals(&[span[0], span[1], 0.0, 0.0, 1.0]));
    f.add(126, 0, 0, &q)
}

/// The circle of radius 3 about the origin, a quarter turn from each whole parameter 0 to 4 to
/// the next.
fn circle(f: &mut Iges, span: [f64; 2]) -> i64 {
    let knots = [0., 0., 0., 1., 1., 2., 2., 3., 3., 4., 4., 4.];
    let h = 0.5_f64.sqrt();
    let net = [
        ([3.0, 0.0, 0.0], 1.0),
        ([3.0, 3.0, 0.0], h),
        ([0.0, 3.0, 0.0], 1.0),
        ([-3.0, 3.0, 0.0], h),
        ([-3.0, 0.0, 0.0], 1.0),
        ([-3.0, -3.0, 0.0], h),
        ([0.0, -3.0, 0.0], 1.0),
        ([3.0, -3.0, 0.0], h),
        ([3.0, 0.0, 0.0], 1.0),
    ];
    quadratic(f, &knots, &net, span)
}

/// How a face names the curves around it.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Bounds {
    /// A trimmed surface (144) over a curve on the surface (142).
    OnSurface,
    /// A bounded surface (143) over a boundary (141).
    Boundary,
    /// A face (510) of a shell, its edges (504) between vertices.
    Edges,
}

/// The file of a face of the plane z = 0 inside `ring`: each curve with its two ends.
fn plane_face(f: Iges, ring: &[(i64, [V; 2])], how: Bounds) -> String {
    plane_face_against(f, ring, how, 0)
}

/// [`plane_face`] whose curve `against` runs against the loop.
fn plane_face_against(mut f: Iges, ring: &[(i64, [V; 2])], how: Bounds, against: i64) -> String {
    let base = f.patch([
        [-9.0, -9.0, 0.0],
        [9.0, -9.0, 0.0],
        [-9.0, 70.0, 0.0],
        [9.0, 70.0, 0.0],
    ]);
    let ints = |v: &[i64]| v.iter().map(i64::to_string).collect::<Vec<_>>();
    let n = ring.len() as i64;
    match how {
        Bounds::OnSurface => {
            let mut c = vec![n];
            c.extend(ring.iter().map(|(c, _)| *c));
            let c = f.add(102, 0, 0, &ints(&c));
            let on = f.add(142, 0, 0, &ints(&[1, base, 0, c, 2]));
            f.add(144, 0, 0, &ints(&[base, 1, 0, on]));
        }
        Bounds::Boundary => {
            let mut b = vec![0, 2, base, n];
            for (c, _) in ring {
                b.extend([*c, if *c == against { 2 } else { 1 }, 0]);
            }
            let b = f.add(141, 0, 0, &ints(&b));
            f.add(143, 0, 0, &ints(&[0, base, 1, b]));
        }
        Bounds::Edges => {
            let mut v = vec![(2 * n).to_string()];
            for (c, [a, b]) in ring {
                let ends = if *c == against { [b, a] } else { [a, b] };
                v.extend(ends.iter().flat_map(|p| Iges::reals(*p)));
            }
            let v = f.add(502, 1, 0, &v);
            let (mut e, mut l) = (vec![n], vec![n]);
            for (k, (c, _)) in (1..).zip(ring) {
                e.extend([*c, v, 2 * k - 1, v, 2 * k]);
            }
            let e = f.add(504, 1, 0, &ints(&e));
            for (k, (c, _)) in (1..).zip(ring) {
                l.extend([0, e, k, i64::from(*c != against), 0]);
            }
            let l = f.add(508, 1, 0, &ints(&l));
            let face = f.add(510, 1, 0, &ints(&[base, 1, 1, l]));
            f.add(514, 2, 0, &ints(&[1, face, 1]));
        }
    }
    f.text()
}

/// The area read from `text`, nothing skipped.
fn area_of(text: &str) -> f64 {
    let (imp, tr) = import_all(text);
    assert!(tr.skipped.is_empty(), "{:?}", tr.skipped);
    imp.built.iter().map(|b| surface_area(&b.body)).sum()
}

const EVERY: [Bounds; 3] = [Bounds::OnSurface, Bounds::Boundary, Bounds::Edges];

/// Some files state 0 and 1 for every spline, over knots that run from 0 to 5. The curve is that
/// part where it ends at its neighbours, or at its edge's vertices, and else the whole spline.
#[test]
fn a_stated_range_that_does_not_fit_the_face_is_not_its_curves() {
    let knots = [0., 0., 0., 1., 2., 3., 4., 5., 5., 5.];
    for how in EVERY {
        for (span, [a, b]) in [
            ([0.0, 1.0], [0.0, 5.0]),
            ([0.0, 1.0], [0.0, 1.0]),
            ([0.0, 5.0], [0.0, 5.0]),
            // A range of almost nothing, just wide enough to be one.
            ([2.0, 2.0 + 6e-9], [0.0, 5.0]),
        ] {
            let mut f = Iges::default();
            let top = parabola(&mut f, 2, &knots, span, 1.0);
            let at = |x: f64, y: f64| [x, y, 0.0];
            let mut ring = vec![(top, [at(a, a * a), at(b, b * b)])];
            let mut corners = vec![at(b, b * b), at(b, 0.0), at(a, 0.0), at(a, a * a)];
            corners.dedup();
            for w in corners.windows(2) {
                ring.push((f.line(w[0], w[1]), [w[0], w[1]]));
            }
            let got = area_of(&plane_face(f, &ring, how));
            let want = (b * b * b - a * a * a) / 3.0;
            assert!(
                (got - want).abs() < 1e-7 * want,
                "{how:?} {span:?}, {a} to {b}: {got}, not {want}"
            );
        }
    }
}

/// The area under the parabola from 2 to `end`, whose upper side states the range `span` of the
/// knots 2 to 4, the loop running either way round.
fn area_to(end: f64, span: [f64; 2], how: Bounds, turned: bool) -> f64 {
    let mut f = Iges::default();
    let top = parabola(&mut f, 2, &[2., 2., 2., 3., 4., 4., 4.], span, 1.0);
    let at = |x: f64, y: f64| [x, y, 0.0];
    let mut corners = [at(2.0, 4.0), at(end, end * end), at(end, 0.0), at(2.0, 0.0)];
    if turned {
        corners.swap(0, 1);
        corners.swap(2, 3);
    }
    let [a, b, c, d] = corners;
    let mut ring = vec![(top, [a, b])];
    for (p, q) in [(b, c), (c, d), (d, a)] {
        ring.push((f.line(p, q), [p, q]));
    }
    area_of(&plane_face_against(
        f,
        &ring,
        how,
        if turned { top } else { 0 },
    ))
}

/// A stated range that ends a little short of its corner could be stretched onto it. Where the
/// whole spline meets the corner as it is, that is the curve; where the part does, the part is.
#[test]
fn a_curve_that_meets_its_corner_beats_one_that_could_be_moved_there() {
    for how in EVERY {
        for turned in [false, true] {
            for (end, stated) in [(4.0, 3.99), (4.0, 3.9999), (4.0, 3.98), (3.99, 3.99)] {
                let got = area_to(end, [2.0, stated], how, turned);
                let want = (end * end * end - 8.0) / 3.0;
                assert!(
                    (got - want).abs() < 1e-9 * want,
                    "{how:?}, turned {turned}, to {end}, stated {stated}: {got}, not {want}"
                );
            }
        }
    }
}

/// Where neither the part nor the whole spline meets the corner, the nearer one is taken.
#[test]
fn of_two_curves_that_miss_their_corner_the_nearer_is_taken() {
    for how in EVERY {
        for turned in [false, true] {
            for (end, whole) in [(3.998, true), (3.992, false)] {
                let got = area_to(end, [2.0, 3.99], how, turned);
                let as_whole = area_to(end, [2.0, 4.0], how, turned);
                assert_eq!(
                    got == as_whole,
                    whole,
                    "{how:?}, turned {turned}, to {end}: {got}, whole {as_whole}"
                );
            }
        }
    }
}

/// A gap elsewhere in the loop, which both readings have, doesn't cost a part its range.
#[test]
fn a_gap_elsewhere_in_the_loop_leaves_a_stated_range_alone() {
    for how in [Bounds::OnSurface, Bounds::Boundary] {
        let mut f = Iges::default();
        let top = parabola(&mut f, 2, &[2., 2., 2., 3., 4., 4., 4.], [2.0, 3.0], 1.0);
        let at = |x: f64, y: f64| [x, y, 0.0];
        let mut ring = vec![(top, [at(2.0, 4.0), at(3.0, 9.0)])];
        for (p, q) in [
            (at(3.0, 9.0), at(3.0, 0.04)),
            (at(3.0, 0.0), at(2.0, 0.0)),
            (at(2.0, 0.0), at(2.0, 4.0)),
        ] {
            ring.push((f.line(p, q), [p, q]));
        }
        let got = area_of(&plane_face(f, &ring, how));
        assert!((got - 19.0 / 3.0).abs() < 0.03, "{how:?}: {got}");
    }
}

/// A closed spline cut to a part of itself is that part and no longer closed; one that states a
/// range past its own start is still the whole.
#[test]
fn a_part_of_a_closed_spline_curve_bounds_its_face() {
    let disc = 9.0 * PI;
    for how in EVERY {
        for (span, half) in [([1.0, 3.0], true), ([0.0, 4.0], false), ([1.0, 5.0], false)] {
            let mut f = Iges::default();
            let round = circle(&mut f, span);
            let ring = if half {
                let (a, b) = ([0.0, 3.0, 0.0], [0.0, -3.0, 0.0]);
                vec![(round, [a, b]), (f.line(b, a), [b, a])]
            } else {
                vec![(round, [[3.0, 0.0, 0.0]; 2])]
            };
            let got = area_of(&plane_face(f, &ring, how));
            let want = if half { disc / 2.0 } else { disc };
            assert!(
                (got - want).abs() < 1e-6 * want,
                "{how:?} {span:?}: {got}, not {want}"
            );
        }
    }
}

/// An edge that runs over the start of its closed spline states an end past the knots. Its
/// vertices bound the whole spline.
#[test]
fn an_edge_over_the_start_of_a_closed_spline_ends_at_its_vertices() {
    let mut f = Iges::default();
    let round = circle(&mut f, [3.0, 5.0]);
    let (a, b) = ([0.0, -3.0, 0.0], [0.0, 3.0, 0.0]);
    let ring = [(round, [a, b]), (f.line(b, a), [b, a])];
    let got = area_of(&plane_face(f, &ring, Bounds::Edges));
    close(got, 4.5 * PI, 1e-6);
}

/// An edge that is a part of its spline is written with its range, and read back the same.
#[test]
fn an_edge_on_a_part_of_a_spline_round_trips() {
    let knots = [0., 0., 0., 1., 2., 3., 4., 5., 5., 5.];
    let mut f = Iges::default();
    let top = parabola(&mut f, 2, &knots, [0.0, 5.0], 1.0);
    let ring = [
        [1.5, 2.25, 0.0],
        [3.5, 12.25, 0.0],
        [3.5, 0.0, 0.0],
        [1.5, 0.0, 0.0],
    ];
    let mut sides = vec![(top, [ring[0], ring[1]])];
    for (a, b) in [(ring[1], ring[2]), (ring[2], ring[3]), (ring[3], ring[0])] {
        sides.push((f.line(a, b), [a, b]));
    }
    let (imp, _) = import_all(&plane_face(f, &sides, Bounds::Edges));
    let want = (3.5 * 3.5 * 3.5 - 1.5 * 1.5 * 1.5) / 3.0;
    assert_eq!(imp.built.len(), 1);
    close(surface_area(&imp.built[0].body), want, 1e-7);
    close(area_of(&write(&imp.built[0].body, "part")), want, 1e-7);
}

/// A surface swept (122) along a spline runs from where the spline is stated to start to the
/// point given: the wall over `y = x^2` from 1 to 2, 3 high, on a spline that begins at 0.
#[test]
fn a_swept_surface_starts_at_its_curves_start_parameter() {
    let knots = [0., 0., 0., 1., 2., 3., 3., 3.];
    let mut f = Iges::default();
    let side = |f: &mut Iges, z: f64| {
        let net: Vec<(V, f64)> = (0..5)
            .map(|i| (knots[i + 1], knots[i + 2]))
            .map(|(a, b)| ([0.5 * (a + b), a * b, z], 1.0))
            .collect();
        quadratic(f, &knots, &net, [1.0, 2.0])
    };
    let (low, high) = (side(&mut f, 0.0), side(&mut f, 3.0));
    let (a, b) = ([1.0, 1.0, 0.0], [2.0, 4.0, 0.0]);
    let up = |p: V| [p[0], p[1], 3.0];
    let mut wall = vec![low.to_string()];
    wall.extend(Iges::reals(&up(a)));
    let wall = f.add(122, 0, 0, &wall);
    let ints = |v: &[i64]| v.iter().map(i64::to_string).collect::<Vec<_>>();
    let (rise, fall) = (f.line(b, up(b)), f.line(up(a), a));
    let ring = f.add(102, 0, 0, &ints(&[4, low, rise, high, fall]));
    let on = f.add(142, 0, 0, &ints(&[1, wall, 0, ring, 2]));
    f.add(144, 0, 0, &ints(&[wall, 1, 0, on]));
    let length = |x: f64| 0.5 * x * (1.0 + 4.0 * x * x).sqrt() + fmath::asinh(2.0 * x) / 4.0;
    close(area_of(&f.text()), 3.0 * (length(2.0) - length(1.0)), 1e-6);
}
