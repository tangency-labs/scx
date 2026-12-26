// Written for solidcorex.
//! A STEP file without its end, read as far as its records are whole
//! (`scx_p21::ParseOptions::taking_cut_off`): the bodies whose records are all there come in,
//! and no body with some of them missing comes in as a closed one. The truths are closed forms
//! (a plate with a hole, a block with a cavity) and the file's own list of records.

#![allow(
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceSide};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::Stop;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_p21::units::Units;
use scx_p21::{EndsEarly, Exchange, P21Error, ParseOptions, Refusal, Unwatched, parse, parse_as};
use scx_step::write::{Body, WriteOptions, write_bodies};
use scx_step::{Import, ImportWarning, ReadOptions, SolidOrSheet, import};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn at(o: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

/// Runs `f` with a context in the default document.
fn run<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// Plate 40 x 24 x 10 with a through hole of diameter 6: 7 faces.
fn plate() -> Brep {
    run(|cx| {
        let plate = scx_make::block(&at([0.0; 3]), [40.0, 24.0, 10.0].map(mm), cx)
            .unwrap()
            .body;
        let pin = scx_make::cylinder(&at([20.0, 12.0, -1.0]), mm(3.0), mm(12.0), cx)
            .unwrap()
            .body;
        boolean(&plate, &pin, BooleanOp::Subtract, cx).unwrap().body
    })
}

const PLATE: (usize, f64) = (7, 40.0 * 24.0 * 10.0 - PI * 9.0 * 10.0);

/// Block 40 x 24 x 10 with a cavity of 4 x 4 x 4 inside: 12 faces in two shells.
fn hollow() -> Brep {
    run(|cx| {
        let block = scx_make::block(&at([0.0; 3]), [40.0, 24.0, 10.0].map(mm), cx)
            .unwrap()
            .body;
        let inner = scx_make::block(&at([10.0, 10.0, 3.0]), [4.0; 3].map(mm), cx)
            .unwrap()
            .body;
        boolean(&block, &inner, BooleanOp::Subtract, cx)
            .unwrap()
            .body
    })
}

const HOLLOW: (usize, f64) = (12, 40.0 * 24.0 * 10.0 - 64.0);

fn written(body: &Brep) -> String {
    run(|cx| {
        write_bodies(
            "part",
            &[Body::new("part", body)],
            &WriteOptions::default(),
            cx,
        )
    })
    .unwrap()
    .into_parts()
    .0
    .text
}

fn taking_cut_off(text: &str) -> Result<Exchange, P21Error> {
    let options = ParseOptions::default().taking_cut_off();
    Ok(parse_as(text, &options, &Unwatched)?.exchange)
}

fn volume(b: &Brep) -> f64 {
    run(|cx| {
        let spec = MassSpec::new(RelAccuracy::new(1e-9).unwrap());
        mass(b, &spec, cx.scratch, &mut cx.budget(), cx.stop)
            .unwrap()
            .volume
    })
}

/// Whether some face of `b` bounds material.
fn has_material(b: &Brep) -> bool {
    b.faces().any(|f| {
        FaceSide::BOTH
            .iter()
            .any(|&side| f.shell(side).region().is_solid())
    })
}

/// The one body of `got` is the whole part.
fn assert_whole(got: &Import, (faces, vol): (usize, f64), at: &str) {
    assert_eq!(got.built.len(), 1, "{at}: {:?}", got.unbuilt);
    let b = &got.built[0];
    assert_eq!(b.kind, SolidOrSheet::Solid, "{at}");
    assert_eq!(b.body.faces().len(), faces, "{at}");
    let v = volume(&b.body);
    assert!((v - vol).abs() <= 1e-9 * vol, "{at}: {v} for {vol}");
}

/// The plate's file without its last two lines (`ENDSEC;` and `END-ISO-10303-21;`): refused
/// as ever without the option, and the whole plate with it, nothing missing.
#[test]
fn a_plate_without_its_last_two_lines_is_whole() {
    let text = written(&plate());
    let short = text
        .strip_suffix("ENDSEC;\nEND-ISO-10303-21;\n")
        .expect("the writer's last two lines");
    assert_eq!(
        parse(short).unwrap_err(),
        P21Error::Refused(Refusal::MissingEnd)
    );
    let ex = taking_cut_off(short).unwrap();
    assert_eq!(
        ex.ends_early,
        Some(EndsEarly {
            line: short.lines().count() + 1,
            references: 0,
            records: 0
        })
    );
    let got = run(|cx| import(&ex, &ReadOptions::default(), cx)).unwrap();
    assert_whole(&got, PLATE, "plate");
    // The import says it too: a caller that reads only the report hears of it.
    assert_eq!(
        got.read.report.warnings,
        [ImportWarning::EndsEarly(ex.ends_early.unwrap())]
    );
    assert!((PLATE.1 - 9317.257).abs() < 1e-3);
}

/// `text`'s DATA records, one line each, and what stands before them.
fn records(text: &str) -> (String, Vec<&str>) {
    let (head, data) = text.split_once("DATA;\n").unwrap();
    let data = data.strip_suffix("ENDSEC;\nEND-ISO-10303-21;\n").unwrap();
    let lines: Vec<&str> = data.lines().collect();
    assert!(lines.iter().all(|l| l.starts_with('#') && l.ends_with(';')));
    (format!("{head}DATA;\n"), lines)
}

/// A file cut before each of its records, and within it, never gives a closed solid with
/// faces missing: every body with material is the whole part. Every import of one says first
/// that the file ends early, whatever it gave. The records stand as the writer
/// leaves them (what a record names comes before it) and the other way round (as many systems
/// write), and the read is plain or takes every liberty the caller can give it.
#[test]
fn a_file_cut_in_the_middle_never_gives_a_solid_with_faces_missing() {
    let lenient = ReadOptions::default()
        .assuming_units(Units::default())
        .closing_gaps()
        .healing()
        .keeping_refused_as_surfaces();
    for (name, body, truth) in [("plate", plate(), PLATE), ("hollow", hollow(), HOLLOW)] {
        let text = written(&body);
        let (head, lines) = records(&text);
        let backwards: Vec<&str> = lines.iter().rev().copied().collect();
        for (order, lines) in [("forwards", lines), ("backwards", backwards)] {
            let (mut partly, mut whole, mut refused) = (0, 0, 0);
            let mut so_far = head.clone();
            for (k, line) in lines.iter().enumerate() {
                // Within the record, its first half, and before it: the same is read.
                let short = format!("{so_far}{}", &line[..line.len() / 2]);
                assert_eq!(taking_cut_off(&so_far), taking_cut_off(&short));
                so_far.push_str(line);
                so_far.push('\n');
                let ex = match taking_cut_off(&short) {
                    Ok(ex) => ex,
                    Err(e) => {
                        assert_eq!((k, e), (0, P21Error::Refused(Refusal::MissingEnd)));
                        continue;
                    }
                };
                assert_eq!(ex.len(), k);
                assert!(ex.ends_early.is_some());
                for opts in [ReadOptions::default(), lenient] {
                    let at = format!("{name} {order}, {k} of {} records", lines.len());
                    let Ok(got) = run(|cx| import(&ex, &opts, cx)) else {
                        refused += 1;
                        continue;
                    };
                    let said = got.read.report.warnings.first();
                    let early = ex.ends_early.map(ImportWarning::EndsEarly);
                    assert_eq!(said, early.as_ref(), "{at}");
                    if got.built.iter().any(|b| has_material(&b.body)) {
                        assert_whole(&got, truth, &at);
                        whole += 1;
                    } else {
                        assert!(
                            got.built.iter().all(|b| b.kind == SolidOrSheet::Sheet),
                            "{at}"
                        );
                        partly += 1;
                    }
                }
            }
            // After the last record, and within what closes the file.
            for end in ["", "ENDSEC;\n", "ENDSEC;\nEND-ISO-10303-21"] {
                let ex = taking_cut_off(&format!("{so_far}{end}")).unwrap();
                let got = run(|cx| import(&ex, &ReadOptions::default(), cx)).unwrap();
                assert_whole(&got, truth, end);
                let early = ImportWarning::EndsEarly(ex.ends_early.unwrap());
                assert_eq!(got.read.report.warnings, [early], "{name} {order} {end}");
            }
            eprintln!("{name} {order}: {refused} refused, {partly} without a solid, {whole} whole");
            assert!(partly > 0 && whole > 0, "{name} {order}: {partly}, {whole}");
        }
    }
}

/// A closed shell no solid lists is material in a file that has its end, also where the file
/// breaks off in a signature after that: no record is missing then. Without the end keyword
/// the solid may be, and the shell is a surface.
#[test]
fn a_loose_shell_is_material_unless_the_end_keyword_is_missing() {
    let text = written(&plate());
    let (head, lines) = records(&text);
    let solid = lines
        .iter()
        .position(|l| l.contains("MANIFOLD_SOLID_BREP("))
        .unwrap();
    let short = format!("{head}{}\n", lines[..solid].join("\n"));
    let opts = ReadOptions::default().assuming_units(Units::default());
    for (end, material) in [
        ("ENDSEC;\nEND-ISO-10303-21;\n", true),
        ("ENDSEC;\nEND-ISO-10303-21;\nSIGNATURE;abc", true),
        ("ENDSEC;\nEND-ISO-10303-21;\n/* and", true),
        ("ENDSEC;\nEND-ISO-10303-21", false),
        ("", false),
    ] {
        let ex = taking_cut_off(&format!("{short}{end}")).unwrap();
        let got = run(|cx| import(&ex, &opts, cx)).unwrap();
        assert_eq!(got.built.len(), 1, "{end}: {:?}", got.unbuilt);
        let b = &got.built[0].body;
        assert_eq!(b.faces().len(), PLATE.0, "{end}");
        assert_eq!(has_material(b), material, "{end}");
    }
}
