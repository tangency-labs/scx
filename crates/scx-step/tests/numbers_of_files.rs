// Written for solidcorex. Apache-2.0.
//! The numbers of the bodies and faces of the STEP files in `tests/data` ([`Numbering::File`],
//! PF13036), held in `tests/data/numbers.txt`: an application finds saved picks by them, so a
//! line of that file never changes. A later version may name a piece, a wall or a left-out face
//! otherwise, and then the change to the line says so; a number that is a place in the file may
//! come to name a face that was left out, but never another entity. A file added to the folder is
//! only asked about once its lines are added there.

#![allow(clippy::unwrap_used, clippy::panic, clippy::expect_used)]

use std::fmt::Write as _;
use std::path::Path;

use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_num::budget::Stop;
use scx_step::{Became, Built, ReadOptions, import};

/// Each face of `b` by its number: the entity it came of, `+` before a piece's or a wall's; then
/// each listed face that is not one face of the body alone.
fn line(b: &Built) -> String {
    let mut out = format!(
        "  body {} #{} of {}:",
        b.number,
        b.entity,
        b.source.listed()
    );
    let mut faces: Vec<_> = b
        .body
        .faces()
        .map(scx_brep::Face::id)
        .zip(b.face_numbers())
        .collect();
    faces.sort_unstable_by_key(|f| f.1);
    for (id, number) in faces {
        let entity = b.faces.iter().find(|f| f.1 == id).map_or(0, |f| f.0);
        let made = if number < b.source.listed() { "" } else { "+" };
        write!(out, " {number}={made}{entity}").unwrap();
    }
    for f in b.source_faces() {
        let what = match f.became {
            Became::Face(_) => continue,
            Became::Split(pieces) => format!("in {} pieces", pieces.len()),
            Became::Joined { numbers, .. } => {
                let with: Vec<usize> = (numbers.iter().copied())
                    .filter(|n| *n != f.number)
                    .collect();
                format!("with {with:?}")
            }
            Became::LeftOut => "left out".to_owned(),
            other => panic!("{other:?}"),
        };
        write!(out, " | {} #{} {what}", f.number, f.entity).unwrap();
    }
    out
}

#[test]
fn the_numbers_of_the_test_files_stay() {
    let data = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data");
    let want = std::fs::read_to_string(data.join("numbers.txt")).unwrap();
    // Only the files it names.
    let files = want.lines().filter(|l| !l.starts_with(' '));
    let opts = ReadOptions::default()
        .healing()
        .closing_gaps()
        .keeping_refused_as_surfaces();
    let mut got = String::new();
    for file in files {
        let text = std::fs::read_to_string(data.join(file)).unwrap();
        let ex = scx_p21::parse(&text).unwrap().exchange;
        let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
        let mut scratch = Scratch::default();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let made = import(&ex, &opts, &mut cx).unwrap();
        writeln!(got, "{file}").unwrap();
        for b in made.all_built() {
            writeln!(got, "{}", line(b)).unwrap();
        }
        for number in made.unbuilt_numbers() {
            writeln!(got, "  body {number} not built").unwrap();
        }
    }
    if got != want {
        let now = Path::new(env!("CARGO_TARGET_TMPDIR")).join("numbers.txt");
        std::fs::write(&now, &got).unwrap();
        let (n, (now_line, was)) = (got.lines().zip(want.lines()).enumerate())
            .find(|(_, (a, b))| a != b)
            .unwrap_or((0, ("another count of lines", "")));
        panic!(
            "line {}:\n{now_line}\nwas\n{was}\nall of it: {}",
            n + 1,
            now.display()
        );
    }
}
