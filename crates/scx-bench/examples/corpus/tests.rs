// Written for solidcorex. Apache-2.0.
//! The runner on files written here: the truths are closed forms (a box's 30, a cylinder's
//! pi r^2 h) and the manifest's own hashes, never a number the pin wrote.

use scx_brep::op::PlainCx;
use std::f64::consts::PI;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_num::budget::Stop;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_step::write::{Body, Child, Part as WritePart, WriteOptions, write, write_bodies};

use super::*;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn origin() -> Frame {
    Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn written(name: &str, b: &Brep) -> String {
    let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    write_bodies(
        name,
        &[Body::new(name, b)],
        &WriteOptions::default(),
        &mut cx,
    )
    .unwrap()
    .into_parts()
    .0
    .text
}

fn block_text() -> String {
    let b = scx_make::block(
        &origin(),
        [2.0, 3.0, 5.0].map(mm),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap();
    written("block", &b.body)
}

fn cylinder_text() -> String {
    let c = scx_make::cylinder(
        &origin(),
        mm(2.0),
        mm(7.0),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap();
    written("cylinder", &c.body)
}

fn input<'a>(name: &'a str, text: &'a str, truth: Option<f64>) -> Input<'a> {
    Input {
        name,
        source: source_of(name),
        sha256: "0",
        text,
        truth,
    }
}

fn no_pin() -> Options {
    Options {
        pin: false,
        ..Options::default()
    }
}

#[test]
fn a_box_imports_and_every_measure_passes() {
    let text = block_text();
    let row = measure(
        &input("gen/block.stp", &text, Some(30.0)),
        &Options::default(),
    );
    assert_eq!(
        row.outcome.category,
        Category::Imported,
        "{:?}",
        row.outcome
    );
    assert_eq!((row.bodies, row.built, row.raises), (1, 1, 0));
    assert_eq!(row.check, run::Tally { pass: 1, of: 1 });
    assert_eq!(row.contract, run::Tally { pass: 1, of: 1 });
    assert_eq!(
        row.volume_check,
        run::VolumeCheck::Within,
        "{:?}",
        row.volume
    );
    assert_eq!(row.deterministic, Some(true));
    assert_eq!(row.round_trip, Some(Ok(())));
    assert!(row.passes());
    // The pin reads a box too: the smoke column says both did.
    assert_eq!(row.smoke(), "both");
}

#[test]
fn a_wrong_truth_is_off_and_the_row_does_not_pass() {
    let text = block_text();
    let row = measure(&input("gen/block.stp", &text, Some(31.0)), &no_pin());
    assert_eq!(row.volume_check, run::VolumeCheck::Off);
    assert!(!row.passes());
    assert_eq!(row.smoke(), "-");
}

#[test]
fn a_cylinder_volume_is_pi_r_squared_h() {
    let text = cylinder_text();
    let row = measure(
        &input("gen/cylinder.stp", &text, Some(PI * 4.0 * 7.0)),
        &no_pin(),
    );
    assert_eq!(
        row.outcome.category,
        Category::Imported,
        "{:?}",
        row.outcome
    );
    assert_eq!(
        row.volume_check,
        run::VolumeCheck::Within,
        "{:?} {:?}",
        row.volume,
        row.volume_error
    );
    assert!(row.passes());
}

#[test]
fn a_file_that_does_not_parse_is_refused_with_its_cause() {
    let row = measure(
        &input("gen/bad.stp", "this is not a STEP file", None),
        &no_pin(),
    );
    assert_eq!(row.outcome.category, Category::Refused, "{:?}", row.outcome);
    assert!(!row.outcome.cause.is_empty());
    assert_eq!(row.built, 0);
    assert!(row.round_trip.is_none() && row.deterministic.is_none());
}

#[test]
fn a_file_with_no_bodies_is_refused_not_dropped() {
    let text = block_text();
    // The header only: the data section lists nothing to read.
    let head = text.split("DATA;").next().unwrap();
    let empty = format!("{head}DATA;\nENDSEC;\nEND-ISO-10303-21;\n");
    let row = measure(&input("gen/empty.stp", &empty, None), &no_pin());
    assert_eq!(row.outcome.category, Category::Refused, "{:?}", row.outcome);
    assert_eq!(row.bodies, 0);
}

#[test]
fn the_tsv_row_has_a_cell_for_every_header_column() {
    let text = block_text();
    let row = measure(
        &input("gen/block.stp", &text, Some(30.0)),
        &Options::default(),
    );
    let line = row.tsv();
    assert_eq!(line.split('\t').count(), Row::HEADER.split('\t').count());
    assert!(line.starts_with("gen/block.stp\tgen\t"));
    assert!(line.contains("\timported\t"));
    // Bad files give a full row too, with dashes for what was not measured.
    let bad = measure(&input("gen/bad.stp", "x", None), &no_pin()).tsv();
    assert_eq!(bad.split('\t').count(), Row::HEADER.split('\t').count());
}

#[test]
fn the_gate_names_what_it_lacks() {
    let text = block_text();
    let good = measure(&input("mfcad/a.step", &text, Some(30.0)), &no_pin());
    assert!(gate(std::slice::from_ref(&good)).is_empty());
    // A refused file fails the gate on the MFCAD sample and off it.
    let bad = measure(&input("mfcad/b.step", "x", None), &no_pin());
    assert_eq!(gate(&[good.clone(), bad]).len(), 1);
    let other = measure(&input("nist-pmi/c.stp", "x", None), &no_pin());
    assert_eq!(gate(&[good.clone(), other]).len(), 1);
    // A skip for a pending kind off the sample is allowed; on it, it is not.
    let mut skipped = good.clone();
    skipped.outcome.category = Category::SkippedPending;
    skipped.source = "nist-pmi".to_owned();
    assert!(gate(std::slice::from_ref(&skipped)).is_empty());
    skipped.source = "mfcad".to_owned();
    assert_eq!(gate(&[skipped]).len(), 1);
    // A row whose imported body fails a measure fails it everywhere.
    let mut off = good;
    off.volume_check = run::VolumeCheck::Off;
    assert_eq!(gate(&[off]).len(), 1);
}

#[test]
fn the_summary_totals_add_up_to_the_files() {
    let text = block_text();
    let rows = [
        measure(&input("gen/a.stp", &text, None), &no_pin()),
        measure(&input("gen/b.stp", "x", None), &no_pin()),
    ];
    let s = summary(&rows);
    assert!(s.starts_with("files: 2\n"), "{s}");
    let total: usize = Category::ALL
        .iter()
        .map(|c| rows.iter().filter(|r| r.outcome.category == *c).count())
        .sum();
    assert_eq!(total, rows.len());
}

#[test]
fn sha256_matches_the_standard_vectors() {
    assert_eq!(
        sha256_hex(b""),
        "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855"
    );
    assert_eq!(
        sha256_hex(b"abc"),
        "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad"
    );
}

#[test]
fn the_cache_is_checked_against_the_manifest_before_anything_is_scored() {
    let dir = std::env::temp_dir().join(format!("scx-corpus-cache-{}", std::process::id()));
    let text = block_text();
    std::fs::create_dir_all(dir.join("gen")).unwrap();
    std::fs::write(dir.join("gen/block.stp"), &text).unwrap();
    let sha = sha256_hex(text.as_bytes());
    let manifest = format!(
        "name\turl\tsha256\tsize\tlicence\tpart\n\
         gen/block.stp\thttps://example.invalid/block.stp\t{sha}\t{}\tours\tfile\n\
         gen/.archive/all.zip\thttps://example.invalid/all.zip\t{sha}\t1\tours\tarchive\n\
         gen/missing.stp\thttps://example.invalid/missing.stp\t{sha}\t1\tours\tfile\n",
        text.len()
    );
    let rows = parse_manifest(&manifest).unwrap();
    let opts = no_pin();
    let refs = parse_references(&format!("# sha\tvolume\twhere\n{sha}\t30.0\tclosed form\n"));

    // The archive row is not a file to score; a prefix selects.
    assert_eq!(selected(&rows, &[]).len(), 2);
    let block_only = selected(&rows, &["gen/block".to_owned()]);
    let scored = run_all(&dir, &block_only, &refs, &opts).unwrap();
    assert_eq!(scored.len(), 1);
    assert_eq!(scored[0].truth, Some(30.0));
    assert!(scored[0].passes(), "{:?}", scored[0].outcome);

    // A file that is not there names itself and the command that fetches it.
    let err = run_all(&dir, &selected(&rows, &[]), &refs, &opts).unwrap_err();
    assert!(
        err.contains("gen/missing.stp") && err.contains("corpus fetch"),
        "{err}"
    );

    // A file that drifted is an error, not a score.
    std::fs::write(dir.join("gen/block.stp"), format!("{text} ")).unwrap();
    let err = run_all(&dir, &block_only, &refs, &opts).unwrap_err();
    assert!(
        err.contains("gen/block.stp") && err.contains("the manifest has"),
        "{err}"
    );
    std::fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn the_bundled_manifest_and_references_parse_and_select_the_corpus_files() {
    let rows = parse_manifest(MANIFEST).unwrap();
    let files = selected(&rows, &[]);
    assert!(files.len() > 500 && files.iter().all(|r| r.part != Part::Archive));
    // Licences and truth files are in the manifest but are not scored.
    assert!(rows.iter().any(|r| r.name.ends_with("LICENSE")));
    assert!(files.iter().all(|r| is_step(&r.name)));
    let nist = selected(&rows, &["nist-pmi".to_owned()]);
    assert!(!nist.is_empty() && nist.iter().all(|r| source_of(&r.name) == "nist-pmi"));
    let refs = parse_references(REFERENCES);
    assert!(!refs.is_empty());
    // Every reference names a file the manifest lists.
    for sha in refs.keys() {
        assert!(rows.iter().any(|r| &r.sha256 == sha), "{sha}");
    }
}

#[test]
fn arguments_select_options_and_prefixes() {
    let a = parse_args(
        [
            "--cache", "dir", "--limit", "3", "--no-pin", "--gate", "mfcad", "nist-pmi",
        ]
        .map(String::from),
    )
    .unwrap();
    assert_eq!(a.cache.as_deref(), Some(Path::new("dir")));
    assert_eq!((a.limit, a.no_pin, a.gate), (Some(3), true, true));
    assert_eq!(a.prefixes, ["mfcad", "nist-pmi"]);
    assert!(parse_args(["--nope".to_owned()]).is_err());
    assert!(parse_args(["--cache".to_owned()]).is_err());
}

#[test]
fn a_part_placed_twice_holds_its_volume_twice() {
    // One 2 x 3 x 5 box used by two occurrences of an assembly: the file holds 2 * 30.
    let b = scx_make::block(
        &origin(),
        [2.0, 3.0, 5.0].map(mm),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap();
    let at = |x: f64| {
        Frame::new(
            Point3::new(x, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap()
    };
    let parts = [
        WritePart {
            name: "leaf",
            part_number: "",
            revision: "",
            bodies: vec![Body::new("box", &b.body)],
            children: Vec::new(),
            ..WritePart::default()
        },
        WritePart {
            name: "assembly",
            part_number: "",
            revision: "",
            bodies: Vec::new(),
            children: vec![
                Child {
                    name: "a",
                    ..Child::new(0, at(10.0))
                },
                Child {
                    name: "b",
                    ..Child::new(0, at(20.0))
                },
            ],
            ..WritePart::default()
        },
    ];
    let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let text = write(&parts, 1, &WriteOptions::default(), &mut cx)
        .unwrap()
        .into_parts()
        .0
        .text;
    let row = measure(&input("gen/asm.stp", &text, Some(60.0)), &no_pin());
    assert_eq!(
        row.outcome.category,
        Category::Imported,
        "{:?}",
        row.outcome
    );
    assert_eq!(row.built, 1, "the body is built once");
    assert_eq!(
        row.volume_check,
        run::VolumeCheck::Within,
        "{:?}",
        row.volume
    );
}
