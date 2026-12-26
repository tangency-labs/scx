// Written for solidcorex. Apache-2.0.
//! A file that writes its entities by their short names (ISO 10303-21 §12.2.11) reads as the
//! same file with the long ones (scx#292). The files are a 20 x 30 x 10 block and a cylinder of
//! radius 5 and height 20 as scx writes them, with the names replaced; the truths are
//! 20 * 30 * 10 and pi * 5^2 * 20 cubic length units, 6 and 3 faces.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;
use std::collections::BTreeSet;

use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_p21::parse;
use scx_step::write::{Body, WriteOptions, write_bodies};
use scx_step::{Import, ReadOptions, SolidOrSheet, import};
use scx_stitch::open_edges;

/// Every entity the two files write, with its short name in ISO's list
/// (<https://standards.iso.org/iso/10303/tech/short_names/short-names.txt>).
const NAMES: [(&str, &str); 47] = [
    ("ABSR", "ADVANCED_BREP_SHAPE_REPRESENTATION"),
    ("ADVFC", "ADVANCED_FACE"),
    ("APPCNT", "APPLICATION_CONTEXT"),
    ("APPRDF", "APPLICATION_PROTOCOL_DEFINITION"),
    ("ARUNT", "AREA_UNIT"),
    ("A2PL3D", "AXIS2_PLACEMENT_3D"),
    ("CRTPNT", "CARTESIAN_POINT"),
    ("CIRCLE", "CIRCLE"),
    ("CLSSHL", "CLOSED_SHELL"),
    ("CYLSRF", "CYLINDRICAL_SURFACE"),
    ("DRVUNT", "DERIVED_UNIT"),
    ("DRUNEL", "DERIVED_UNIT_ELEMENT"),
    ("DRCTN", "DIRECTION"),
    ("EDGCRV", "EDGE_CURVE"),
    ("EDGLP", "EDGE_LOOP"),
    ("FCOTBN", "FACE_OUTER_BOUND"),
    ("GMRPCN", "GEOMETRIC_REPRESENTATION_CONTEXT"),
    ("GC", "GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT"),
    ("GUAC", "GLOBAL_UNIT_ASSIGNED_CONTEXT"),
    ("LNGUNT", "LENGTH_UNIT"),
    ("LINE", "LINE"),
    ("MNSLBR", "MANIFOLD_SOLID_BREP"),
    ("MSRPIT", "MEASURE_REPRESENTATION_ITEM"),
    ("NMDUNT", "NAMED_UNIT"),
    ("ORNEDG", "ORIENTED_EDGE"),
    ("PLANE", "PLANE"),
    ("PLANUN", "PLANE_ANGLE_UNIT"),
    ("PRDCT", "PRODUCT"),
    ("PRDCNT", "PRODUCT_CONTEXT"),
    ("PRDDFN", "PRODUCT_DEFINITION"),
    ("PRDFCN", "PRODUCT_DEFINITION_CONTEXT"),
    ("PRDFFR", "PRODUCT_DEFINITION_FORMATION"),
    ("PRDFSH", "PRODUCT_DEFINITION_SHAPE"),
    ("PRPC", "PRODUCT_RELATED_PRODUCT_CATEGORY"),
    ("PRPDFN", "PROPERTY_DEFINITION"),
    ("PRDFRP", "PROPERTY_DEFINITION_REPRESENTATION"),
    ("RPRSNT", "REPRESENTATION"),
    ("RPRCNT", "REPRESENTATION_CONTEXT"),
    ("SHDFRP", "SHAPE_DEFINITION_REPRESENTATION"),
    ("SHPRPR", "SHAPE_REPRESENTATION"),
    ("SHRPRL", "SHAPE_REPRESENTATION_RELATIONSHIP"),
    ("SUNT", "SI_UNIT"),
    ("SLANUN", "SOLID_ANGLE_UNIT"),
    ("UMWU", "UNCERTAINTY_MEASURE_WITH_UNIT"),
    ("VECTOR", "VECTOR"),
    ("VRTPNT", "VERTEX_POINT"),
    ("VLMUNT", "VOLUME_UNIT"),
];

/// The names scx#292 tries one at a time.
const NINE: [&str; 9] = [
    "CRTPNT", "MNSLBR", "ADVFC", "LNGUNT", "NMDUNT", "ABSR", "GUAC", "CYLSRF", "SUNT",
];

fn run<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn written(name: &str, body: &Brep) -> String {
    run(|cx| write_bodies(name, &[Body::new(name, body)], &WriteOptions::default(), cx))
        .unwrap()
        .into_parts()
        .0
        .text
}

fn block() -> String {
    let size = [20.0, 30.0, 10.0].map(Length::from_mm);
    let doc = Document::default();
    let made = scx_make::block(&Frame::WORLD, size, &mut PlainCx::new().cx(&doc)).unwrap();
    written("block", &made.body)
}

/// The block's file with the metre for its millimetre.
fn block_in_metres() -> String {
    let (mm, m) = ("SI_UNIT(.MILLI.,.METRE.)", "SI_UNIT($,.METRE.)");
    let text = block();
    assert_eq!(text.matches(mm).count(), 1);
    text.replace(mm, m)
}

fn cylinder() -> String {
    let (r, h) = (Length::from_mm(5.0), Length::from_mm(20.0));
    let doc = Document::default();
    let made = scx_make::cylinder(&Frame::WORLD, r, h, &mut PlainCx::new().cx(&doc)).unwrap();
    written("cylinder", &made.body)
}

/// `text` with each entity name of its DATA section as `short` gives it: the name of a simple
/// instance, and of each record of a complex one. A typed parameter's name is a type's, which
/// has no short form, and stays.
fn renamed(text: &str, mut short: impl FnMut(&str) -> String) -> String {
    let (head, data) = text.split_once("DATA;").unwrap();
    let mut out = format!("{head}DATA;");
    // The parentheses open, and those open where this instance's entity names stand.
    let (mut depth, mut names_at) = (0, 0);
    let (mut quoted, mut word) = (false, String::new());
    for c in data.chars() {
        if !quoted && (c.is_ascii_alphanumeric() || c == '_') {
            word.push(c);
            continue;
        }
        let is_name = c == '(' && !word.is_empty() && depth == names_at;
        out.push_str(&if is_name { short(&word) } else { word.clone() });
        match c {
            '\'' => quoted = !quoted,
            _ if quoted => {}
            '=' => names_at = 0,
            '(' => {
                if depth == 0 && word.is_empty() {
                    names_at = 1;
                }
                depth += 1;
            }
            ')' => depth -= 1,
            _ => {}
        }
        word.clear();
        out.push(c);
    }
    out + &word
}

/// `text` with every entity name short.
fn all_short(text: &str) -> String {
    let short = renamed(text, |name| {
        let pair = NAMES.iter().find(|(_, long)| *long == name);
        pair.unwrap_or_else(|| panic!("{name} is not in NAMES"))
            .0
            .to_owned()
    });
    for (_, long) in NAMES.iter().filter(|(short, long)| short != long) {
        assert!(!short.contains(&format!("{long}(")), "{long} is left");
    }
    short
}

fn read(text: &str) -> Import {
    let ex = parse(text).unwrap().exchange;
    run(|cx| import(&ex, &ReadOptions::default(), cx)).unwrap_or_else(|e| panic!("{e}\n{text}"))
}

/// Holds `text` to one closed solid of `volume_mm3` and `faces` faces, read with nothing to report.
fn assert_reads_as(text: &str, volume_mm3: f64, faces: usize) {
    let i = read(text);
    assert!(i.unbuilt.is_empty(), "{:?}", i.unbuilt);
    assert!(i.read.skipped.is_empty(), "{:?}", i.read.skipped);
    assert!(i.read.report.warnings.is_empty(), "{:?}", i.read.report);
    let [built] = i.built.as_slice() else {
        panic!("{} bodies", i.built.len());
    };
    assert_eq!(built.kind, SolidOrSheet::Solid);
    assert_eq!(built.body.faces().len(), faces);
    assert!(open_edges(&built.body).is_empty(), "the solid is open");
    let got = volume(
        &built.body,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    assert!(
        (got - volume_mm3).abs() <= 1e-9 * volume_mm3,
        "{got} mm3 against {volume_mm3}"
    );
}

#[test]
fn a_block_with_every_name_short() {
    assert_reads_as(&all_short(&block()), 6000.0, 6);
}

#[test]
fn a_block_in_metres_with_every_name_short() {
    assert_reads_as(&all_short(&block_in_metres()), 6000.0 * 1e9, 6);
}

#[test]
fn a_cylinder_with_every_name_short() {
    assert_reads_as(&all_short(&cylinder()), 500.0 * PI, 3);
}

/// Each of the nine names alone, in every file that has it: the same exchange as with the long
/// name, so the same import, and the size the file states.
#[test]
fn each_name_alone_reads_as_its_long_name() {
    let mut tried = BTreeSet::new();
    for (text, volume_mm3, faces) in [
        (block(), 6000.0, 6),
        (block_in_metres(), 6000.0 * 1e9, 6),
        (cylinder(), 500.0 * PI, 3),
    ] {
        let long_names = parse(&text).unwrap().exchange;
        for alone in NINE {
            let short = renamed(&text, |name| {
                if NAMES.contains(&(alone, name)) {
                    alone.to_owned()
                } else {
                    name.to_owned()
                }
            });
            if short == text {
                continue;
            }
            tried.insert(alone);
            let same = parse(&short).unwrap().exchange == long_names;
            assert!(same, "{alone} is not read as its long name");
            assert_reads_as(&short, volume_mm3, faces);
        }
    }
    assert_eq!(tried, BTreeSet::from(NINE));
}

/// Read from short names and written again, the block's file has the long ones and gives the
/// block back.
#[test]
fn a_block_read_from_short_names_is_written_in_long_ones() {
    let i = read(&all_short(&block()));
    let again = written("block", &i.built[0].body);
    for (_, long) in NAMES.iter().filter(|(short, long)| short != long) {
        let form = format!("{long}(");
        assert_eq!(again.contains(&form), block().contains(&form), "{long}");
    }
    assert_eq!(
        renamed(&again, |name| {
            assert!(NAMES.iter().any(|(_, long)| *long == name), "{name}");
            name.to_owned()
        }),
        again
    );
    assert_reads_as(&again, 6000.0, 6);
}
