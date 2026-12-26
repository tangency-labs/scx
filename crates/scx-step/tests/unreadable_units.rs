// Written for solidcorex. Apache-2.0.
//! A unit whose records scx cannot read has no size, so a file in it is refused or read in the
//! units the caller assumes, and never read as millimetres or radians without a word
//! (scx#292). The file is a 20 x 30 x 10 block scx writes, with its units' records replaced;
//! the truth is 20 * 30 * 10 cubic length units.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_p21::parse;
use scx_p21::units::{UnitKind, Units};
use scx_step::units::resolve;
use scx_step::write::{Body, WriteOptions, write_bodies};
use scx_step::{Import, ImportWarning, MissingUnits, ReadOptions, StepError, import};

/// The length and plane angle units as scx writes them.
const MM: &str = "(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.))";
const RAD: &str = "(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.))";

const LENGTH: MissingUnits = MissingUnits {
    length: true,
    angle: false,
};

fn run<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The block's file in millimetres and radians, with no validation properties: they state the
/// size once more, in units of their own.
fn block() -> String {
    let size = [20.0, 30.0, 10.0].map(Length::from_mm);
    let doc = Document::default();
    let body = scx_make::block(&Frame::WORLD, size, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let options = WriteOptions::default().without_validation();
    run(|cx| write_bodies("block", &[Body::new("block", &body)], &options, cx))
        .unwrap()
        .into_parts()
        .0
        .text
}

/// The block's file with the unit `old`, written once, replaced by `new`.
fn block_with(old: &str, new: &str) -> String {
    let text = block();
    assert_eq!(text.matches(old).count(), 1, "{old} in\n{text}");
    text.replace(old, new)
}

fn read(text: &str, opts: &ReadOptions) -> Result<Import, StepError> {
    let ex = parse(text).unwrap().exchange;
    run(|cx| import(&ex, opts, cx))
}

/// The volume of the file's one body.
fn volume_of(i: &Import) -> f64 {
    assert!(i.unbuilt.is_empty(), "{:?}", i.unbuilt);
    let [built] = i.built.as_slice() else {
        panic!("{} bodies", i.built.len());
    };
    assert_eq!(built.body.faces().len(), 6);
    volume(
        &built.body,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn assert_volume(got: f64, want: f64) {
    assert!(
        (got - want).abs() <= 1e-9 * want,
        "{got} mm3 against {want}"
    );
}

/// What `text`'s import is refused for.
fn missing(text: &str) -> MissingUnits {
    let e = match read(text, &ReadOptions::default()) {
        Err(e) => e,
        Ok(i) => panic!(
            "read as {} mm3 with the report {:?}",
            volume_of(&i),
            i.read.report
        ),
    };
    assert_eq!((e.kind(), e.name()), (ErrorKind::Refused, "no_units"));
    match e {
        StepError::NoUnits { missing, .. } => missing,
        e => panic!("{e}"),
    }
}

/// The units the tests replace read as the file states them.
#[test]
fn a_block_in_readable_units_is_its_size() {
    let i = read(&block(), &ReadOptions::default()).unwrap();
    assert_volume(volume_of(&i), 6000.0);
    let metres = block_with(MM, "( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT($,.METRE.) )");
    let i = read(&metres, &ReadOptions::default()).unwrap();
    assert_volume(volume_of(&i), 6000.0 * 1e9);
}

/// A length unit that states its size in a record scx does not know, in none, in a unit that
/// has no size of its own, or as a conversion of such a unit. (A prefix STEP does not define is
/// read as none and named: `an_undefined_prefix_is_read_as_none_and_named`.)
#[test]
fn a_length_unit_that_cannot_be_read_is_refused() {
    for unit in [
        "( LENGTH_UNIT() NAMED_UNIT(*) WIBBLE_UNIT($,.METRE.) )",
        "( LENGTH_UNIT() NAMED_UNIT(*) )",
        "( CONTEXT_DEPENDENT_UNIT('block') LENGTH_UNIT() NAMED_UNIT(*) )",
        "( CONVERSION_BASED_UNIT('INCH',#9001) LENGTH_UNIT() NAMED_UNIT(*) );\n\
         #9001=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#9002);\n\
         #9002=( LENGTH_UNIT() NAMED_UNIT(*) WIBBLE_UNIT(.MILLI.,.METRE.) )",
        // Not even known to be a length.
        "( CONVERSION_BASED_UNIT('INCH',#9001) LENGTH_UNIT() NAMED_UNIT(*) );\n\
         #9001=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#9002);\n\
         #9002=( NAMED_UNIT(*) WIBBLE_UNIT(.MILLI.,.METRE.) )",
    ] {
        assert_eq!(missing(&block_with(MM, unit)), LENGTH, "{unit}");
    }
}

/// The caller's way to read such a file: the units it assumes stand in, and the report says so.
#[test]
fn an_unreadable_length_unit_is_read_as_the_assumed_one_and_reported() {
    let text = block_with(MM, "( LENGTH_UNIT() NAMED_UNIT(*) WIBBLE_UNIT($,.METRE.) )");
    let metres = Units {
        len: 1000.0,
        ang: 1.0,
    };
    let i = read(&text, &ReadOptions::default().assuming_units(metres)).unwrap();
    assert_volume(volume_of(&i), 6000.0 * 1e9);
    let [assumed] = i.read.report.assumed.as_slice() else {
        panic!("{:?}", i.read.report);
    };
    assert_eq!((assumed.units, assumed.which), (metres, LENGTH));
}

/// Written out again, the block read in an assumed unit states its size: it reads back without an
/// assumption, a warning or a change of size.
#[test]
fn a_block_read_in_an_assumed_unit_is_written_in_a_readable_one() {
    let text = block_with(MM, "( LENGTH_UNIT() NAMED_UNIT(*) WIBBLE_UNIT($,.METRE.) )");
    let metres = Units {
        len: 1000.0,
        ang: 1.0,
    };
    let i = read(&text, &ReadOptions::default().assuming_units(metres)).unwrap();
    let bodies = [Body::new("block", &i.built[0].body)];
    let out = run(|cx| write_bodies("block", &bodies, &WriteOptions::default(), cx)).unwrap();
    let back = read(&out.into_parts().0.text, &ReadOptions::default()).unwrap();
    assert_volume(volume_of(&back), 6000.0 * 1e9);
    assert_eq!(back.read.report.assumed, []);
    assert_eq!(back.read.report.warnings, []);
}

/// What an importer that always assumes millimetres and radians, as SolidCraft's does, gets from
/// `text`: the block at 6000 mm3 and the warnings of the read.
fn assumed_mm_rad(text: &str) -> Vec<ImportWarning> {
    let opts = ReadOptions::default().assuming_units(Units::default());
    let i = read(text, &opts).unwrap();
    assert_volume(volume_of(&i), 6000.0);
    i.read.report.warnings
}

/// The one warning in `warnings`: the unit's id, its kind, the size assumed and what it says
/// after the representation's name.
fn unreadable(warnings: &[ImportWarning]) -> (u64, UnitKind, f64, String) {
    let [
        w @ ImportWarning::UnreadableUnit {
            representation: Some(r),
            unit,
            kind,
            size,
        },
    ] = warnings
    else {
        panic!("{warnings:?}");
    };
    let said = w.to_string();
    let rest = said
        .strip_prefix(&format!("representation #{r}: "))
        .unwrap();
    (*unit, *kind, *size, rest.to_owned())
}

/// The id of the entity written as `unit` in `text`.
fn id_of(text: &str, unit: &str) -> u64 {
    let (before, _) = text.split_once(&format!("={unit}")).unwrap();
    before.rsplit_once('#').unwrap().1.parse().unwrap()
}

/// An assumed unit that stands in for one the file names is a warning, whatever makes the unit
/// unreadable, so that an importer which always assumes a unit can tell its user (the pin's
/// `units::length_unit_note` says the same of a length unit).
#[test]
fn an_assumed_length_unit_in_place_of_an_unreadable_one_is_a_warning() {
    for unit in [
        "( LENGTH_UNIT() NAMED_UNIT(*) WIBBLE_UNIT($,.METRE.) )",
        "( CONTEXT_DEPENDENT_UNIT('block') LENGTH_UNIT() NAMED_UNIT(*) )",
        "( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT($,.FURLONG.) )",
        "( CONVERSION_BASED_UNIT('INCH',#9001) LENGTH_UNIT() NAMED_UNIT(*) );\n\
         #9001=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#9002);\n\
         #9002=( LENGTH_UNIT() NAMED_UNIT(*) WIBBLE_UNIT(.MILLI.,.METRE.) )",
    ] {
        let text = block_with(MM, unit);
        let (id, kind, size, said) = unreadable(&assumed_mm_rad(&text));
        assert_eq!(
            (id, kind, size),
            (id_of(&text, unit), UnitKind::Length, 1.0)
        );
        assert_eq!(
            said,
            format!(
                "length unit #{id} states no size that can be read, so 1 mm per unit is assumed"
            )
        );
    }
}

/// The same for the plane angle unit.
#[test]
fn an_assumed_plane_angle_unit_in_place_of_an_unreadable_one_is_a_warning() {
    let unit = "( NAMED_UNIT(*) PLANE_ANGLE_UNIT() WIBBLE_UNIT($,.RADIAN.) )";
    let text = block_with(RAD, unit);
    let (id, kind, size, said) = unreadable(&assumed_mm_rad(&text));
    assert_eq!((id, kind, size), (id_of(&text, unit), UnitKind::Angle, 1.0));
    assert_eq!(
        said,
        format!(
            "plane angle unit #{id} states no size that can be read, so 1 rad per unit is assumed"
        )
    );
}

/// No warning where every unit reads. An unreadable one beside one of its kind that reads is
/// ignored, not assumed for, and the import names it.
#[test]
fn an_unreadable_unit_beside_a_readable_one_is_ignored_and_named() {
    assert_eq!(assumed_mm_rad(&block()), []);
    let mm = id_of(&block(), MM);
    let beside = block_with(
        &format!("#{mm}={MM};"),
        &format!("#{mm}={MM};\n#9001=( LENGTH_UNIT() NAMED_UNIT(*) WIBBLE_UNIT($,.METRE.) );"),
    );
    let (list, with) = (
        "GLOBAL_UNIT_ASSIGNED_CONTEXT((",
        "GLOBAL_UNIT_ASSIGNED_CONTEXT((#9001,",
    );
    assert_eq!(beside.matches(list).count(), 1);
    let text = beside.replace(list, with);
    // The file's own unit is used, whatever the caller would assume.
    let metres = Units {
        len: 1000.0,
        ang: 1.0,
    };
    for opts in [
        ReadOptions::default(),
        ReadOptions::default().assuming_units(metres),
    ] {
        let i = read(&text, &opts).unwrap();
        assert_volume(volume_of(&i), 6000.0);
        assert_eq!(i.read.report.assumed, []);
        let [
            w @ ImportWarning::IgnoredUnit {
                unit: 9001,
                kind: UnitKind::Length,
                size: 1.0,
                ..
            },
        ] = i.read.report.warnings.as_slice()
        else {
            panic!("{:?}", i.read.report.warnings);
        };
        assert!(
            w.to_string().ends_with(
                "length unit #9001 states no size that can be read and is ignored; another one the \
                 file names is used (1 mm per unit)"
            ),
            "{w}"
        );
    }
}

/// Who asks for a context's units alone learns which of them is a guess: a `.WIBBLE.` metre and a
/// metre are both 1000 mm. Beside a unit that states its size the guess is not used.
#[test]
fn a_context_s_units_say_which_is_a_guess() {
    let guessed = |length: &str, angle: &str, listed: &str| {
        let ex = parse(&format!(
            "ISO-10303-21;\nHEADER;FILE_SCHEMA(('AUTOMOTIVE_DESIGN'));ENDSEC;\nDATA;\n\
             #1=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT({length},.METRE.));\n\
             #2=(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT({angle},.RADIAN.));\n\
             #3=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT($,.METRE.));\n\
             #9=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNIT_ASSIGNED_CONTEXT(({listed}))\
             REPRESENTATION_CONTEXT('',''));\nENDSEC;\nEND-ISO-10303-21;\n"
        ))
        .unwrap()
        .exchange;
        let r = resolve(&ex, Some(9), None).unwrap();
        assert_eq!((r.units.len, r.units.ang), (1000.0, 1.0));
        assert!(!r.assumed.any());
        (r.guessed.length, r.guessed.angle)
    };
    assert_eq!(guessed("$", "$", "#1,#2"), (false, false));
    assert_eq!(guessed(".WIBBLE.", "$", "#1,#2"), (true, false));
    assert_eq!(guessed("$", ".WIBBLE.", "#1,#2"), (false, true));
    for listed in ["#1,#3,#2", "#3,#1,#2"] {
        assert_eq!(guessed(".WIBBLE.", "$", listed), (false, false), "{listed}");
    }
}

/// The plane angle unit is read by the same rule.
#[test]
fn a_plane_angle_unit_that_cannot_be_read_is_refused() {
    let angle = MissingUnits {
        length: false,
        angle: true,
    };
    let unit = "( NAMED_UNIT(*) PLANE_ANGLE_UNIT() WIBBLE_UNIT($,.RADIAN.) )";
    assert_eq!(missing(&block_with(RAD, unit)), angle);
}

/// A length or plane angle unit with an SI prefix STEP does not define, or converted from one, is
/// read as if it had none, whatever the caller assumes, and the import names the unit, the prefix
/// as written and the size used: an inch of 25.4 such metres is 25400 mm, so the block is 25400³
/// times its 6000.
#[test]
fn an_undefined_prefix_is_read_as_none_and_named() {
    let metre = "( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.WIBBLE.,.METRE.) )";
    let inch = format!(
        "( CONVERSION_BASED_UNIT('INCH',#9001) LENGTH_UNIT() NAMED_UNIT(*) );\n\
         #9001=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#9002);\n#9002={metre}"
    );
    let radian = "( NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT(.WIBBLE.,.RADIAN.) )";
    let degree = format!(
        "( CONVERSION_BASED_UNIT('DEGREE',#9001) NAMED_UNIT(*) PLANE_ANGLE_UNIT() );\n\
         #9001=PLANE_ANGLE_MEASURE_WITH_UNIT(PLANE_ANGLE_MEASURE(0.0174532925),#9002);\n\
         #9002={radian}"
    );
    let of = "is a conversion of #9002, which has";
    for (old, unit, mm, what, size) in [
        (MM, metre, 1000.0, "length unit", "has|1000 mm"),
        (MM, &inch, 25400.0, "length unit", "of|25400 mm"),
        (RAD, radian, 1.0, "plane angle unit", "has|1 rad"),
        (RAD, &degree, 1.0, "plane angle unit", "of|0.0174532925 rad"),
    ] {
        let text = block_with(old, unit);
        let (how, size) = size.split_once('|').unwrap();
        let how = if how == "of" { of } else { "has" };
        let said = format!(
            "{what} #{} {how} the SI prefix .WIBBLE., which STEP does not define, so it is read as \
             no prefix ({size} per unit)",
            id_of(&text, unit)
        );
        for opts in [
            ReadOptions::default(),
            ReadOptions::default().assuming_units(Units::default()),
        ] {
            let i = read(&text, &opts).unwrap();
            assert_volume(volume_of(&i), 6000.0 * mm * mm * mm);
            assert_eq!(i.read.report.assumed, []);
            let [w @ ImportWarning::UnknownPrefix { .. }] = i.read.report.warnings.as_slice()
            else {
                panic!("{unit}: {:?}", i.read.report.warnings);
            };
            assert!(w.to_string().ends_with(&said), "{w}\n{said}");
        }
    }
}
