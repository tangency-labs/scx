// Written for solidcorex (docs/research/100-step-pmi.md). Apache-2.0.
//! General tolerances (CAx-IF recommended practice 4.1 §4.1 and §6.3, ISO/TS 10303-1052):
//! written, read back, refused, and read from files in the forms other systems write.

use super::pmi::{every_kind, export, export_by, named, nist_dir, on, on_file, one, tol};
use super::*;
use scx_step::pmi::counts;
use scx_step::pmi::{
    Allowed, Applies, Cell, Datum, General, Item, Note, NoteOn, On, Pmi, Record, Skip, Tolerance,
    ToleranceKind, Zone, check_unspecified, on_bodies, read as read_pmi,
};
use scx_step::write::{Omitted, PmiCause};

fn sizes(class: &str, from: f64, to: f64, by: f64) -> Cell {
    Cell {
        class: class.into(),
        of: Applies::Sizes { from, to },
        limits: Some(Allowed::Length {
            lower: -by,
            upper: by,
        }),
        text: String::new(),
    }
}

fn decimals(n: u8, by: Option<f64>) -> Cell {
    Cell {
        class: String::new(),
        of: Applies::Decimals(n),
        limits: by.map(|by| Allowed::Length {
            lower: -by,
            upper: by,
        }),
        text: String::new(),
    }
}

/// ISO 2768-m with rows of its table, a title block's ± by decimal places, the practice's own
/// decimal places, one by significant digits with an angle, and a class alone.
pub(crate) fn every_general() -> Vec<General> {
    let angle = 1.0_f64.to_radians();
    vec![
        General {
            cells: vec![
                sizes("m", 0.5, 6.0, 0.1),
                sizes("m", 6.0, 30.0, 0.2),
                Cell {
                    limits: Some(Allowed::Angle {
                        lower: -angle,
                        upper: angle,
                    }),
                    text: "angles, by the shorter leg".into(),
                    ..sizes("m", 0.0, 10.0, 1.0)
                },
            ],
            ..General::new("ISO 2768-1", "m")
        },
        General {
            cells: vec![decimals(1, Some(0.2)), decimals(2, Some(0.05))],
            ..General::default()
        },
        General {
            cells: vec![decimals(3, None)],
            ..General::default()
        },
        General {
            cells: vec![Cell {
                of: Applies::Digits(4),
                limits: Some(Allowed::Length {
                    lower: 0.0,
                    upper: 0.3,
                }),
                ..decimals(0, None)
            }],
            ..General::default()
        },
        General::new("", "ISO 2768-mK"),
        General::new("ISO 22081", "0.5 / A B C"),
    ]
}

/// A profile of the whole part to a datum, with a refinement below it.
fn overall(items: &[On]) -> Pmi<On> {
    let profile = |name: &str, by: f64| {
        tol(
            ToleranceKind::SurfaceProfile,
            name,
            by,
            Zone::Width,
            None,
            vec![one("A", None).into()],
            Vec::new(),
        )
    };
    Pmi {
        datums: vec![Datum {
            letters: "A".into(),
            items: items.to_vec(),
        }],
        overall: vec![Tolerance {
            lower: vec![profile("G2", 0.5)],
            ..profile("G1", 1.5)
        }],
        ..Pmi::default()
    }
}

/// Everything written reads back as given, on the part, and the file still imports.
#[test]
fn general_tolerances_read_back_as_they_were_written() {
    let (bodies, mut pmi) = every_kind();
    pmi.general = every_general();
    let w = export_by(&bodies, pmi.clone(), WriteOptions::default()).unwrap();
    let text = w.clone().into_parts().0.text;
    let (ex, imp) = read_back(&text);
    let got = read_pmi(&ex);
    assert_eq!(got.skipped, vec![]);
    assert_eq!(got.parts[0].pmi, on_file(&w, &pmi));
    assert_eq!(imp.built.len(), bodies.len());
    let back = on_bodies(&got, &imp.built).parts.remove(0);
    assert_eq!((back.left, back.pmi.general), (vec![], pmi.general.clone()));
    let places: Vec<_> = pmi.general.iter().map(General::decimals).collect();
    assert_eq!(places, [None, None, Some(3), None, None, None]);

    // Figure 3 and the module's rules: each table's items are cells of at most five items, it is
    // the first of a `general tolerance definition` whose second is the `default tolerances`.
    let tables = named(&ex, "DEFAULT_TOLERANCE_TABLE");
    assert_eq!(tables.len(), 4);
    for (_, t) in &tables {
        assert_eq!(
            get(&ex, rid(&t.params()[2])).params()[1].as_str(),
            Some("default setting")
        );
        for cell in t.params()[1].as_list().unwrap() {
            let cell = get(&ex, rid(cell));
            assert_eq!(cell.name(), "DEFAULT_TOLERANCE_TABLE_CELL");
            let Param::Typed { name, value } = &cell.params()[1] else {
                panic!("{cell:?}")
            };
            assert_eq!(name, "SET_REPRESENTATION_ITEM");
            assert!((1..=5).contains(&value.as_list().unwrap().len()));
        }
    }
    let definitions: Vec<_> = named(&ex, "REPRESENTATION_RELATIONSHIP")
        .into_iter()
        .filter(|(_, e)| e.params()[0].as_str() == Some("general tolerance definition"))
        .collect();
    assert_eq!(definitions.len(), 4);
    for (_, d) in definitions {
        let [first, second] = [2, 3].map(|k| get(&ex, rid(&d.params()[k])));
        assert_eq!(first.name(), "DEFAULT_TOLERANCE_TABLE");
        assert_eq!(second.params()[0].as_str(), Some("default tolerances"));
    }
    assert!(
        text.contains("MEASURE_REPRESENTATION_ITEM('number of decimal places',COUNT_MEASURE(3.)")
    );
}

/// A tolerance of the whole part is on its `PRODUCT_DEFINITION_SHAPE` (RP 4.1 §6.3), counts as
/// a geometric tolerance, and takes a note.
#[test]
fn a_tolerance_of_the_whole_part_is_on_its_shape() {
    let (bodies, _) = every_kind();
    let face = on(0, Item::Face(bodies[0].faces().next().unwrap().id()));
    let mut pmi = overall(&[face]);
    pmi.notes = vec![Note::new(
        "UNLESS OTHERWISE SPECIFIED",
        NoteOn::Record(Record::Overall(0)),
    )];
    let part = Part {
        name: "Part",
        part_number: "",
        revision: "",
        bodies: bodies.iter().map(|b| Body::new("Body", b)).collect(),
        children: Vec::new(),
        pmi: pmi.clone(),
        ..Part::default()
    };
    let w = run(|cx| write(&[part], 0, &WriteOptions::default(), cx)).unwrap();
    let ex = parse(&w.clone().into_parts().0.text).unwrap().exchange;
    let got = read_pmi(&ex);
    assert_eq!(got.skipped, vec![]);
    assert_eq!(got.parts[0].pmi, on_file(&w, &pmi));
    assert_eq!(counts::check(&ex, &got).mismatches, []);
    assert_eq!(pmi.counts().map(|c| c.1), [3, 0, 0, 2, 1, 1, 0]);
    for (_, t) in named(&ex, "SURFACE_PROFILE_TOLERANCE") {
        let on = rid(&t.record("GEOMETRIC_TOLERANCE").unwrap()[3]);
        assert_eq!(on, got.parts[0].shape);
        assert_eq!(get(&ex, on).name(), "PRODUCT_DEFINITION_SHAPE");
    }
}

/// A box with a tolerance on one face and a surface profile unless otherwise specified: the
/// writer's group holds the faces without a surface profile (RP 4.1 §6.3), so all 6 where the one
/// is a flatness or a line profile and the other 5 where it is a surface profile. They read back,
/// and the check finds none missing or named twice.
#[test]
fn the_group_is_the_faces_without_a_tolerance_of_its_type() {
    let bodies = [block([0.0; 3], [40.0, 30.0, 10.0])];
    let faces: Vec<On> = bodies[0]
        .faces()
        .map(|f| on(0, Item::Face(f.id())))
        .collect();
    let frame = |kind, items: Vec<On>| tol(kind, "", 0.2, Zone::Width, None, vec![], items);
    let given = |kind| Pmi {
        tolerances: vec![frame(kind, vec![faces[0].clone()])],
        unspecified: vec![frame(ToleranceKind::SurfaceProfile, vec![])],
        notes: vec![Note::new("U.O.S.", NoteOn::Record(Record::Unspecified(0)))],
        ..Pmi::default()
    };
    for (kind, group_of) in [
        (ToleranceKind::Flatness, &faces[..]),
        (ToleranceKind::LineProfile, &faces[..]),
        (ToleranceKind::SurfaceProfile, &faces[1..]),
    ] {
        let pmi = given(kind);
        let w = export(&bodies, pmi.clone()).unwrap();
        let text = w.clone().into_parts().0.text;
        let (ex, imp) = read_back(&text);
        let got = read_pmi(&ex);
        assert_eq!(got.skipped, vec![]);
        let mut want = pmi;
        want.unspecified[0].items = group_of.to_vec();
        want.unspecified[0].items.sort();
        assert_eq!(got.parts[0].pmi, on_file(&w, &want));
        let [(group, _)] = named(&ex, "COMPOSITE_GROUP_SHAPE_ASPECT")[..] else {
            panic!()
        };
        let members = named(&ex, "SHAPE_ASPECT_RELATIONSHIP")
            .into_iter()
            .filter(|(_, e)| rid(&e.params()[2]) == group);
        assert_eq!(members.count(), group_of.len());
        let back = on_bodies(&got, &imp.built).parts.remove(0);
        assert_eq!(back.left, vec![]);
        let back = back.pmi;
        assert_eq!(back.unspecified[0].items.len(), group_of.len());
        assert!(check_unspecified(&back, &imp.built, &[0])[0].is_right());
        // What came in writes again as it is.
        let built: Vec<Brep> = imp.built.iter().map(|b| b.body.clone()).collect();
        assert!(export(&built, back).is_ok());
    }
}

/// A frame below has the group too where it is of the same type, and the one it lists where it
/// lists one. Of another type it is on other faces: without a list the tolerance is left out by
/// name, and refused where the caller asks for that. So it is below a frame with a list.
#[test]
fn a_lower_frame_has_the_group_only_with_the_same_type() {
    use ToleranceKind::{Flatness, SurfaceProfile};
    let bodies = [block([0.0; 3], [40.0, 30.0, 10.0])];
    let faces: Vec<On> = bodies[0]
        .faces()
        .map(|f| on(0, Item::Face(f.id())))
        .collect();
    let frame = |kind, items: &[On], lower: Vec<Tolerance<On>>| Tolerance {
        lower,
        ..tol(kind, "", 0.2, Zone::Width, None, vec![], items.to_vec())
    };
    let given = |own, unspecified| Pmi {
        tolerances: vec![frame(own, &faces[..1], vec![])],
        unspecified: vec![unspecified],
        ..Pmi::default()
    };
    // (the type the first face has a tolerance of, the general one, the faces of its frames)
    let chain = |a: &[On], b: &[On], c: &[On]| {
        let last = frame(SurfaceProfile, c, vec![]);
        frame(
            SurfaceProfile,
            a,
            vec![frame(SurfaceProfile, b, vec![last])],
        )
    };
    let rest = &faces[1..];
    let some = &faces[2..4];
    for (own, general, want) in [
        (SurfaceProfile, chain(&[], &[], &[]), [rest, rest, rest]),
        (Flatness, chain(&[], &[], &[]), [&faces[..]; 3]),
        (SurfaceProfile, chain(&[], &[], some), [rest, rest, some]),
        (SurfaceProfile, chain(&[], some, some), [rest, some, some]),
    ] {
        let w = export(&bodies, given(own, general)).unwrap();
        let (ex, imp) = read_back(&w.into_parts().0.text);
        let got = read_pmi(&ex);
        assert_eq!(got.skipped, vec![]);
        let back = on_bodies(&got, &imp.built).parts.remove(0).pmi;
        let frames = back.unspecified[0].frames();
        let had: Vec<usize> = frames.iter().map(|f| f.items.len()).collect();
        assert_eq!(had, want.map(<[On]>::len));
        assert!(check_unspecified(&back, &imp.built, &[0])[0].is_right());
    }

    // The first face has a flatness, so the general flatness is not on it: listed, it writes.
    let mixed = |lower: &[On]| {
        let lower = vec![frame(Flatness, lower, vec![])];
        given(Flatness, frame(SurfaceProfile, &[], lower))
    };
    let w = export(&bodies, mixed(rest)).unwrap();
    let (ex, imp) = read_back(&w.into_parts().0.text);
    let back = on_bodies(&read_pmi(&ex), &imp.built).parts.remove(0).pmi;
    assert_eq!(back.unspecified[0].items.len(), 6);
    assert_eq!(back.unspecified[0].lower[0].items.len(), 5);
    assert!(check_unspecified(&back, &imp.built, &[0])[0].is_right());

    let listed_above = given(SurfaceProfile, chain(some, &[], &[]));
    let listed_between = given(SurfaceProfile, chain(&[], some, &[]));
    for (pmi, name) in [
        (mixed(&[]), "step_pmi_group_kind"),
        (listed_above, "step_pmi_no_items"),
        (listed_between, "step_pmi_no_items"),
    ] {
        let at = Record::Unspecified(0);
        match export(&bodies, pmi.clone()) {
            Err(WriteError::Pmi { record, cause, .. }) => {
                assert_eq!((record, cause.name()), (at, name));
            }
            other => panic!("{:?}", other.map(|_| ())),
        }
        let w = export_by(&bodies, pmi, WriteOptions::default()).unwrap();
        let [(0, Omitted::Pmi { record, cause })] = &w.omitted[..] else {
            panic!("{:?}", w.omitted)
        };
        assert_eq!((*record, cause.name()), (at, name));
        let ex = read_back(&w.into_parts().0.text).0;
        assert!(named(&ex, "COMPOSITE_GROUP_SHAPE_ASPECT").is_empty());
        assert_eq!(read_pmi(&ex).parts[0].pmi.tolerances.len(), 1);
    }
}

/// A value for a number of decimal places is written as the practice has it, with no deviations
/// made up, and listed with the rules of the schema it does not keep; a caller who asks for
/// refusal has no file. Digits and ranges of sizes keep them.
#[test]
fn decimal_places_are_written_and_listed_against_the_schema() {
    let (bodies, _) = every_kind();
    let given = |cells: Vec<Cell>| Pmi {
        general: vec![
            General::new("ISO 2768-1", "m"),
            General {
                cells,
                ..General::default()
            },
        ],
        ..Pmi::default()
    };
    let digits = Cell {
        of: Applies::Digits(3),
        ..decimals(0, Some(0.1))
    };
    let with = || decimals(2, Some(0.05));
    let without = || decimals(3, None);
    for (cells, want) in [
        (vec![without()], Some(false)),
        (vec![with()], Some(true)),
        (vec![with(), decimals(1, Some(0.2))], Some(true)),
        (vec![with(), without()], Some(false)),
        (vec![without(), with()], Some(false)),
        (vec![sizes("m", 0.5, 6.0, 0.1), with()], Some(true)),
        (vec![sizes("m", 0.5, 6.0, 0.1), digits], None),
    ] {
        let pmi = given(cells);
        let w = export_by(&bodies, pmi.clone(), WriteOptions::default()).unwrap();
        let cause = want.map(|deviations| PmiCause::GeneralPlaces { deviations });
        let listed = cause.clone().map(|cause| {
            let record = Record::General(1);
            (0, Omitted::Rule { record, cause })
        });
        assert_eq!(w.omitted, Vec::from_iter(listed));
        let (ex, _) = read_back(&w.into_parts().0.text);
        assert_eq!(read_pmi(&ex).parts[0].pmi.general, pmi.general);
        match (export(&bodies, pmi), cause) {
            (Ok(_), None) => {}
            (
                Err(WriteError::Pmi {
                    record, cause: got, ..
                }),
                Some(cause),
            ) => assert_eq!((record, got), (Record::General(1), cause)),
            (other, cause) => panic!("{:?} {cause:?}", other.map(|_| ())),
        }
    }
}

/// With one face taken out of the file's group and one with a tolerance of its type put in, the
/// check reports both. Faces a caller lists are written as they are; with none left for the
/// record it is refused.
#[test]
fn a_group_with_a_wrong_face_is_reported() {
    let bodies = [block([0.0; 3], [40.0, 30.0, 10.0])];
    let faces: Vec<On> = bodies[0]
        .faces()
        .map(|f| on(0, Item::Face(f.id())))
        .collect();
    let profile = |items: Vec<On>| {
        let kind = ToleranceKind::SurfaceProfile;
        tol(kind, "", 0.2, Zone::Width, None, vec![], items)
    };
    let pmi = Pmi {
        tolerances: vec![profile(vec![faces[0].clone()])],
        unspecified: vec![profile(vec![
            faces[0].clone(),
            faces[2].clone(),
            faces[3].clone(),
            faces[4].clone(),
            faces[5].clone(),
        ])],
        ..Pmi::default()
    };
    let text = export(&bodies, pmi.clone()).unwrap().into_parts().0.text;
    let (ex, imp) = read_back(&text);
    let back = on_bodies(&read_pmi(&ex), &imp.built).parts.remove(0).pmi;
    assert_eq!(back.unspecified[0].items.len(), 5);
    let found = &check_unspecified(&back, &imp.built, &[0])[0];
    assert_eq!(found.missing.len(), 1);
    assert!(!back.unspecified[0].items.contains(&found.missing[0]));
    assert_eq!(found.twice, back.tolerances[0].items);

    let mut none = pmi;
    none.tolerances[0].items = faces;
    none.unspecified[0].items.clear();
    match export(&bodies, none) {
        Err(WriteError::Pmi { record, cause, .. }) => assert_eq!(
            (record, cause.name()),
            (Record::Unspecified(0), "step_pmi_no_items")
        ),
        other => panic!("{:?}", other.map(|_| ())),
    }
}

/// What cannot be written refuses the whole file, naming the record and why.
#[test]
fn a_general_tolerance_that_cannot_be_written_refuses_the_write() {
    let (bodies, _) = every_kind();
    let refused = |pmi: Pmi<On>| match export(&bodies, pmi) {
        Err(WriteError::Pmi { record, cause, .. }) => (record, cause.name()),
        other => panic!("{:?}", other.map(|_| ())),
    };
    let general = |g: General| Pmi {
        general: vec![General::new("", "m"), g],
        ..Pmi::default()
    };
    let at = Record::General(1);
    assert_eq!(
        refused(general(General::default())),
        (at, "step_pmi_general_empty")
    );
    let limits = |lower: f64, upper: f64| Cell {
        limits: Some(Allowed::Length { lower, upper }),
        ..decimals(2, None)
    };
    for cell in [
        sizes("", 6.0, 6.0, 0.1),
        sizes("", -1.0, 6.0, 0.1),
        sizes("", 0.0, f64::INFINITY, 0.1),
        sizes("", 0.0, f64::NAN, 0.1),
        limits(0.1, 0.1),
        limits(0.2, 0.1),
        limits(f64::NAN, 0.1),
        Cell {
            limits: None,
            ..sizes("", 0.0, 6.0, 0.1)
        },
        Cell {
            of: Applies::Digits(3),
            ..decimals(0, None)
        },
    ] {
        let g = General {
            cells: vec![cell],
            ..General::default()
        };
        assert_eq!(refused(general(g)), (at, "step_pmi_general_cell"));
    }
    let face = on(0, Item::Face(bodies[0].faces().next().unwrap().id()));
    let mut pmi = overall(std::slice::from_ref(&face));
    pmi.overall[0].items = vec![face];
    assert_eq!(refused(pmi), (Record::Overall(0), "step_pmi_overall_items"));
}

/// Other forms: the table on the property itself, the relationship the other way round, inches,
/// an edition of a standard; and what cannot be read whole skipped with its cause.
#[test]
fn general_tolerances_in_other_forms_are_read_or_skipped_with_a_cause() {
    let (bodies, _) = every_kind();
    let text = export(&bodies, Pmi::default()).unwrap().into_parts().0.text;
    let ex = parse(&text).unwrap().exchange;
    let pds = named(&ex, "PRODUCT_DEFINITION_SHAPE")[0].0;
    let mm = named(&ex, "LENGTH_UNIT")[0].0;
    let property = |id: u64, on: u64, rep: u64| {
        format!(
            "#{id}=PROPERTY_DEFINITION('general tolerances',$,#{on});\n\
             #{}=PROPERTY_DEFINITION_REPRESENTATION(#{id},#{rep});\n",
            id + 1
        )
    };
    let table = |id: u64, items: &str| {
        format!(
            "#{id}=DEFAULT_TOLERANCE_TABLE('',(#{}),$);\n\
             #{}=DEFAULT_TOLERANCE_TABLE_CELL('c',SET_REPRESENTATION_ITEM(({items})));\n",
            id + 1,
            id + 1
        )
    };
    let more = format!(
        "#90001=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#{mm});\n\
         #90002=DIMENSIONAL_EXPONENTS(1.,0.,0.,0.,0.,0.,0.);\n\
         #90003=(CONVERSION_BASED_UNIT('INCH',#90001) LENGTH_UNIT() NAMED_UNIT(#90002));\n\
         #90004=MEASURE_REPRESENTATION_ITEM('lower limit',LENGTH_MEASURE(0.),#90003);\n\
         #90005=MEASURE_REPRESENTATION_ITEM('upper limit',POSITIVE_LENGTH_MEASURE(10.),#90003);\n\
         #90006=MEASURE_REPRESENTATION_ITEM('plus minus tolerance value',LENGTH_MEASURE(0.5),#90003);\n\
         #90007=MEASURE_REPRESENTATION_ITEM('number of decimal places',COUNT_MEASURE(2),#90003);\n\
         #90008=MEASURE_REPRESENTATION_ITEM('number of decimal places',COUNT_MEASURE(2.5),#90003);\n\
         #90009=MEASURE_REPRESENTATION_ITEM('weight',LENGTH_MEASURE(2.5),#90003);\n\
         #90010=REPRESENTATION('default tolerances',(#90011),$);\n\
         #90011=DESCRIPTIVE_REPRESENTATION_ITEM('tolerance class','K');\n\
         #90012=REPRESENTATION_RELATIONSHIP('general tolerance definition',$,#90010,#90030);\n\
         #90013=REPRESENTATION('default tolerances',(#90014),$);\n\
         #90014=DESCRIPTIVE_REPRESENTATION_ITEM('tolerance class','');\n\
         #90015=PRODUCT('ASME Y14.5','',$,());\n\
         #90016=PRODUCT_DEFINITION_FORMATION('ASME Y14.5-2009',$,#90015);\n\
         #90017=DOCUMENT_TYPE('x');\n\
         #90018=DOCUMENT('d','',$,#90017);\n\
         #90019=DOCUMENT_PRODUCT_EQUIVALENCE('equivalence',$,#90018,#90016);\n\
         #90021=APPLIED_DOCUMENT_REFERENCE(#90018,'',(#90110));\n"
    ) + &table(90030, "#90004,#90005,#90006")
        + &table(90032, "#90007")
        + &table(90034, "#90008")
        + &table(90036, "#90004,#90005")
        + &table(90038, "#90004,#90005,#90006,#90009")
        + &table(90040, "#90004,#90006")
        + &table(90042, "#99999")
        + &property(90100, pds, 90032)
        + &property(90110, pds, 90010)
        + &property(90120, pds, 90034)
        + &property(90130, pds, 90036)
        + &property(90140, pds, 90038)
        + &property(90150, pds, 90040)
        + &property(90160, pds, 90042)
        + &property(90170, pds, 90013)
        + &property(90180, 90015, 90032);
    let at = text.rfind("ENDSEC;").unwrap();
    let text = format!("{}{more}{}", &text[..at], &text[at..]);
    let got = read_pmi(&parse(&text).unwrap().exchange);
    let of = |c: Cell| Cell {
        class: "c".into(),
        ..c
    };
    let table = General {
        cells: vec![of(sizes("", 0.0, 254.0, 12.7))],
        ..General::new("ASME Y14.5-2009", "K")
    };
    let places = General {
        cells: vec![of(decimals(2, None))],
        ..General::default()
    };
    let [part] = &got.parts[..] else {
        panic!("{got:?}")
    };
    assert_eq!(part.shape, pds);
    assert_eq!(part.pmi.general, [places, table]);
    let skipped: Vec<_> = got
        .skipped
        .iter()
        .map(|s| (s.entity, s.why.clone()))
        .collect();
    assert_eq!(
        skipped,
        [
            (90120, Skip::NoValue),
            (90130, Skip::NoValue),
            (90140, Skip::RangeKind),
            (90150, Skip::RangeKind),
            (90160, Skip::Broken),
            (90170, Skip::NoValue),
            (90180, Skip::Broken),
        ]
    );
}

/// Many properties of one large table give only a few times what the file holds.
#[test]
fn general_tolerances_that_share_a_table_do_not_multiply_it() {
    let (bodies, _) = every_kind();
    let text = export(&bodies, Pmi::default()).unwrap().into_parts().0.text;
    let pds = named(&parse(&text).unwrap().exchange, "PRODUCT_DEFINITION_SHAPE")[0].0;
    let cells: Vec<String> = (0..5000).map(|k| format!("#{}", 91_000 + k)).collect();
    let mut more = format!(
        "#90000=DEFAULT_TOLERANCE_TABLE('',({}),$);\n\
         #90001=MEASURE_REPRESENTATION_ITEM('number of decimal places',COUNT_MEASURE(2),$);\n",
        cells.join(",")
    );
    for cell in &cells {
        more += &format!(
            "{cell}=DEFAULT_TOLERANCE_TABLE_CELL('',SET_REPRESENTATION_ITEM((#90001)));\n"
        );
    }
    for k in 0..2000 {
        let id = 100_000 + 2 * k;
        more += &format!(
            "#{id}=PROPERTY_DEFINITION('',$,#{pds});\n\
             #{}=PROPERTY_DEFINITION_REPRESENTATION(#{id},#90000);\n",
            id + 1
        );
    }
    let at = text.rfind("ENDSEC;").unwrap();
    let text = format!("{}{more}{}", &text[..at], &text[at..]);
    let got = read_pmi(&parse(&text).unwrap().exchange);
    let read = got.parts[0].pmi.general.len();
    assert!((1..=6).contains(&read), "{read}");
    assert_eq!(read + got.skipped.len(), 2000);
    assert!(got.skipped.iter().all(|s| s.why == Skip::TooManyTolerances));
}

/// Of the NIST files, ftc_07 and ftc_10 give a profile of the whole part, 0.06 in and 1.5 mm to
/// three datums; none has a table of general tolerances.
#[test]
fn the_nist_tolerances_of_the_whole_part_are_read() {
    let Some(dir) = nist_dir() else { return };
    let mut found = Vec::new();
    for file in std::fs::read_dir(dir).unwrap() {
        let path = file.unwrap().path();
        if !path.to_string_lossy().contains("ap242") {
            continue;
        }
        let name = path.file_name().unwrap().to_string_lossy()[5..11].to_owned();
        let bytes = std::fs::read(&path).unwrap();
        let ex = parse(&String::from_utf8_lossy(&bytes)).unwrap().exchange;
        for part in read_pmi(&ex).parts {
            assert_eq!(part.pmi.general, []);
            for t in part.pmi.overall {
                assert_eq!(t.items, []);
                found.push((name.clone(), t.kind, t.value_mm, t.datums.len()));
            }
        }
    }
    found.sort_by(|a, b| a.0.cmp(&b.0));
    let [(a, ka, va, _), (b, kb, vb, _)] = &found[..] else {
        panic!("{found:?}")
    };
    assert_eq!((a.as_str(), b.as_str()), ("ftc_07", "ftc_10"));
    assert_eq!([*ka, *kb], [ToleranceKind::SurfaceProfile; 2]);
    assert!((va - 0.06 * 25.4).abs() < 1e-12 && (vb - 1.5).abs() < 1e-12);
}

/// A face whose own tolerance does not write stays out of the group: a general tolerance in its
/// place would be another requirement. A general one to a datum that is left out goes with it.
#[test]
fn a_face_whose_tolerance_was_left_out_is_not_in_the_group() {
    let bodies = [block([0.0; 3], [40.0, 30.0, 10.0])];
    let faces: Vec<On> = bodies[0]
        .faces()
        .map(|f| on(0, Item::Face(f.id())))
        .collect();
    let bad = tol(
        ToleranceKind::SurfaceProfile,
        "",
        -1.0,
        Zone::Width,
        None,
        vec![],
        vec![faces[0].clone()],
    );
    let plain = tol(
        ToleranceKind::SurfaceProfile,
        "",
        0.2,
        Zone::Width,
        None,
        vec![],
        vec![],
    );
    let to_a = Tolerance {
        datums: vec![one("A", None).into()],
        ..plain.clone()
    };
    let pmi = Pmi {
        datums: vec![Datum {
            letters: "A".into(),
            items: vec![],
        }],
        tolerances: vec![bad],
        overall: vec![to_a.clone()],
        unspecified: vec![plain, to_a],
        ..Pmi::default()
    };
    let part = Part {
        name: "Part",
        bodies: vec![Body::new("Block", &bodies[0])],
        pmi,
        ..Part::default()
    };
    let opts = WriteOptions::default().without_validation();
    let w = run(|cx| write(&[part], 0, &opts, cx)).unwrap();
    let left: Vec<_> = w
        .omitted
        .iter()
        .map(|(_, o)| match o {
            Omitted::Pmi { record, cause } => (*record, cause.name()),
            other => panic!("{other:?}"),
        })
        .collect();
    assert_eq!(
        left,
        [
            (Record::Datum(0), "step_pmi_no_items"),
            (Record::Tolerance(0), "step_pmi_not_a_length"),
            (Record::Overall(0), "step_pmi_datum_left_out"),
            (Record::Unspecified(1), "step_pmi_datum_left_out"),
        ]
    );
    let got = read_pmi(&w.into_parts().0.exchange).parts.remove(0).pmi;
    assert_eq!((got.overall.len(), got.unspecified.len()), (0, 1));
    assert_eq!(got.unspecified[0].items.len(), 5);
}

/// A file with the entities `more`, `$PDS` in them its part's shape.
fn file_with(more: &str) -> Exchange {
    let (bodies, _) = every_kind();
    let text = export(&bodies, Pmi::default()).unwrap().into_parts().0.text;
    let pds = named(&parse(&text).unwrap().exchange, "PRODUCT_DEFINITION_SHAPE")[0].0;
    let more = more.replace("$PDS", &format!("#{pds}"));
    let at = text.rfind("ENDSEC;").unwrap();
    parse(&format!("{}{more}{}", &text[..at], &text[at..]))
        .unwrap()
        .exchange
}

/// The class and a cell's text in complex instances, whose name is in `REPRESENTATION_ITEM`, are
/// read as in simple ones.
#[test]
fn a_class_in_a_complex_instance_is_read() {
    let ex = file_with(
        "#90001=PROPERTY_DEFINITION('',$,$PDS);
#90002=PROPERTY_DEFINITION_REPRESENTATION(#90001,#90003);
#90003=REPRESENTATION('default tolerances',(#90004),$);
#90004=(DESCRIPTIVE_REPRESENTATION_ITEM('ISO 2768-mK') REPRESENTATION_ITEM('tolerance class'));
#90005=REPRESENTATION_RELATIONSHIP('general tolerance definition',$,#90006,#90003);
#90006=DEFAULT_TOLERANCE_TABLE('',(#90007),$);
#90007=DEFAULT_TOLERANCE_TABLE_CELL('m',SET_REPRESENTATION_ITEM((#90008,#90009)));
#90008=MEASURE_REPRESENTATION_ITEM('number of decimal places',COUNT_MEASURE(2),$);
#90009=(DESCRIPTIVE_REPRESENTATION_ITEM('all of them') REPRESENTATION_ITEM('cell description'));
",
    );
    let got = read_pmi(&ex);
    assert_eq!(got.skipped, vec![]);
    let want = General {
        cells: vec![Cell {
            class: "m".into(),
            text: "all of them".into(),
            ..decimals(2, None)
        }],
        ..General::new("", "ISO 2768-mK")
    };
    assert_eq!(got.parts[0].pmi.general, [want]);
}

/// Properties that share one long text, a class, a cell's or a standard's name, copy it only a
/// few times; those past that are skipped, each listed.
#[test]
fn general_tolerances_that_share_a_text_do_not_multiply_it() {
    let long = "x".repeat(100_000);
    let shared = [
        format!(
            "#90003=REPRESENTATION('default tolerances',(#90004),$);\n\
             #90004=DESCRIPTIVE_REPRESENTATION_ITEM('tolerance class','{long}');\n"
        ),
        format!(
            "#90003=DEFAULT_TOLERANCE_TABLE('',(#90004),$);\n\
             #90004=DEFAULT_TOLERANCE_TABLE_CELL('{long}',SET_REPRESENTATION_ITEM((#90005)));\n\
             #90005=MEASURE_REPRESENTATION_ITEM('number of decimal places',COUNT_MEASURE(2),$);\n"
        ),
        format!(
            "#90003=DEFAULT_TOLERANCE_TABLE('',(#90004),$);\n\
             #90004=DEFAULT_TOLERANCE_TABLE_CELL('',SET_REPRESENTATION_ITEM((#90005,#90006)));\n\
             #90005=MEASURE_REPRESENTATION_ITEM('number of decimal places',COUNT_MEASURE(2),$);\n\
             #90006=DESCRIPTIVE_REPRESENTATION_ITEM('cell description','{long}');\n"
        ),
        format!(
            "#90003=REPRESENTATION('default tolerances',(#90004),$);\n\
             #90004=DESCRIPTIVE_REPRESENTATION_ITEM('tolerance class','m');\n\
             #90005=DOCUMENT('d','',$,$);\n#90006=PRODUCT('{long}','',$,());\n\
             #90007=DOCUMENT_PRODUCT_EQUIVALENCE('',$,#90005,#90006);\n"
        ),
    ];
    for (k, shared) in shared.iter().enumerate() {
        let mut more = shared.clone();
        for n in 0..500 {
            let id = 91_000 + 3 * n;
            more += &format!(
                "#{id}=PROPERTY_DEFINITION('',$,$PDS);\n\
                 #{}=PROPERTY_DEFINITION_REPRESENTATION(#{id},#90003);\n",
                id + 1
            );
            if k == 3 {
                more += &format!(
                    "#{}=APPLIED_DOCUMENT_REFERENCE(#90005,'',(#{id}));\n",
                    id + 2
                );
            }
        }
        let got = read_pmi(&file_with(&more));
        let general = &got.parts[0].pmi.general;
        assert_eq!(general.len(), 4, "{k}");
        assert_eq!(general.len() + got.skipped.len(), 500);
        assert!(got.skipped.iter().all(|s| s.why == Skip::TooManyTolerances));
    }
}

/// Tables without a cell count too, as often as the properties that share them go through them.
#[test]
fn general_tolerances_that_share_empty_tables_do_not_multiply_them() {
    let mut more = String::from(
        "#90003=REPRESENTATION('default tolerances',(#90004),$);\n\
         #90004=DESCRIPTIVE_REPRESENTATION_ITEM('tolerance class','m');\n\
         #90005=DEFAULT_TOLERANCE_TABLE('',(),$);\n",
    );
    for id in 100_000..102_000 {
        more += &format!(
            "#{id}=REPRESENTATION_RELATIONSHIP('general tolerance definition',$,#90005,#90003);\n"
        );
    }
    for id in (0..500).map(|n| 91_000 + 2 * n) {
        more += &format!(
            "#{id}=PROPERTY_DEFINITION('',$,$PDS);\n\
             #{}=PROPERTY_DEFINITION_REPRESENTATION(#{id},#90003);\n",
            id + 1
        );
    }
    let got = read_pmi(&file_with(&more));
    let read = got.parts[0].pmi.general.len();
    // 65536 looks in all, 2000 and a few for each.
    assert!((1..=33).contains(&read), "{read}");
    assert_eq!(read + got.skipped.len(), 500);
    assert!(got.skipped.iter().all(|s| s.why == Skip::TooManyTolerances));
}

/// A part's shape written as a complex instance is the part's, for its general tolerances too.
#[test]
fn a_general_tolerance_of_a_complex_part_shape_is_read() {
    let got = read_pmi(&file_with(
        "#90001=PROPERTY_DEFINITION('',$,#90010);\n\
         #90002=PROPERTY_DEFINITION_REPRESENTATION(#90001,#90003);\n\
         #90003=REPRESENTATION('default tolerances',(#90004),$);\n\
         #90004=DESCRIPTIVE_REPRESENTATION_ITEM('tolerance class','ISO 2768-mK');\n\
         #90010=(PRODUCT_DEFINITION_SHAPE() PROPERTY_DEFINITION('','',#90011));\n\
         #90011=PRODUCT_DEFINITION('','',$,$);\n",
    ));
    assert_eq!(got.skipped, vec![]);
    let part = got.parts.iter().find(|p| p.shape == 90_010).unwrap();
    assert_eq!(part.pmi.general, [General::new("", "ISO 2768-mK")]);
}

/// The links to the standard, the standard and a table's cell written as complex instances have
/// their attributes in the records of the entities these are from.
#[test]
fn a_standard_and_a_cell_in_complex_instances_are_read() {
    let own = "#90001=PROPERTY_DEFINITION('',$,$PDS);\n\
         #90002=PROPERTY_DEFINITION_REPRESENTATION(#90001,#90003);\n\
         #90003=DEFAULT_TOLERANCE_TABLE('',(#90004),$);\n\
         #90005=MEASURE_REPRESENTATION_ITEM('number of decimal places',COUNT_MEASURE(2),$);\n\
         #90013=PRODUCT('ISO 2768-1','',$,());\n";
    let cells = [
        "#90004=DEFAULT_TOLERANCE_TABLE_CELL('m',SET_REPRESENTATION_ITEM((#90005)));\n",
        "#90004=(COMPOUND_REPRESENTATION_ITEM(SET_REPRESENTATION_ITEM((#90005))) \
         DEFAULT_TOLERANCE_TABLE_CELL() REPRESENTATION_ITEM('m'));\n",
    ];
    let applied = [
        "#90010=APPLIED_DOCUMENT_REFERENCE(#90011,'',(#90001));\n",
        "#90010=(APPLIED_DOCUMENT_REFERENCE((#90001)) DOCUMENT_REFERENCE(#90011,''));\n",
    ];
    let documents = [
        "#90011=DOCUMENT('ISO 2768-1','',$,$);\n",
        "#90011=(CHARACTERIZED_OBJECT('','') DOCUMENT('ISO 2768-1','',$,$) DOCUMENT_FILE());\n",
        "#90011=DOCUMENT_FILE('ISO 2768-1','',$,$,'',$);\n",
        "#90011=DOCUMENT('d','',$,$);\n\
         #90012=DOCUMENT_PRODUCT_EQUIVALENCE('',$,#90011,#90013);\n",
        "#90011=DOCUMENT('d','',$,$);\n\
         #90012=(DOCUMENT_PRODUCT_ASSOCIATION('',$,#90011,#90014) DOCUMENT_PRODUCT_EQUIVALENCE());\n\
         #90014=PRODUCT_DEFINITION_FORMATION_WITH_SPECIFIED_SOURCE('','',#90013,.NOT_KNOWN.);\n",
        "#90011=DOCUMENT('d','',$,$);\n\
         #90012=DOCUMENT_PRODUCT_EQUIVALENCE('',$,#90011,#90014);\n\
         #90014=(PRODUCT_DEFINITION_FORMATION('','',#90013) \
         PRODUCT_DEFINITION_FORMATION_WITH_SPECIFIED_SOURCE(.NOT_KNOWN.));\n",
    ];
    let mut want = General::new("ISO 2768-1", "");
    want.cells = vec![Cell {
        class: "m".into(),
        ..decimals(2, None)
    }];
    for cell in cells {
        for applied in applied {
            for document in documents {
                let got = read_pmi(&file_with(&format!("{own}{cell}{applied}{document}")));
                assert_eq!(got.skipped, vec![], "{cell}{applied}{document}");
                assert_eq!(
                    got.parts[0].pmi.general,
                    [want.clone()],
                    "{cell}{applied}{document}"
                );
            }
        }
    }
}

/// A general tolerance whose table, standard or property the file refers to and does not have is
/// skipped, and not read without it.
#[test]
fn a_general_tolerance_that_refers_to_what_the_file_lacks_is_skipped() {
    let own = "#90002=PROPERTY_DEFINITION_REPRESENTATION(#90001,#90003);\n\
         #90003=REPRESENTATION('default tolerances',(#90004),$);\n\
         #90004=DESCRIPTIVE_REPRESENTATION_ITEM('tolerance class','ISO 2768-mK');\n";
    let property = "#90001=PROPERTY_DEFINITION('',$,$PDS);\n";
    let table = |a: &str, b: &str| {
        format!("#90005=REPRESENTATION_RELATIONSHIP('general tolerance definition',$,{a},{b});\n")
    };
    let applied = "#90006=APPLIED_DOCUMENT_REFERENCE(#90007,'',(#90001));\n";
    for (more, why) in [
        (table("#99999", "#90003"), Skip::Broken),
        (table("#90003", "#99999"), Skip::Broken),
        (table("$", "#90003"), Skip::Broken),
        (table("#90003", "$"), Skip::Broken),
        (applied.to_owned(), Skip::Broken),
        (applied.replace("#90007", "$"), Skip::Broken),
        (
            applied.to_owned()
                + "#90007=DOCUMENT('d','',$,$);\n\
                   #90008=DOCUMENT_PRODUCT_EQUIVALENCE('',$,#90007,#99999);\n",
            Skip::Broken,
        ),
        (
            applied.to_owned() + "#90007=DOCUMENT('','',$,$);\n",
            Skip::NoValue,
        ),
    ] {
        let got = read_pmi(&file_with(&format!("{property}{own}{more}")));
        assert!(got.parts.iter().all(|p| p.pmi.general.is_empty()), "{more}");
        let skipped: Vec<_> = got.skipped.iter().map(|s| (s.entity, &s.why)).collect();
        assert_eq!(skipped, [(90_001, &why)], "{more}");
    }
    // Of no property.
    let got = read_pmi(&file_with(&own.replace("#90001", "$")));
    let skipped: Vec<_> = got.skipped.iter().map(|s| (s.entity, &s.why)).collect();
    assert_eq!(skipped, [(90_002, &Skip::Broken)]);
    let got = read_pmi(&file_with(&format!("{property}{own}")));
    assert_eq!(got.skipped, vec![]);
}

/// A cell whose range or deviations are the wrong way round, or the same, is no tolerance: the
/// general tolerance is skipped, as the writer refuses it.
#[test]
fn a_cell_with_its_limits_the_wrong_way_round_is_skipped() {
    let ex = file_with("");
    let unit = |name: &str| {
        let mut units = ex.instances().filter(|(_, e)| e.has(name));
        units.next().unwrap().0
    };
    let (mm, rad) = (unit("LENGTH_UNIT"), unit("PLANE_ANGLE_UNIT"));
    let read = |from: f64, to: f64, lower: f64, upper: f64, kind: &str, unit: u64| {
        read_pmi(&file_with(&format!(
            "#90001=PROPERTY_DEFINITION('',$,$PDS);\n\
             #90002=PROPERTY_DEFINITION_REPRESENTATION(#90001,#90003);\n\
             #90003=DEFAULT_TOLERANCE_TABLE('',(#90004),$);\n\
             #90004=DEFAULT_TOLERANCE_TABLE_CELL('m',SET_REPRESENTATION_ITEM((#90005,#90006,#90007,#90008)));\n\
             #90005=MEASURE_REPRESENTATION_ITEM('lower limit',LENGTH_MEASURE({from:?}),#{mm});\n\
             #90006=MEASURE_REPRESENTATION_ITEM('upper limit',LENGTH_MEASURE({to:?}),#{mm});\n\
             #90007=MEASURE_REPRESENTATION_ITEM('lower tolerance value',{kind}({lower:?}),#{unit});\n\
             #90008=MEASURE_REPRESENTATION_ITEM('upper tolerance value',{kind}({upper:?}),#{unit});\n"
        )))
    };
    for (kind, unit) in [("LENGTH_MEASURE", mm), ("PLANE_ANGLE_MEASURE", rad)] {
        let got = read(0.0, 6.0, -0.1, 0.2, kind, unit);
        assert_eq!(got.skipped, vec![]);
        assert_eq!(got.parts[0].pmi.general.len(), 1);
        for (from, to, lower, upper) in [
            (0.0, 6.0, 0.2, 0.1),
            (0.0, 6.0, 0.1, 0.1),
            (6.0, 3.0, -0.1, 0.1),
            (3.0, 3.0, -0.1, 0.1),
            (-1.0, 3.0, -0.1, 0.1),
        ] {
            let got = read(from, to, lower, upper, kind, unit);
            assert!(got.parts.iter().all(|p| p.pmi.general.is_empty()));
            let skipped: Vec<_> = got.skipped.iter().map(|s| (s.entity, &s.why)).collect();
            assert_eq!(
                skipped,
                [(90_001, &Skip::NoValue)],
                "{from} {to} {lower} {upper}"
            );
        }
    }
}

/// A deviation is read in its own unit. A zero stays zero. One that the unit takes to zero or past a
/// number, or whose unit measures something else, is no value, and the tolerance is skipped.
#[test]
fn a_deviation_its_unit_does_not_give_is_no_value() {
    let ex = file_with("");
    let unit = |name: &str| ex.instances().find(|(_, e)| e.has(name)).unwrap().0;
    let (mm, rad) = (unit("LENGTH_UNIT"), unit("PLANE_ANGLE_UNIT"));
    let read = |upper: f64, kind: &str, unit: u64| {
        read_pmi(&file_with(&format!(
            "#90001=PROPERTY_DEFINITION('',$,$PDS);\n\
             #90002=PROPERTY_DEFINITION_REPRESENTATION(#90001,#90003);\n\
             #90003=DEFAULT_TOLERANCE_TABLE('',(#90004),$);\n\
             #90004=DEFAULT_TOLERANCE_TABLE_CELL('m',SET_REPRESENTATION_ITEM((#90005,#90006,#90007,#90008)));\n\
             #90005=MEASURE_REPRESENTATION_ITEM('lower limit',LENGTH_MEASURE(0.),#{mm});\n\
             #90006=MEASURE_REPRESENTATION_ITEM('upper limit',LENGTH_MEASURE(6.),#{mm});\n\
             #90007=MEASURE_REPRESENTATION_ITEM('lower tolerance value',{kind}(-1.),#{unit});\n\
             #90008=MEASURE_REPRESENTATION_ITEM('upper tolerance value',{kind}({upper:?}),#{unit});\n\
             #90009=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.KILO.,.METRE.));\n\
             #90010=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.FEMTO.,.METRE.));\n"
        )))
    };
    let (length, angle) = ("LENGTH_MEASURE", "PLANE_ANGLE_MEASURE");
    for (upper, unit, want) in [(0.0, 90_009, 0.0), (0.0, 90_010, 0.0), (2.0, 90_009, 2e6)] {
        let got = read(upper, length, unit);
        assert_eq!(got.skipped, vec![], "{upper} in #{unit}");
        let cell = &got.parts[0].pmi.general[0].cells[0];
        let Some(Allowed::Length { upper: read, .. }) = cell.limits else {
            panic!("{cell:?}");
        };
        assert_eq!(read, want, "{upper} in #{unit}");
    }
    for (what, upper, kind, unit) in [
        ("lost to zero", 1e-320, length, 90_010),
        ("past a number", 1e305, length, 90_009),
        ("a length in radians", 2.0, length, rad),
        ("an angle in millimetres", 2.0, angle, mm),
    ] {
        let got = read(upper, kind, unit);
        assert!(got.parts.iter().all(|p| p.pmi.general.is_empty()), "{what}");
        let skipped: Vec<_> = got.skipped.iter().map(|s| (s.entity, &s.why)).collect();
        assert_eq!(skipped, [(90_001, &Skip::NoValue)], "{what}");
    }
}

/// A face that only a frame below a tolerance of the whole part names has a tolerance of its own:
/// the group of the others that is written does not have it.
#[test]
fn a_face_refined_below_the_whole_part_is_not_in_the_group() {
    let bodies = [block([0.0; 3], [40.0, 30.0, 10.0])];
    let faces: Vec<On> = bodies[0]
        .faces()
        .map(|f| on(0, Item::Face(f.id())))
        .collect();
    let profile = |value: f64, items: Vec<On>| {
        let kind = ToleranceKind::SurfaceProfile;
        tol(kind, "", value, Zone::Width, None, vec![], items)
    };
    let mut whole = profile(0.5, vec![]);
    whole.lower = vec![profile(0.1, vec![faces[2].clone()])];
    let pmi = Pmi {
        overall: vec![whole],
        unspecified: vec![profile(0.2, vec![])],
        ..Pmi::default()
    };
    let text = export(&bodies, pmi).unwrap().into_parts().0.text;
    let (ex, imp) = read_back(&text);
    let got = read_pmi(&ex);
    assert_eq!(got.skipped, vec![]);
    let back = on_bodies(&got, &imp.built).parts.remove(0).pmi;
    // Read, the group is a tolerance of its faces.
    let all = back.tolerances.iter().chain(&back.unspecified);
    let group: Vec<_> = all.filter(|t| t.value_mm == 0.2).collect();
    let [group] = group[..] else {
        panic!("{back:?}")
    };
    assert_eq!(group.items.len(), 5);
    let refined = &back.overall[0].lower[0].items;
    assert_eq!(refined.len(), 1);
    assert!(!group.items.contains(&refined[0]));
}

/// A note on a general tolerance has no place in a file, where that is a property as the note is:
/// it is left out and named, and the general tolerance is written.
#[test]
fn a_note_on_a_general_tolerance_is_left_out_and_named() {
    let (bodies, _) = every_kind();
    let pmi = Pmi {
        general: vec![General::new("ISO 2768-1", "m")],
        notes: vec![Note::new("x", NoteOn::Record(Record::General(0)))],
        ..Pmi::default()
    };
    let part = Part {
        name: "Part",
        bodies: bodies.iter().map(|b| Body::new("Body", b)).collect(),
        pmi,
        ..Part::default()
    };
    let w = run(|cx| write(&[part], 0, &WriteOptions::default(), cx)).unwrap();
    let left = format!("{:?}", w.omitted);
    assert!(left.contains("NoteRecord"), "{left}");
    let got = read_pmi(&parse(&w.into_parts().0.text).unwrap().exchange);
    assert_eq!(got.parts[0].pmi.general, [General::new("ISO 2768-1", "m")]);
    assert!(got.parts[0].pmi.notes.is_empty());
}
