// Written for solidcorex (docs/research/100-step-pmi.md). Apache-2.0.
//! Text notes (CAx-IF recommended practice 4.1 §7.4): written, read back, counted, refused, and
//! read from files in the forms other systems write.

use super::pmi::edition::plate;
use super::pmi::{every_kind, export, named, nist_dir, on, on_file};
use super::*;
use scx_p21::protocol::Ap242Edition;
use scx_step::pmi::counts::{self, Count};
use scx_step::pmi::{
    FileItem, Item, Line, Note, NoteOn, On, Pmi, Record, Skip, Skipped, on_bodies, read as read_pmi,
};
use scx_step::write::PmiCause;

/// Every record of `every_kind` with a note on it, notes on the part, a face, an edge and a face,
/// a vertex and a cylinder's centre, and one of named and of blank lines.
fn every_note() -> (Vec<Brep>, Pmi<On>) {
    let (bodies, mut pmi) = every_kind();
    let face = |b: usize, k: usize| on(b, Item::Face(bodies[b].faces().nth(k).unwrap().id()));
    let edge = on(0, Item::Edge(bodies[0].edges().next().unwrap().id()));
    let vertex = on(0, Item::Vertex(bodies[0].vertices().next().unwrap().id()));
    let round = bodies[1]
        .faces()
        .find(|f| matches!(f.surface(), scx_surface::Surface::Cylinder(_)))
        .unwrap()
        .id();
    let mut notes = vec![
        Note::new(
            "NOTES (UNLESS OTHERWISE SPECIFIED):\n\n1. IT'S 5° \\w ±0,1 – ⌴ 😀",
            NoteOn::Part,
        ),
        Note::new("F1.2", NoteOn::Items(vec![face(0, 0)])),
        Note::new("2 SURFACES", NoteOn::Items(vec![face(0, 1), face(1, 0)])),
        Note::new("EDGE AND FACE", NoteOn::Items(vec![edge, face(0, 2)])),
        Note::new("CORNER", NoteOn::Items(vec![vertex])),
        Note::new("AXIS", NoteOn::Items(vec![on(1, Item::Centre(round))])),
        Note {
            lines: vec![
                Line {
                    name: "Text.1".into(),
                    text: "one".into(),
                },
                Line::default(),
                Line {
                    name: "Text.1".into(),
                    text: " ".into(),
                },
            ],
            on: NoteOn::Part,
        },
    ];
    let records = (0..pmi.datums.len())
        .map(Record::Datum)
        .chain((0..pmi.dimensions.len()).map(Record::Dimension))
        .chain((0..pmi.tolerances.len()).map(Record::Tolerance));
    notes.extend(records.map(|r| Note::new(&format!("{r:?}"), NoteOn::Record(r))));
    pmi.notes = notes;
    (bodies, pmi)
}

/// What is written reads back as given, on the same items and records, and comes back on the
/// imported bodies.
#[test]
fn notes_read_back_as_they_were_written() {
    let (bodies, pmi) = every_note();
    let w = export(&bodies, pmi.clone()).unwrap();
    let text = w.clone().into_parts().0.text;
    let (ex, imp) = read_back(&text);
    let got = read_pmi(&ex);
    assert_eq!(got.skipped, vec![]);
    assert_eq!(got.parts.len(), 1);
    assert_eq!(got.parts[0].pmi, on_file(&w, &pmi));
    let back = on_bodies(&got, &imp.built).parts.remove(0);
    assert_eq!(back.left, vec![]);
    let back = back.pmi;
    assert_eq!(back.notes.len(), pmi.notes.len());
    for (a, b) in back.notes.iter().zip(&pmi.notes) {
        assert_eq!(a.lines, b.lines);
        if let NoteOn::Part | NoteOn::Record(_) = b.on {
            assert_eq!(a.on, b.on);
        }
    }
    // Figure 77: one property for each note, one text for each line, nothing of an attribute.
    let of = |kind: &str| named(&ex, kind).len();
    let lines: usize = pmi.notes.iter().map(|n| n.lines.len()).sum();
    let semantic = named(&ex, "PROPERTY_DEFINITION")
        .iter()
        .filter(|(_, e)| e.params()[0].as_str() == Some("semantic text"))
        .count();
    assert_eq!(semantic, pmi.notes.len());
    let qualified = pmi.dimensions.iter().filter(|d| d.qualifier.is_some());
    assert_eq!(
        of("DESCRIPTIVE_REPRESENTATION_ITEM"),
        lines + qualified.count()
    );
    assert_eq!(of("GENERAL_PROPERTY"), 0);
    assert_eq!(of("GENERAL_PROPERTY_ASSOCIATION"), 0);
}

/// A part with notes alone, and a note left out with what it is on when that did not come in.
#[test]
fn a_part_may_have_notes_alone() {
    let (bodies, mut pmi) = every_note();
    pmi = Pmi {
        notes: pmi.notes[..2].to_vec(),
        ..Pmi::default()
    };
    assert!(!pmi.is_empty());
    let w = export(&bodies, pmi.clone()).unwrap();
    let got = read_pmi(&parse(&w.clone().into_parts().0.text).unwrap().exchange);
    assert_eq!((got.parts.len(), &got.skipped), (1, &vec![]));
    assert_eq!(got.parts[0].pmi, on_file(&w, &pmi));
    let none = on_bodies(&got, &[]).parts.remove(0);
    let left = none.left;
    assert_eq!(
        none.pmi.notes,
        [Note::new(&pmi.notes[0].text(), NoteOn::Part)]
    );
    let NoteOn::Items(items) = &got.parts[0].pmi.notes[1].on else {
        panic!()
    };
    assert_eq!(left, [(Record::Note(1), items[0].clone())]);
}

/// A part with notes states Table 17's four counts, each what the file has; one without states
/// none of them.
#[test]
fn a_part_with_notes_states_their_counts() {
    let (bodies, pmi) = every_note();
    let write_it = |pmi: Pmi<On>| {
        let part = Part {
            name: "Part",
            part_number: "",
            revision: "",
            bodies: bodies.iter().map(|b| Body::new("Body", b)).collect(),
            children: Vec::new(),
            pmi,
            ..Part::default()
        };
        let w = run(|cx| write(&[part], 0, &WriteOptions::default(), cx)).unwrap();
        w.into_parts().0.text
    };
    let text = write_it(pmi.clone());
    let ex = parse(&text).unwrap().exchange;
    let got = read_pmi(&ex);
    assert_eq!(counts::check(&ex, &got).mismatches, []);
    let stated: Vec<(Count, u64)> = counts::stated(&ex)
        .stated
        .iter()
        .map(|s| (s.count, s.value))
        .filter(|s| Count::OF_NOTES.contains(&s.0))
        .collect();
    let records = pmi.datums.len() + pmi.dimensions.len() + pmi.tolerances.len();
    assert_eq!(
        stated,
        [
            (Count::Notes, pmi.notes.len() as u64),
            (Count::NotesOnPart, 2),
            (Count::NotesOnGeometry, 5),
            (Count::NotesOnPmi, records as u64),
        ]
    );
    // A note the reader skips is the mismatch, and accounts for it.
    let lost = text.replacen("'','F1.2'", "'',''", 1);
    assert_ne!(lost, text);
    let ex = parse(&lost).unwrap().exchange;
    let got = read_pmi(&ex);
    assert!(matches!(
        got.skipped[..],
        [Skipped {
            why: Skip::NoText,
            ..
        }]
    ));
    let found = counts::check(&ex, &got).mismatches;
    assert_eq!(found[0].count, Count::Notes);
    assert!(found[0].accounted());

    let plain = write_it(Pmi {
        notes: Vec::new(),
        ..pmi
    });
    assert!(!plain.contains("semantic text"));
}

/// A note that cannot be written refuses the whole file, naming the note and why.
#[test]
fn a_note_that_cannot_be_written_refuses_the_write() {
    let (bodies, good) = every_note();
    let refused = |note: Note<On>| {
        let mut pmi = good.clone();
        pmi.notes = vec![good.notes[0].clone(), note];
        match export(&bodies, pmi) {
            Err(WriteError::Pmi { record, cause, .. }) => (record, cause.name()),
            other => panic!("{:?}", other.map(|_| ())),
        }
    };
    let empty = Note {
        lines: Vec::new(),
        on: NoteOn::Part,
    };
    let at = Record::Note(1);
    assert_eq!(refused(empty), (at, PmiCause::NoteText.name()));
    assert_eq!(
        refused(Note::new("\n", NoteOn::Part)),
        (at, "step_pmi_note_text")
    );
    assert_eq!(
        refused(Note::new("x", NoteOn::Items(Vec::new()))),
        (at, "step_pmi_no_items")
    );
    for of in [Record::Datum(99), Record::Note(0)] {
        assert_eq!(
            refused(Note::new("x", NoteOn::Record(of))),
            (at, "step_pmi_note_record")
        );
    }
}

/// The forms other systems write: a note on the part itself, on an aspect without geometry, on a
/// group, on the lower frame of a composite tolerance, of several lines and with another case of
/// the property's name; and each that cannot be read skipped with its cause.
#[test]
fn notes_in_other_systems_forms_are_read_or_skipped_with_a_cause() {
    let (bodies, _) = every_kind();
    let w = export(&bodies, Pmi::default()).unwrap();
    let text = w.into_parts().0.text;
    let ex = parse(&text).unwrap().exchange;
    let pds = named(&ex, "PRODUCT_DEFINITION_SHAPE")[0].0;
    let pd = named(&ex, "PRODUCT_DEFINITION")[0].0;
    let rep = named(&ex, "ADVANCED_BREP_SHAPE_REPRESENTATION")[0].0;
    let faces: Vec<u64> = named(&ex, "ADVANCED_FACE").iter().map(|f| f.0).collect();
    let (f0, f1) = (faces[0], faces[1]);
    let mm = named(&ex, "LENGTH_UNIT")[0].0;
    let note = |id: u64, on: u64, items: &str| {
        format!(
            "#{id}=PROPERTY_DEFINITION('Semantic Text ',$,#{on});\n\
             #{}=PROPERTY_DEFINITION_REPRESENTATION(#{id},#{});\n\
             #{}=REPRESENTATION('',({items}),$);\n",
            id + 1,
            id + 2,
            id + 2
        )
    };
    let more = format!(
        "#90001=DESCRIPTIVE_REPRESENTATION_ITEM('Text.1','one');\n\
         #90002=(DESCRIPTIVE_REPRESENTATION_ITEM('two') REPRESENTATION_ITEM('Text.2'));\n\
         #90003=SHAPE_ASPECT('','NOTE',#{pds},.T.);\n\
         #90004=SHAPE_ASPECT('',$,#{pds},.T.);\n\
         #90005=GEOMETRIC_ITEM_SPECIFIC_USAGE('',$,#90004,#{rep},#{f0});\n\
         #90006=SHAPE_ASPECT('',$,#{pds},.T.);\n\
         #90007=GEOMETRIC_ITEM_SPECIFIC_USAGE('',$,#90006,#{rep},#{f1});\n\
         #90008=COMPOSITE_GROUP_SHAPE_ASPECT('','multiple elements',#{pds},.T.);\n\
         #90009=SHAPE_ASPECT_RELATIONSHIP('',$,#90008,#90004);\n\
         #90010=SHAPE_ASPECT_RELATIONSHIP('',$,#90008,#90006);\n\
         #90011=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(0.1),#{mm});\n\
         #90012=SURFACE_PROFILE_TOLERANCE('up','',#90011,#90004);\n\
         #90013=SURFACE_PROFILE_TOLERANCE('low','',#90011,#90004);\n\
         #90014=GEOMETRIC_TOLERANCE_RELATIONSHIP('composite','',#90012,#90013);\n\
         #90015=DESCRIPTIVE_REPRESENTATION_ITEM('','');\n"
    ) + &note(90100, pd, "#90001,#90002")
        + &note(90110, 90003, "#90001")
        + &note(90120, 90008, "#90001")
        + &note(90130, 90013, "#90001")
        + &note(90140, pds, "#90015")
        + &note(90150, rep, "#90001")
        + &note(90160, 99999, "#90001")
        + &note(90170, pds, "#99999")
        + "#90180=PROPERTY_DEFINITION('semantic text',$,#90003);\n";
    let at = text.rfind("ENDSEC;").unwrap();
    let text = format!("{}{more}{}", &text[..at], &text[at..]);
    let got = read_pmi(&parse(&text).unwrap().exchange);
    let [part] = &got.parts[..] else {
        panic!("{got:?}")
    };
    assert_eq!(part.shape, pds);
    let notes: Vec<_> = part
        .pmi
        .notes
        .iter()
        .map(|n| (n.text(), n.on.clone()))
        .collect();
    let one = || "one".to_owned();
    assert_eq!(
        notes,
        [
            ("one\ntwo".to_owned(), NoteOn::Part),
            (one(), NoteOn::Part),
            (
                one(),
                NoteOn::Items(vec![FileItem::Face(f0), FileItem::Face(f1)])
            ),
            (one(), NoteOn::Record(Record::Tolerance(0))),
        ]
    );
    assert_eq!(part.pmi.notes[0].lines[1].name, "Text.2");
    let skipped: Vec<_> = got.skipped.iter().map(|s| (s.entity, &s.why)).collect();
    assert_eq!(
        skipped,
        [
            (90140, &Skip::NoText),
            (90150, &Skip::NotePlace { entity: rep }),
            (90160, &Skip::Broken),
            (90170, &Skip::Broken),
            (90180, &Skip::NoText),
        ]
    );
}

/// A small file whose many notes share one long text or one large feature gives only a few times
/// what it holds; the notes past that are skipped, each listed.
#[test]
fn notes_that_share_their_text_do_not_multiply_it() {
    let (bodies, _) = every_kind();
    let text = export(&bodies, Pmi::default()).unwrap().into_parts().0.text;
    let pds = named(&parse(&text).unwrap().exchange, "PRODUCT_DEFINITION_SHAPE")[0].0;
    let long = "x".repeat(100_000);
    let mut more = format!(
        "#90001=DESCRIPTIVE_REPRESENTATION_ITEM('','{long}');\n#90002=REPRESENTATION('',(#90001),$);\n"
    );
    for k in 0..1000 {
        let id = 91_000 + 2 * k;
        more += &format!(
            "#{id}=PROPERTY_DEFINITION('semantic text',$,#{pds});\n\
             #{}=PROPERTY_DEFINITION_REPRESENTATION(#{id},#90002);\n",
            id + 1
        );
    }
    let at = text.rfind("ENDSEC;").unwrap();
    let text = format!("{}{more}{}", &text[..at], &text[at..]);
    let got = read_pmi(&parse(&text).unwrap().exchange);
    let notes = &got.parts[0].pmi.notes;
    assert_eq!(notes.len(), 4);
    assert_eq!(notes.len() + got.skipped.len(), 1000);
    assert!(got.skipped.iter().all(|s| s.why == Skip::TooManyNotes));
}

/// The 17 NIST AP242 files (US Government works, fetched by `cargo xtask corpus fetch nist-pmi`,
/// never committed) hold 96 notes: each is read, with every line and character the file gives.
/// Without `SCX_CORPUS_CACHE` the test says so and passes.
#[test]
fn every_note_of_the_nist_files_is_read() {
    let Some(dir) = nist_dir() else { return };
    let mut files: Vec<_> = std::fs::read_dir(dir)
        .unwrap()
        .filter_map(|e| e.ok().map(|e| e.path()))
        .filter(|p| p.extension().is_some_and(|x| x == "stp"))
        .filter(|p| p.to_string_lossy().contains("ap242"))
        .collect();
    files.sort();
    assert_eq!(files.len(), 17, "{files:?}");
    let (mut census, mut read) = (0, 0);
    let mut on_what = [0; 3];
    let mut each = Vec::new();
    for file in files {
        let name = file.file_name().unwrap().to_string_lossy().into_owned();
        let bytes = std::fs::read(&file).unwrap();
        let ex = parse(&String::from_utf8_lossy(&bytes)).unwrap().exchange;
        // The file's own notes and their texts, by the entity graph alone.
        let mut want: Vec<Vec<String>> = Vec::new();
        for (id, e) in ex.instances() {
            if e.name() != "PROPERTY_DEFINITION" || e.params()[0].as_str() != Some("semantic text")
            {
                continue;
            }
            let link = named(&ex, "PROPERTY_DEFINITION_REPRESENTATION")
                .into_iter()
                .find(|(_, l)| rid(&l.params()[0]) == id)
                .unwrap()
                .1;
            let rep = get(&ex, rid(&link.params()[1]));
            let items = rep.params()[1].as_list().unwrap();
            let text = |i: &Param| match &get(&ex, rid(i)).params()[1] {
                // ftc_08 leaves five empty lines unset.
                Param::Unset => String::new(),
                text => text.as_str().unwrap().to_owned(),
            };
            // An item with line breaks is as many lines.
            let texts: Vec<String> = items.iter().map(text).collect();
            want.push(texts.join("\n").split('\n').map(str::to_owned).collect());
        }
        let got = read_pmi(&ex);
        let notes: Vec<_> = got.parts.iter().flat_map(|p| &p.pmi.notes).collect();
        let mut texts: Vec<Vec<String>> = notes
            .iter()
            .map(|n| n.lines.iter().map(|l| l.text.clone()).collect())
            .collect();
        for n in &notes {
            on_what[match n.on {
                NoteOn::Part => 0,
                NoteOn::Items(_) => 1,
                NoteOn::Record(_) => 2,
            }] += 1;
        }
        census += want.len();
        read += texts.len();
        want.sort();
        texts.sort();
        assert_eq!(texts, want, "{name}");
        each.push((name[5..11].to_owned(), texts.len()));
    }
    eprintln!("on part, items, records: {on_what:?}");
    assert_eq!((census, read), (96, 96));
    each.retain(|e| e.1 > 0);
    let each: Vec<(&str, usize)> = each.iter().map(|(f, n)| (f.as_str(), *n)).collect();
    assert_eq!(
        each,
        [
            ("ctc_02", 2),
            ("ctc_04", 4),
            ("ftc_06", 7),
            ("ftc_07", 15),
            ("ftc_08", 11),
            ("ftc_09", 3),
            ("ftc_10", 18),
            ("ftc_11", 6),
            ("stc_06", 1),
            ("stc_07", 4),
            ("stc_08", 3),
            ("stc_09", 3),
            ("stc_10", 19),
        ]
    );
}

/// Two notes of the NIST files to the character, and the counts `stc_08` states of its three:
/// none on the part or on geometry, as each is on an aspect made for it.
#[test]
fn nist_notes_are_read_to_the_character_and_counted_as_the_file_does() {
    let Some(dir) = nist_dir() else { return };
    let file = |name: &str| {
        let bytes = std::fs::read(dir.join(name)).unwrap();
        parse(&String::from_utf8_lossy(&bytes)).unwrap().exchange
    };
    let texts = |ex: &Exchange| -> Vec<String> {
        let read = read_pmi(ex);
        let notes = read.parts.iter().flat_map(|p| &p.pmi.notes);
        notes.map(Note::text).collect()
    };
    // The second of ftc_06 (#9774) and of ctc_04 (#20386, the counterbore's sign).
    let ftc_06 = file("nist_ftc_06_asme1_ap242-e2.stp");
    assert_eq!(texts(&ftc_06)[1], "4X INDIVIDUALLY");
    let ctc_04 = file("nist_ctc_04_asme1_ap242-e1.stp");
    assert_eq!(texts(&ctc_04)[1], "\u{2334}");
    let stc_08 = file("nist_stc_08_asme1_ap242-e3.stp");
    let stated: Vec<_> = counts::stated(&stc_08)
        .stated
        .iter()
        .filter(|s| Count::OF_NOTES.contains(&s.count))
        .map(|s| s.value)
        .collect();
    assert_eq!(stated, [3, 0, 0, 3]);
    let found = counts::check(&stc_08, &read_pmi(&stc_08)).mismatches;
    assert!(
        found.iter().all(|m| !Count::OF_NOTES.contains(&m.count)),
        "{found:?}"
    );
}

/// A note of two lines with ⌀ and ° is two items and the same two lines again; an item with line
/// breaks in it, in either spelling, is as many lines, and each is an item of its own when
/// written.
#[test]
fn a_line_is_an_item_whichever_way_it_came() {
    let (bodies, _) = every_kind();
    let two = "⌀ 5 H7 THRU\nCHAMFER 1 x 45°";
    let with = |note: Note<On>| {
        let pmi = Pmi {
            notes: vec![note],
            ..Pmi::default()
        };
        export(&bodies, pmi).unwrap().into_parts().0.text
    };
    let read = |text: &str| {
        let mut got = read_pmi(&parse(text).unwrap().exchange);
        got.parts.remove(0).pmi.notes.remove(0)
    };
    let text = with(Note::new(two, NoteOn::Part));
    let ex = parse(&text).unwrap().exchange;
    assert_eq!(named(&ex, "DESCRIPTIVE_REPRESENTATION_ITEM").len(), 2);
    let got = read(&text);
    assert_eq!((got.lines.len(), got.text().as_str()), (2, two));

    let whole = with(Note::new("ONE LINE", NoteOn::Part));
    for form in [r"A\X\0AB", r"A\X\0D\X\0AB", r"A\X2\000A\X0\B"] {
        let got = read(&whole.replace("ONE LINE", form));
        assert_eq!(
            got,
            Note {
                on: NoteOn::Part,
                ..Note::new("A\nB", NoteOn::Part)
            },
            "{form}"
        );
    }
    let one = Line {
        name: "Text.1".into(),
        text: "A\nB".into(),
    };
    let got = read(&with(Note {
        lines: vec![one],
        on: NoteOn::Part,
    }));
    assert_eq!(got.lines.len(), 2);
    assert!(got.lines.iter().all(|l| l.name == "Text.1"));
}

/// A note on a tolerance or an ordinary size is a property on that record, which AP242 takes
/// from edition 2 on: it takes the file there, and in edition 1 it is left out and listed. The
/// other notes ask for none.
#[test]
fn a_note_on_a_tolerance_or_a_size_needs_edition_2() {
    let (bodies, pmi) = every_note();
    let write_it = |notes: Vec<Note<On>>, edition: Option<Ap242Edition>| {
        let part = Part {
            name: "Part",
            bodies: bodies.iter().map(|b| Body::new("Body", b)).collect(),
            pmi: Pmi {
                notes,
                ..pmi.clone()
            },
            ..Part::default()
        };
        let opts = WriteOptions::default().without_validation();
        let opts = match edition {
            Some(edition) => opts.in_edition(edition),
            None => opts,
        };
        run(|cx| write(&[part], 0, &opts, cx)).unwrap()
    };
    let asks = |n: &&Note<On>| match n.on {
        NoteOn::Record(Record::Tolerance(_)) => true,
        NoteOn::Record(Record::Dimension(k)) => {
            let d = &pmi.dimensions[k];
            use scx_step::pmi::Measured::{Pattern, Size};
            matches!(d.measured, Size { .. } | Pattern { .. }) && d.datum.is_none()
        }
        _ => false,
    };
    let (some, others): (Vec<_>, Vec<_>) = pmi.notes.iter().partition(asks);
    assert!(some.len() > 6 && others.len() > 9);
    let own = |notes: &[&Note<On>]| notes.iter().map(|n| (*n).clone()).collect::<Vec<_>>();
    let plain = write_it(own(&others), None);
    assert_eq!(plain.edition, Ap242Edition::First);
    for note in &some {
        let w = write_it(own(&[note]), None);
        assert_eq!(w.edition, Ap242Edition::Second, "{:?}", note.on);
    }
    let first = write_it(pmi.notes.clone(), Some(Ap242Edition::First));
    assert_eq!(first.edition, Ap242Edition::First);
    let left: Vec<_> = first.omitted.iter().map(|(_, o)| o.clone()).collect();
    let want: Vec<_> = (0..pmi.notes.len())
        .filter(|&k| asks(&&pmi.notes[k]))
        .map(|k| Omitted::Pmi {
            record: Record::Note(k),
            cause: PmiCause::Edition {
                first: Ap242Edition::Second,
            },
        })
        .collect();
    assert_eq!(left, want);
    let got = read_pmi(&first.into_parts().0.exchange);
    assert_eq!(got.parts[0].pmi.notes.len(), others.len());
}

/// A note on a record that is left out goes with it, and the notes after it stay on theirs.
#[test]
fn a_note_goes_with_the_record_it_is_on() {
    let (bodies, mut pmi) = every_note();
    pmi.tolerances[1].value_mm = -1.0;
    let on = |k: usize| Record::Tolerance(k);
    pmi.notes = vec![
        Note::new("first", NoteOn::Record(on(1))),
        Note::new("second", NoteOn::Record(on(2))),
    ];
    let part = Part {
        name: "Part",
        bodies: bodies.iter().map(|b| Body::new("Body", b)).collect(),
        pmi: pmi.clone(),
        ..Part::default()
    };
    let opts = WriteOptions::default().without_validation();
    let w = run(|cx| write(&[part], 0, &opts, cx)).unwrap();
    let left: Vec<_> = w.omitted.iter().map(|(_, o)| o.clone()).collect();
    assert_eq!(
        left,
        [
            Omitted::Pmi {
                record: Record::Tolerance(1),
                cause: PmiCause::NotALength { value: -1.0 }
            },
            Omitted::Pmi {
                record: Record::Note(0),
                cause: PmiCause::RecordLeftOut
            }
        ]
    );
    let got = read_pmi(&w.into_parts().0.exchange).parts.remove(0).pmi;
    assert_eq!(got.tolerances.len(), pmi.tolerances.len() - 1);
    assert_eq!(got.notes, [Note::new("second", NoteOn::Record(on(1)))]);
}

/// `text` with the entities `more`.
fn with(text: &str, more: &str) -> String {
    let at = text.rfind("ENDSEC;").unwrap();
    format!("{}{more}{}", &text[..at], &text[at..])
}

/// A plain file of `every_kind`'s bodies, with its part's shape, the representation of its first
/// body and two faces of that.
fn plain() -> (String, u64, u64, [u64; 2]) {
    let (bodies, _) = every_kind();
    let text = export(&bodies, Pmi::default()).unwrap().into_parts().0.text;
    let ex = parse(&text).unwrap().exchange;
    let pds = named(&ex, "PRODUCT_DEFINITION_SHAPE")[0].0;
    let rep = named(&ex, "ADVANCED_BREP_SHAPE_REPRESENTATION")[0].0;
    let faces = named(&ex, "ADVANCED_FACE");
    (text, pds, rep, [faces[0].0, faces[1].0])
}

/// The `GENERAL_PROPERTY` that some systems give a note beside its property is no attribute the
/// import left behind. One of another name on a note's property is listed by the attribute reader,
/// and one of that name on another property is an attribute it returns, so neither is lost and
/// neither is unused; one that no property refers to is.
#[test]
fn a_notes_general_property_is_no_unused_attribute() {
    let (text, pds, ..) = plain();
    // How many are unused, and those the attribute reader returns and lists.
    let found = |name: &str, property: &str, joined: bool| {
        let join = "#90002=GENERAL_PROPERTY_ASSOCIATION('',$,#90001,#90003);\n";
        let join = if joined { join } else { "" };
        let more = format!(
            "#90001=GENERAL_PROPERTY('','{name}',$);\n{join}\
             #90003=PROPERTY_DEFINITION('{property}',$,#{pds});\n\
             #90004=PROPERTY_DEFINITION_REPRESENTATION(#90003,#90005);\n\
             #90005=REPRESENTATION('',(#90006),$);\n\
             #90006=DESCRIPTIVE_REPRESENTATION_ITEM('','x');\n"
        );
        let ex = parse(&with(&text, &more)).unwrap().exchange;
        let report = read(&ex, &ReadOptions::default()).unwrap().report;
        let of = |w: &ImportWarning| matches!(w, ImportWarning::Unused { .. });
        let unused = report.warnings.iter().filter(|w| of(w)).count();
        let read = scx_step::attributes::read(&ex, &scx_step::attributes::Limits::default());
        (unused, read.attributes.len(), read.left_out.len())
    };
    assert_eq!(found("semantic text", "semantic text", true), (0, 0, 1));
    assert_eq!(found("Finish", "semantic text", true), (0, 0, 1));
    assert_eq!(found("semantic text", "Finish", true), (0, 1, 0));
    assert_eq!(found("Finish", "semantic text", false).0, 1);
}

/// A note on a feature of which one component names nothing is skipped: on the rest it would be
/// on less than the file says, and on the part on more. One on a feature that names nothing at
/// all is the part's, and one on a datum that is no record is on nothing.
#[test]
fn a_note_on_a_feature_with_an_empty_component_is_skipped() {
    let (text, pds, rep, [face, _]) = plain();
    let more = format!(
        "#90001=SHAPE_ASPECT('',$,#{pds},.T.);\n\
         #90002=GEOMETRIC_ITEM_SPECIFIC_USAGE('',$,#90001,#{rep},#{face});\n\
         #90003=SHAPE_ASPECT('',$,#{pds},.T.);\n\
         #90004=COMPOSITE_GROUP_SHAPE_ASPECT('','multiple elements',#{pds},.T.);\n\
         #90005=SHAPE_ASPECT_RELATIONSHIP('',$,#90004,#90001);\n\
         #90006=SHAPE_ASPECT_RELATIONSHIP('',$,#90004,#90003);\n\
         #90007=COMPOSITE_GROUP_SHAPE_ASPECT('','multiple elements',#{pds},.T.);\n\
         #90008=SHAPE_ASPECT_RELATIONSHIP('',$,#90007,#90003);\n\
         #90009=DATUM('',$,#{pds},.F.,'A');\n\
         #90010=REPRESENTATION('',(#90011),$);\n\
         #90011=DESCRIPTIVE_REPRESENTATION_ITEM('','DEBURR');\n"
    );
    let on = |aspect: u64| {
        let note = format!(
            "#90020=PROPERTY_DEFINITION('semantic text',$,#{aspect});\n\
             #90021=PROPERTY_DEFINITION_REPRESENTATION(#90020,#90010);\n"
        );
        let text = with(&text, &(more.clone() + &note));
        let mut got = read_pmi(&parse(&text).unwrap().exchange);
        let notes = got.parts.pop().map_or(vec![], |p| p.pmi.notes);
        let why: Vec<Skip> = got.skipped.into_iter().map(|s| s.why).collect();
        (notes, why)
    };
    let note = |on| (vec![Note::new("DEBURR", on)], vec![]);
    assert_eq!(on(90001), note(NoteOn::Items(vec![FileItem::Face(face)])));
    assert_eq!(on(90004), (vec![], vec![Skip::NoItems]));
    assert_eq!(on(90003), note(NoteOn::Part));
    assert_eq!(on(90007), note(NoteOn::Part));
    assert_eq!(on(90009), (vec![], vec![Skip::NotePlace { entity: 90009 }]));
}

/// Notes on many features that share one long list of items are within what may be read before
/// a list is gathered, also those that are skipped for having no text.
#[test]
fn notes_on_features_that_share_their_items_do_not_multiply_them() {
    const LONG: usize = 2000;
    let (text, pds, rep, [face, _]) = plain();
    let list = vec![format!("#{face}"); LONG].join(",");
    let mut more = format!(
        "#90001=SHAPE_ASPECT('',$,#{pds},.T.);\n\
         #90002=ITEM_IDENTIFIED_REPRESENTATION_USAGE('',$,#90001,#{rep},SET_REPRESENTATION_ITEM(({list})));\n\
         #90003=REPRESENTATION('',(#90004),$);\n\
         #90004=DESCRIPTIVE_REPRESENTATION_ITEM('','x');\n"
    );
    for k in 0..500 {
        let id = 91_000 + 4 * k;
        more += &format!(
            "#{id}=COMPOSITE_GROUP_SHAPE_ASPECT('','multiple elements',#{pds},.T.);\n\
             #{}=SHAPE_ASPECT_RELATIONSHIP('',$,#{id},#90001);\n\
             #{}=PROPERTY_DEFINITION('semantic text',$,#{id});\n",
            id + 1,
            id + 2
        );
        // Every second one has no text.
        if k % 2 == 0 {
            more += &format!(
                "#{}=PROPERTY_DEFINITION_REPRESENTATION(#{},#90003);\n",
                id + 3,
                id + 2
            );
        }
    }
    let got = read_pmi(&parse(&with(&text, &more)).unwrap().exchange);
    let read = got.parts[0].pmi.notes.len();
    let none = got.skipped.iter().filter(|s| s.why == Skip::NoText).count();
    let past = got.skipped.iter().filter(|s| s.why == Skip::TooManyNotes);
    // 65536 looks in all, 2000 and a few for each.
    assert!((1..=33).contains(&(read + none)), "{read} {none}");
    assert_eq!(read + none + past.count(), 500);
}

/// A note counts where the reader finds it: one on a `DATUM` is on the datum's record. One that
/// is skipped is accounted for in its part's figures, in all and by its place, whatever it is on.
#[test]
fn a_note_counts_where_it_is_read_and_a_skipped_one_accounts_for_itself() {
    let (bodies, mut pmi) = every_kind();
    let face = on(0, Item::Face(bodies[0].faces().next().unwrap().id()));
    let pattern = |d: &scx_step::pmi::Dimension<On>| {
        matches!(d.measured, scx_step::pmi::Measured::Pattern { .. })
    };
    let size = pmi.dimensions.iter().position(pattern).unwrap();
    pmi.notes = vec![
        Note::new("on the datum", NoteOn::Record(Record::Datum(0))),
        Note::new("on a size", NoteOn::Record(Record::Dimension(size))),
        Note::new("on a tolerance", NoteOn::Record(Record::Tolerance(0))),
        Note::new("on a face", NoteOn::Items(vec![face])),
        Note::new("on the part", NoteOn::Part),
    ];
    let part = Part {
        name: "Part",
        bodies: bodies.iter().map(|b| Body::new("Body", b)).collect(),
        pmi: pmi.clone(),
        ..Part::default()
    };
    let w = run(|cx| write(&[part], 0, &WriteOptions::default(), cx)).unwrap();
    let text = w.into_parts().0.text;
    let ex = parse(&text).unwrap().exchange;
    let feature = named(&ex, "DATUM_FEATURE")[0].0;
    let datum = named(&ex, "DATUM")[0].0;
    let (pd, pds) = (
        named(&ex, "PRODUCT_DEFINITION")[0].0,
        named(&ex, "PRODUCT_DEFINITION_SHAPE")[0].0,
    );
    let property = |on: u64| format!("PROPERTY_DEFINITION('semantic text','',#{on})");
    // The one on the datum's feature is put on its `DATUM`, the one on the part on its definition.
    let moved = text
        .replace(&property(feature), &property(datum))
        .replace(&property(pds), &property(pd));
    assert_ne!(moved, text);
    let ex = parse(&moved).unwrap().exchange;
    let got = read_pmi(&ex);
    assert_eq!(
        got.parts[0].pmi.notes[0].on,
        NoteOn::Record(Record::Datum(0))
    );
    assert_eq!(counts::check(&ex, &got).mismatches, []);

    let on_pmi = Count::NotesOnPmi;
    for (note, place) in pmi.notes.iter().zip([
        on_pmi,
        on_pmi,
        on_pmi,
        Count::NotesOnGeometry,
        Count::NotesOnPart,
    ]) {
        for file in [&text, &moved] {
            let lost = file.replace(&format!("'','{}'", note.text()), "'',''");
            assert_ne!(&lost, file);
            let ex = parse(&lost).unwrap().exchange;
            let found = counts::check(&ex, &read_pmi(&ex)).mismatches;
            let kinds: Vec<Count> = found.iter().map(|m| m.count).collect();
            assert_eq!(kinds, [Count::Notes, place], "{}", note.text());
            assert!(found.iter().all(|m| m.skipped == 1 && m.accounted()));
        }
    }
}

/// The long name of a complex text item, in its `REPRESENTATION_ITEM`, is among what the file
/// holds, so the note is read. A `\r` is part of a line break only before its `\n`.
#[test]
fn a_complex_items_name_and_a_lone_carriage_return_are_the_notes() {
    let (text, pds, ..) = plain();
    let read = |item: &str| {
        let more = format!(
            "#90001=PROPERTY_DEFINITION('semantic text',$,#{pds});\n\
             #90002=PROPERTY_DEFINITION_REPRESENTATION(#90001,#90003);\n\
             #90003=REPRESENTATION('',(#90004),$);\n#90004={item};\n"
        );
        let mut got = read_pmi(&parse(&with(&text, &more)).unwrap().exchange);
        assert_eq!(got.skipped, vec![]);
        got.parts.remove(0).pmi.notes.remove(0).lines
    };
    let long = "n".repeat(100_000);
    let lines = read(&format!(
        "(DESCRIPTIVE_REPRESENTATION_ITEM('x') REPRESENTATION_ITEM('{long}'))"
    ));
    assert_eq!((lines.len(), lines[0].name.len()), (1, 100_000));
    let texts = |form: &str| -> Vec<String> {
        let lines = read(&format!("DESCRIPTIVE_REPRESENTATION_ITEM('','{form}')"));
        lines.into_iter().map(|l| l.text).collect()
    };
    assert_eq!(texts(r"A\X\0D"), ["A\r"]);
    assert_eq!(texts(r"A\X\0D\X\0AB\X\0D"), ["A", "B\r"]);
    assert_eq!(texts(r"A\X\0DB\X\0AC"), ["A\rB", "C"]);
}

/// A part's shape written as a complex instance is the part, for a note on it and for one on its
/// definition.
#[test]
fn a_note_on_a_part_whose_shape_is_a_complex_instance_is_the_parts() {
    let (text, pds, _, _) = plain();
    let ex = parse(&text).unwrap().exchange;
    let pd = named(&ex, "PRODUCT_DEFINITION")[0].0;
    let at = text
        .find(&format!("#{pds}=PRODUCT_DEFINITION_SHAPE("))
        .unwrap();
    let end = at + text[at..].find(';').unwrap();
    let complex = format!("#{pds}=(PRODUCT_DEFINITION_SHAPE() PROPERTY_DEFINITION('','',#{pd}))");
    let text = format!("{}{complex}{}", &text[..at], &text[end..]);
    let more = [(90_000, pds), (90_010, pd)].map(|(id, on)| {
        format!(
            "#{id}=PROPERTY_DEFINITION('semantic text',$,#{on});\n\
             #{}=PROPERTY_DEFINITION_REPRESENTATION(#{id},#{});\n\
             #{}=REPRESENTATION('',(#{}),$);\n\
             #{}=DESCRIPTIVE_REPRESENTATION_ITEM('','of #{on}');\n",
            id + 1,
            id + 2,
            id + 2,
            id + 3,
            id + 3
        )
    });
    let got = read_pmi(&parse(&with(&text, &more.concat())).unwrap().exchange);
    assert_eq!(got.skipped, vec![]);
    let [part] = &got.parts[..] else {
        panic!("{got:?}")
    };
    assert_eq!(part.shape, pds);
    let notes = [pds, pd].map(|on| Note::new(&format!("of #{on}"), NoteOn::Part));
    assert_eq!(part.pmi.notes, notes);
}

/// The relationships of a feature that many notes share count as often as they are gone through,
/// also those to a `DATUM` without geometry, which give nothing.
#[test]
fn notes_on_features_that_share_their_relationships_do_not_multiply_them() {
    const LONG: usize = 2000;
    let (text, pds, _, _) = plain();
    for shared in ["DATUM_FEATURE", "COMPOSITE_SHAPE_ASPECT"] {
        let mut more = format!(
            "#90001={shared}('',$,#{pds},.T.);\n\
             #90002=DATUM('',$,#{pds},.F.,'A');\n\
             #90003=REPRESENTATION('',(#90004),$);\n\
             #90004=DESCRIPTIVE_REPRESENTATION_ITEM('','x');\n"
        );
        for k in 0..LONG {
            more += &format!(
                "#{}=SHAPE_ASPECT_RELATIONSHIP('',$,#90001,#90002);\n",
                100_000 + k
            );
        }
        for k in 0..500 {
            let id = 91_000 + 4 * k;
            more += &format!(
                "#{id}=COMPOSITE_GROUP_SHAPE_ASPECT('','multiple elements',#{pds},.T.);\n\
                 #{}=SHAPE_ASPECT_RELATIONSHIP('',$,#{id},#90001);\n\
                 #{}=PROPERTY_DEFINITION('semantic text',$,#{id});\n\
                 #{}=PROPERTY_DEFINITION_REPRESENTATION(#{},#90003);\n",
                id + 1,
                id + 2,
                id + 3,
                id + 2
            );
        }
        let got = read_pmi(&parse(&with(&text, &more)).unwrap().exchange);
        let read = got.parts[0].pmi.notes.len();
        let past = got.skipped.iter().filter(|s| s.why == Skip::TooManyNotes);
        // 65536 looks in all, 2000 and a few for each.
        assert!((1..=33).contains(&read), "{shared} {read}");
        assert_eq!(read + past.count(), 500, "{shared}");
    }
}

/// A feature may be nested as deep as a file likes: its items are read without recursion.
#[test]
fn a_note_on_a_deeply_nested_feature_is_read() {
    const DEEP: usize = 50_000;
    let (text, pds, rep, [face, _]) = plain();
    let mut more = String::from(
        "#90001=PROPERTY_DEFINITION('semantic text',$,#100000);\n\
         #90002=PROPERTY_DEFINITION_REPRESENTATION(#90001,#90003);\n\
         #90003=REPRESENTATION('',(#90004),$);\n\
         #90004=DESCRIPTIVE_REPRESENTATION_ITEM('','x');\n",
    );
    for k in 0..DEEP {
        let id = 100_000 + 2 * k;
        more += &format!(
            "#{id}=COMPOSITE_GROUP_SHAPE_ASPECT('','multiple elements',#{pds},.T.);\n\
             #{}=SHAPE_ASPECT_RELATIONSHIP('',$,#{id},#{});\n",
            id + 1,
            id + 2
        );
    }
    let last = 100_000 + 2 * DEEP;
    more += &format!(
        "#{last}=SHAPE_ASPECT('',$,#{pds},.T.);\n\
         #{}=GEOMETRIC_ITEM_SPECIFIC_USAGE('',$,#{last},#{rep},#{face});\n",
        last + 1
    );
    let got = read_pmi(&parse(&with(&text, &more)).unwrap().exchange);
    assert_eq!(got.skipped, vec![]);
    let on = NoteOn::Items(vec![FileItem::Face(face)]);
    assert_eq!(got.parts[0].pmi.notes, [Note::new("x", on)]);
}

/// A feature whose components, items or a note's text the file refers to but does not have, or
/// leaves out where one has to be, is not all there: the note is skipped, and not on the rest or
/// on the whole part.
#[test]
fn a_note_that_refers_to_what_the_file_lacks_is_skipped() {
    let (text, pds, rep, [face, other]) = plain();
    let good = format!(
        "#90001=PROPERTY_DEFINITION('semantic text',$,#90010);\n\
         #90002=PROPERTY_DEFINITION_REPRESENTATION(#90001,#90003);\n\
         #90003=REPRESENTATION('',(#90004),$);\n\
         #90004=DESCRIPTIVE_REPRESENTATION_ITEM('','x');\n\
         #90011=SHAPE_ASPECT('',$,#{pds},.T.);\n\
         #90012=GEOMETRIC_ITEM_SPECIFIC_USAGE('',$,#90011,#{rep},#{face});\n"
    );
    let group =
        format!("#90010=COMPOSITE_GROUP_SHAPE_ASPECT('','multiple elements',#{pds},.T.);\n");
    let feature = format!("#90010=DATUM_FEATURE('',$,#{pds},.T.);\n");
    let part = "#90013=SHAPE_ASPECT_RELATIONSHIP('',$,#90010,#90011);\n";
    let usage = |items: &str| {
        format!(
            "#90010=SHAPE_ASPECT('',$,#{pds},.T.);\n\
             #90014=ITEM_IDENTIFIED_REPRESENTATION_USAGE('',$,#90010,#{rep},{items});\n"
        )
    };
    let broken = |to: &str| format!("#90015=SHAPE_ASPECT_RELATIONSHIP('',$,#90010,{to});\n");
    let set = |items: &str| usage(&format!("SET_REPRESENTATION_ITEM(({items}))"));
    let cases = [
        group.clone() + &broken("#99999"),
        group.clone() + &broken("$"),
        group.clone() + part + &broken("#99999"),
        group.clone() + part + &broken("$"),
        feature + &broken("#99999"),
        set(&format!("#{face},#99999")),
        set(&format!("#{face},$")),
        usage("$"),
        group.clone() + part + "#90016=PROPERTY_DEFINITION_REPRESENTATION(#90001,$);\n",
        group.clone() + part + "#90016=PROPERTY_DEFINITION_REPRESENTATION(#90001,#99999);\n",
    ];
    for case in cases {
        let got = read_pmi(
            &parse(&with(&text, &(good.clone() + &case)))
                .unwrap()
                .exchange,
        );
        let notes: usize = got.parts.iter().map(|p| p.pmi.notes.len()).sum();
        assert_eq!(notes, 0, "{case}");
        let skipped: Vec<_> = got.skipped.iter().map(|s| (s.entity, &s.why)).collect();
        assert!(
            skipped.contains(&(90_001, &Skip::Broken)),
            "{case} {skipped:?}"
        );
    }
    for case in [group + part, set(&format!("#{face},#{other}"))] {
        let got = read_pmi(
            &parse(&with(&text, &(good.clone() + &case)))
                .unwrap()
                .exchange,
        );
        assert_eq!(got.skipped, vec![], "{case}");
        assert_eq!(got.parts[0].pmi.notes.len(), 1);
    }
}

/// Every record on a feature of several aspects is skipped where the file lacks one of them: a
/// tolerance, a dimension or a pattern on the others alone would be another requirement.
#[test]
fn a_record_on_a_feature_that_lacks_a_component_is_skipped() {
    let (bodies, pmi) = every_kind();
    let text = export(&bodies, pmi).unwrap().into_parts().0.text;
    let ex = parse(&text).unwrap().exchange;
    let whole = read_pmi(&ex);
    assert_eq!(whole.skipped, vec![]);
    let related: std::collections::BTreeSet<u64> = named(&ex, "SHAPE_ASPECT_RELATIONSHIP")
        .iter()
        .filter_map(|(_, e)| e.params()[2].as_ref_id())
        .collect();
    let groups: Vec<u64> = ["COMPOSITE_SHAPE_ASPECT", "COMPOSITE_GROUP_SHAPE_ASPECT"]
        .iter()
        .flat_map(|n| named(&ex, n))
        .map(|(id, _)| id)
        .filter(|id| related.contains(id))
        .collect();
    assert!(!groups.is_empty());
    let more: String = (90_000..)
        .zip(&groups)
        .map(|(id, g)| format!("#{id}=SHAPE_ASPECT_RELATIONSHIP('',$,#{g},#99999);\n"))
        .collect();
    let got = read_pmi(&parse(&with(&text, &more)).unwrap().exchange);
    let records = |p: &Pmi<FileItem>| p.dimensions.len() + p.tolerances.len() + p.datums.len();
    let broken = got.skipped.iter().filter(|s| s.why == Skip::Broken).count();
    assert!(broken >= groups.len(), "{:?}", got.skipped);
    assert!(records(&got.parts[0].pmi) < records(&whole.parts[0].pmi));
}

/// The items of a datum feature's `DATUM`s are more than 32 bits count, and past the limit on
/// every target.
#[test]
fn items_whose_number_is_past_32_bits_are_past_the_limit() {
    const LONG: usize = 1 << 16;
    let (text, pds, rep, [face, _]) = plain();
    let list = vec![format!("#{face}"); LONG].join(",");
    let mut more = format!(
        "#90001=PROPERTY_DEFINITION('semantic text',$,#90005);\n\
         #90002=PROPERTY_DEFINITION_REPRESENTATION(#90001,#90003);\n\
         #90003=REPRESENTATION('',(#90004),$);\n\
         #90004=DESCRIPTIVE_REPRESENTATION_ITEM('','x');\n\
         #90005=COMPOSITE_GROUP_SHAPE_ASPECT('','multiple elements',#{pds},.T.);\n\
         #90006=SHAPE_ASPECT_RELATIONSHIP('',$,#90005,#90007);\n\
         #90007=DATUM_FEATURE('',$,#{pds},.T.);\n\
         #90008=DATUM('',$,#{pds},.F.,'');\n\
         #90009=ITEM_IDENTIFIED_REPRESENTATION_USAGE('',$,#90008,#{rep},SET_REPRESENTATION_ITEM(({list})));\n"
    );
    for id in 100_000..=100_000 + LONG {
        more += &format!("#{id}=SHAPE_ASPECT_RELATIONSHIP('',$,#90007,#90008);\n");
    }
    let got = read_pmi(&parse(&with(&text, &more)).unwrap().exchange);
    let why = got.skipped.iter().find(|s| s.entity == 90_001).unwrap();
    assert_eq!(why.why, Skip::TooManyNotes);
}

/// A note of the text `x`, property #90001, on `on`.
fn note_on(on: u64) -> String {
    format!(
        "#90001=PROPERTY_DEFINITION('semantic text',$,#{on});\n\
         #90002=PROPERTY_DEFINITION_REPRESENTATION(#90001,#90003);\n\
         #90003=REPRESENTATION('',(#90004),$);\n\
         #90004=DESCRIPTIVE_REPRESENTATION_ITEM('','x');\n"
    )
}

/// Another property of the part, and an aspect of an occurrence of it, are nothing of the part a
/// note may be on: it is skipped, and not on the whole part or a part of its own.
#[test]
fn a_note_on_a_property_or_on_an_occurrences_aspect_is_skipped() {
    let (text, pds, rep, [face, _]) = plain();
    let occurrence = "#90011=PRODUCT_DEFINITION_SHAPE('','',#90012);\n\
         #90012=NEXT_ASSEMBLY_USAGE_OCCURRENCE('1','','',$,$,$);\n";
    for on in [
        format!("#90010=PROPERTY_DEFINITION('semantic text',$,#{pds});\n"),
        format!("#90010=PROPERTY_DEFINITION('',$,#{pds});\n"),
        format!("#90010=SHAPE_ASPECT('',$,#90011,.T.);\n{occurrence}"),
        format!(
            "#90010=SHAPE_ASPECT('',$,#90011,.T.);\n{occurrence}\
             #90013=GEOMETRIC_ITEM_SPECIFIC_USAGE('',$,#90010,#{rep},#{face});\n"
        ),
    ] {
        let got = read_pmi(
            &parse(&with(&text, &(note_on(90_010) + &on)))
                .unwrap()
                .exchange,
        );
        assert!(got.parts.iter().all(|p| p.pmi.notes.is_empty()), "{on}");
        let why = got.skipped.iter().find(|s| s.entity == 90_001);
        let place = Skip::NotePlace { entity: 90_010 };
        assert_eq!(why.map(|s| &s.why), Some(&place), "{on}");
    }
    // An aspect of the part without items is the part, whatever its last attribute.
    for end in [".T.", ".U.", "$"] {
        let on = format!("#90010=SHAPE_ASPECT('',$,#{pds},{end});\n");
        let got = read_pmi(
            &parse(&with(&text, &(note_on(90_010) + &on)))
                .unwrap()
                .exchange,
        );
        assert_eq!(got.parts[0].pmi.notes, [Note::new("x", NoteOn::Part)]);
    }
}

/// A note on an aspect without items is read on the part, and counts as one there, also where it
/// has no text and is skipped. One on an aspect made for it, described `NOTE`, is on PMI.
#[test]
fn a_note_on_an_empty_aspect_counts_as_one_on_the_part() {
    let (text, pds, ..) = plain();
    for (word, on_part) in [("$", 1), ("'NOTE'", 0)] {
        for says in ["x", ""] {
            let stated = format!(
                "#90010=SHAPE_ASPECT('',{word},#{pds},.T.);\n\
                 #90020=PROPERTY_DEFINITION('pmi validation property','',#{pds});\n\
                 #90021=PROPERTY_DEFINITION_REPRESENTATION(#90020,#90022);\n\
                 #90022=REPRESENTATION('',(#90023,#90024,#90025),$);\n\
                 #90023=INTEGER_REPRESENTATION_ITEM('number of semantic text notes on part',{on_part});\n\
                 #90024=INTEGER_REPRESENTATION_ITEM('number of semantic text notes on geometry',0);\n\
                 #90025=INTEGER_REPRESENTATION_ITEM('number of semantic text notes on PMI',{});\n",
                1 - on_part
            );
            let note = note_on(90_010).replace("'x'", &format!("'{says}'"));
            let ex = parse(&with(&text, &(note + &stated))).unwrap().exchange;
            let got = read_pmi(&ex);
            assert_eq!(got.skipped.len(), usize::from(says.is_empty()));
            let off = counts::check(&ex, &got).mismatches;
            assert!(off.iter().all(counts::Mismatch::accounted), "{off:?}");
            assert_eq!(off.len(), got.skipped.len(), "{word} {off:?}");
        }
    }
}

/// A tolerance on a feature of which one component has no items is skipped, whichever comes
/// first and whatever kind the empty one is.
#[test]
fn a_tolerance_on_a_feature_with_an_empty_component_is_skipped() {
    let (text, pds, rep, [face, _]) = plain();
    let ex = parse(&text).unwrap().exchange;
    let mut units = ex.instances().filter(|(_, e)| e.has("LENGTH_UNIT"));
    let unit = units.next().unwrap().0;
    let own = format!(
        "#90001=FLATNESS_TOLERANCE('','',#90002,#90010);\n\
         #90002=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(0.1),#{unit});\n\
         #90010=COMPOSITE_GROUP_SHAPE_ASPECT('','multiple elements',#{pds},.T.);\n\
         #90011=SHAPE_ASPECT('',$,#{pds},.T.);\n\
         #90012=GEOMETRIC_ITEM_SPECIFIC_USAGE('',$,#90011,#{rep},#{face});\n"
    );
    let empty = [
        format!("#90013=DATUM_FEATURE('',$,#{pds},.T.);\n"),
        format!("#90013=SHAPE_ASPECT('',$,#{pds},.T.);\n"),
        format!(
            "#90013=SHAPE_ASPECT('',$,#{pds},.T.);\n\
             #90014=ITEM_IDENTIFIED_REPRESENTATION_USAGE('',$,#90013,#{rep},SET_REPRESENTATION_ITEM(()));\n"
        ),
    ];
    let relate = |a: u64, b: u64| {
        format!(
            "#90020=SHAPE_ASPECT_RELATIONSHIP('',$,#90010,#{a});\n\
             #90021=SHAPE_ASPECT_RELATIONSHIP('',$,#90010,#{b});\n"
        )
    };
    let read = |more: String| read_pmi(&parse(&with(&text, &more)).unwrap().exchange);
    let whole = read(own.clone() + &relate(90_011, 90_011));
    assert_eq!(whole.parts[0].pmi.tolerances.len(), 1, "{whole:?}");
    for empty in empty {
        for (a, b) in [(90_011, 90_013), (90_013, 90_011)] {
            let got = read(format!("{own}{empty}{}", relate(a, b)));
            let why = got.skipped.iter().find(|s| s.entity == 90_001);
            assert_eq!(why.map(|s| &s.why), Some(&Skip::NoItems), "{empty} {a}");
        }
    }
}

/// A feature of very many different items is read in their order, each once. No verdict here is on
/// time: holding each item against all before it takes most of a minute, a set takes none of it.
#[test]
fn a_note_on_very_many_items_is_read_in_their_order() {
    const MANY: u64 = 400_000;
    let (text, pds, rep, _) = plain();
    let ids: Vec<u64> = (0..MANY).map(|k| 1_000_000 + (k * 7) % MANY).collect();
    let list: Vec<String> = ids.iter().map(|id| format!("#{id}")).collect();
    let mut more = note_on(90_010)
        + &format!(
            "#90010=SHAPE_ASPECT('',$,#{pds},.T.);\n\
             #90011=ITEM_IDENTIFIED_REPRESENTATION_USAGE('',$,#90010,#{rep},SET_REPRESENTATION_ITEM(({})));\n",
            list.join(",")
        );
    for id in 1_000_000..1_000_000 + MANY {
        more += &format!("#{id}=VERTEX_POINT('',#1);\n");
    }
    let ex = parse(&with(&text, &more)).unwrap().exchange;
    let got = read_pmi(&ex);
    let items = ids.into_iter().map(FileItem::Vertex).collect();
    assert_eq!(
        got.parts[0].pmi.notes,
        [Note::new("x", NoteOn::Items(items))]
    );
}

/// Notes on datum targets and on a datum that has targets read back on the same records.
#[test]
fn notes_on_datum_targets_read_back() {
    let (b, mut pmi) = plate();
    let ons = [Record::Target(1), Record::Target(0), Record::Datum(1)].map(NoteOn::Record);
    pmi.notes = ons.map(|on| Note::new("SEE FIXTURE", on)).into();
    let w = export(std::slice::from_ref(&b), pmi.clone()).unwrap();
    assert_eq!(w.omitted, vec![]);
    let got = read_pmi(&parse(&w.clone().into_parts().0.text).unwrap().exchange);
    assert_eq!(got.skipped, vec![]);
    assert_eq!(got.parts[0].pmi, on_file(&w, &pmi));
    assert_eq!(got.parts[0].ids.notes.len(), pmi.notes.len());
}

/// A tolerance zone and a datum system are shape aspects without items and no feature: a note on
/// one is not a note of the whole part.
#[test]
fn a_note_on_a_zone_or_a_datum_system_is_skipped() {
    let (text, pds, _, _) = plain();
    for kind in [
        format!("TOLERANCE_ZONE('',$,#{pds},.F.,(),$)"),
        format!("DATUM_SYSTEM('',$,#{pds},.F.,())"),
    ] {
        let more = note_on(90_010) + &format!("#90010={kind};\n");
        let got = read_pmi(&parse(&with(&text, &more)).unwrap().exchange);
        assert_eq!(got.parts, vec![], "{kind}");
        let why: Vec<_> = got.skipped.iter().map(|s| (s.entity, &s.why)).collect();
        assert_eq!(why, [(90_001, &Skip::NotePlace { entity: 90_010 })]);
    }
}
