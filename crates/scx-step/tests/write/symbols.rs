// Written for solidcorex (docs/research/100-step-pmi.md). Apache-2.0.
//! Surface texture and weld symbols as text (CAx-IF PMI Unicode String Specification 1.0):
//! written as notes and read back into their zones, and read from the texts of a file's drawn
//! annotations.

use super::pmi::{every_kind, export, named, nist_dir, on, on_file};
use super::*;
use scx_step::pmi::symbol::{Designator, Extent, Lay, Process, SurfaceTexture, Weld, Zone};
use scx_step::pmi::symbols::{Drawings, Drawn, Kind, drawn};
use scx_step::pmi::{
    FileItem, Item, Note, NoteOn, On, Pmi, Record, Skip, Symbol, SymbolError, read as read_pmi,
};

fn roughness() -> Symbol {
    Symbol::Surface(SurfaceTexture {
        designator: Some(Designator {
            process: Process::RemovalRequired,
            extent: Extent::AllAround,
        }),
        zones: ["", "", "TURN", "0.8 / Ra 3.2\nPERP 2.5 / Wt 0.8"]
            .map(Zone::new)
            .to_vec(),
    })
}

fn fillet() -> Symbol {
    Symbol::Weld(Weld {
        stated: true,
        field: true,
        all_around: false,
        reversed: true,
        zones: ["", "a4 ◺", "", "ISO 5817-C"].map(Zone::new).to_vec(),
    })
}

/// A surface texture on a face, a weld on an edge and a general one on the part are written as
/// notes, and read back as the symbols they were.
#[test]
fn symbols_are_written_as_notes_and_read_back_into_their_zones() {
    let (bodies, _) = every_kind();
    let face = on(0, Item::Face(bodies[0].faces().next().unwrap().id()));
    let edge = on(0, Item::Edge(bodies[0].edges().next().unwrap().id()));
    let general = Symbol::Surface(SurfaceTexture::default());
    let note = |s: &Symbol, on: NoteOn<On>| Note::of_symbol(s, on).unwrap();
    let pmi = Pmi {
        notes: vec![
            note(&roughness(), NoteOn::Items(vec![face])),
            note(&fillet(), NoteOn::Items(vec![edge])),
            note(&general, NoteOn::Part),
            Note::new("SURFACES AS CAST", NoteOn::Part),
        ],
        ..Pmi::default()
    };
    let w = export(&bodies, pmi.clone()).unwrap();
    let text = w.clone().into_parts().0.text;
    let ex = parse(&text).unwrap().exchange;
    let got = read_pmi(&ex);
    assert_eq!(got.skipped, vec![]);
    assert_eq!(got.parts[0].pmi, on_file(&w, &pmi));
    let symbols: Vec<_> = got.parts[0].pmi.notes.iter().map(Note::symbol).collect();
    assert_eq!(
        symbols,
        [
            Some(Ok(roughness())),
            Some(Ok(fillet())),
            Some(Ok(general)),
            None
        ]
    );
    let Some(Ok(Symbol::Surface(s))) = &symbols[0] else {
        panic!()
    };
    assert_eq!(s.lay(), Some(Lay::Perpendicular));
    let Some(Ok(Symbol::Weld(w))) = &symbols[1] else {
        panic!()
    };
    assert_eq!(w.arrow_side().to_string(), "a4 ◺");
    // A backslash is doubled in the file (ISO 10303-21 §6.4.3.1).
    assert!(text.contains(r"'SRFMRRA\\w\\w\\wTURN\\w0.8 / Ra 3.2\\nPERP 2.5 / Wt 0.8'"));
    assert_eq!(drawn(&ex), Drawings::default());
}

/// A text that starts as a symbol and is none stays the note it is, with the cause.
#[test]
fn a_symbol_that_cannot_be_read_stays_a_note() {
    let note: Note<On> = Note::new(r"WLDNNN\w\w\w\u◯\n18°", NoteOn::Part);
    assert_eq!(note.symbol(), Some(Err(SymbolError::Unclosed)));
    assert_eq!(note.text(), r"WLDNNN\w\w\w\u◯\n18°");
    // Its lines in several items, as the practice recommends for a note.
    let lines: Note<On> = Note::new("SRF\\w1.6\n0.8\\w\\w\\w0.8", NoteOn::Part);
    let one: Note<On> = Note::new(r"SRF\w1.6\n0.8\w\w\w0.8", NoteOn::Part);
    assert_eq!(lines.symbol(), one.symbol());
    assert!(matches!(lines.symbol(), Some(Ok(_))));
}

/// Annotations with an `equivalent unicode string` of a symbol, as the recommended practice has
/// them: on the features they are linked to, but for one that draws a note, a text of another
/// kind and one linked to nothing.
#[test]
fn a_drawn_symbol_is_read_on_the_features_it_is_linked_to() {
    let (bodies, _) = every_kind();
    let text = export(&bodies, Pmi::default()).unwrap().into_parts().0.text;
    let ex = parse(&text).unwrap().exchange;
    let pds = named(&ex, "PRODUCT_DEFINITION_SHAPE")[0].0;
    let rep = named(&ex, "ADVANCED_BREP_SHAPE_REPRESENTATION")[0].0;
    let faces: Vec<u64> = named(&ex, "ADVANCED_FACE").iter().map(|f| f.0).collect();
    let (f0, f1) = (faces[0], faces[1]);
    // A callout with its text, linked to `to`.
    let callout = |id: u64, says: &str, to: &[u64]| {
        let mut out = format!(
            "#{id}=DRAUGHTING_CALLOUT('',());\n\
             #{}=(CHARACTERIZED_ITEM_WITHIN_REPRESENTATION(#{id},#90000) CHARACTERIZED_OBJECT('',''));\n\
             #{}=PROPERTY_DEFINITION('pmi validation property','',#{});\n\
             #{}=PROPERTY_DEFINITION_REPRESENTATION(#{},#{});\n\
             #{}=REPRESENTATION('',(#{}),$);\n\
             #{}=DESCRIPTIVE_REPRESENTATION_ITEM('equivalent unicode string','{says}');\n",
            id + 1,
            id + 2,
            id + 1,
            id + 3,
            id + 2,
            id + 4,
            id + 4,
            id + 5,
            id + 5
        );
        for (k, to) in (6..).zip(to) {
            out += &format!(
                "#{}=DRAUGHTING_MODEL_ITEM_ASSOCIATION('','',#{to},#90000,#{id});\n",
                id + k
            );
        }
        out
    };
    let more = format!(
        "#90000=DRAUGHTING_MODEL('',(),$);\n\
         #90001=SHAPE_ASPECT('',$,#{pds},.T.);\n\
         #90002=GEOMETRIC_ITEM_SPECIFIC_USAGE('',$,#90001,#{rep},#{f0});\n\
         #90003=SHAPE_ASPECT('',$,#{pds},.T.);\n\
         #90004=GEOMETRIC_ITEM_SPECIFIC_USAGE('',$,#90003,#{rep},#{f1});\n\
         #90005=PROPERTY_DEFINITION('semantic text',$,#90001);\n\
         #90006=PROPERTY_DEFINITION_REPRESENTATION(#90005,#90007);\n\
         #90007=REPRESENTATION('',(#90008),$);\n\
         #90008=DESCRIPTIVE_REPRESENTATION_ITEM('','SRF');\n"
    ) + &callout(90100, r"SRFMRR\\w\\w\\w\\wRa 1.6", &[90001, 90003, 99999])
        + &callout(90120, r"WLD\\w\\w\\w\\u5", &[pds])
        + &callout(90140, "SRF", &[90005])
        + &callout(90160, r"FCF\\w\\w0.1", &[90001])
        + &callout(90180, "SRFNMR", &[])
        // By the name of its geometry: a general tolerance, and a roughness in words.
        + &callout(90200, "TXT\\\\wISO 2768-mK", &[pds])
            .replace("CALLOUT('',())", "CALLOUT('',(#90300))")
        + &callout(90220, "TXT\\\\wRa 3.2 all over", &[pds])
            .replace("CALLOUT('',())", "CALLOUT('',(#90302))")
        + "#90300=TESSELLATED_ANNOTATION_OCCURRENCE('',(),#90301);\n\
           #90301=TESSELLATED_GEOMETRIC_SET('general tolerance',());\n\
           #90302=(ANNOTATION_OCCURRENCE() GEOMETRIC_REPRESENTATION_ITEM() REPRESENTATION_ITEM('') STYLED_ITEM((),#90303));\n\
           #90303=GEOMETRIC_CURVE_SET('Surface Roughness',());\n";
    let at = text.rfind("ENDSEC;").unwrap();
    let text = format!("{}{more}{}", &text[..at], &text[at..]);
    let ex = parse(&text).unwrap().exchange;
    let got = drawn(&ex);
    assert_eq!(got.skipped, vec![]);
    let got = got.symbols;
    let kinds: Vec<_> = got.iter().map(|d| (d.entity, d.kind)).collect();
    assert_eq!(
        kinds,
        [
            (90102, Kind::SurfaceRoughness),
            (90122, Kind::WeldSymbol),
            (90182, Kind::SurfaceRoughness),
            (90202, Kind::GeneralTolerance),
            (90222, Kind::SurfaceRoughness),
        ]
    );
    assert_eq!(got[4].note.text(), r"TXT\wRa 3.2 all over");
    assert_eq!(got[4].note.symbol(), None);
    let say = |d: &Drawn| (d.entity, d.shape, d.note.text(), d.note.on.clone());
    let both = vec![FileItem::Face(f0), FileItem::Face(f1)];
    assert_eq!(
        got[..3].iter().map(say).collect::<Vec<_>>(),
        [
            (
                90102,
                Some(pds),
                r"SRFMRR\w\w\w\wRa 1.6".to_owned(),
                NoteOn::Items(both)
            ),
            (90122, Some(pds), r"WLD\w\w\w\u5".to_owned(), NoteOn::Part),
            (90182, None, "SRFNMR".to_owned(), NoteOn::Part),
        ]
    );
    assert!(matches!(got[0].note.symbol(), Some(Ok(Symbol::Surface(_)))));
    assert_eq!(got[1].note.symbol(), Some(Err(SymbolError::Unclosed)));
    // The one that is a note is read as that, once.
    let notes = &read_pmi(&ex).parts[0].pmi.notes;
    assert_eq!(notes.len(), 1);
    assert!(matches!(notes[0].symbol(), Some(Ok(_))));
    assert!(!matches!(notes[0].on, NoteOn::Record(Record::Note(_))));
}

/// No NIST file draws or notes a surface texture or a weld, so none may be found there.
#[test]
fn the_nist_files_have_no_symbol() {
    let Some(dir) = nist_dir() else { return };
    let mut texts = 0;
    for file in std::fs::read_dir(dir).unwrap() {
        let path = file.unwrap().path();
        if !path.to_string_lossy().contains("ap242") {
            continue;
        }
        let bytes = std::fs::read(&path).unwrap();
        let ex = parse(&String::from_utf8_lossy(&bytes)).unwrap().exchange;
        assert_eq!(drawn(&ex), Drawings::default(), "{path:?}");
        for part in read_pmi(&ex).parts {
            texts += part.pmi.notes.len();
            assert!(part.pmi.notes.iter().all(|n| n.symbol().is_none()));
        }
    }
    assert_eq!(texts, 96);
}

/// A file with faces `f0` and `f1`, an aspect #90001 of the first, a group #90004 of that and of
/// an aspect without items, and `more`.
pub(super) fn file_with(more: &str) -> (Exchange, u64, [u64; 2]) {
    let (bodies, _) = every_kind();
    let text = export(&bodies, Pmi::default()).unwrap().into_parts().0.text;
    let ex = parse(&text).unwrap().exchange;
    let pds = named(&ex, "PRODUCT_DEFINITION_SHAPE")[0].0;
    let rep = named(&ex, "ADVANCED_BREP_SHAPE_REPRESENTATION")[0].0;
    let faces = named(&ex, "ADVANCED_FACE");
    let (f0, f1) = (faces[0].0, faces[1].0);
    let own = format!(
        "#90000=DRAUGHTING_MODEL('',(),$);\n\
         #90001=SHAPE_ASPECT('',$,#{pds},.T.);\n\
         #90002=GEOMETRIC_ITEM_SPECIFIC_USAGE('',$,#90001,#{rep},#{f0});\n\
         #90003=SHAPE_ASPECT('',$,#{pds},.T.);\n\
         #90004=COMPOSITE_GROUP_SHAPE_ASPECT('','multiple elements',#{pds},.T.);\n\
         #90005=SHAPE_ASPECT_RELATIONSHIP('',$,#90004,#90001);\n\
         #90006=SHAPE_ASPECT_RELATIONSHIP('',$,#90004,#90003);\n\
         #90010=REPRESENTATION('',(#90011),$);\n"
    );
    let at = text.rfind("ENDSEC;").unwrap();
    let more = more
        .replace("$PDS", &format!("#{pds}"))
        .replace("$REP", &format!("#{rep}"))
        .replace("$F0", &format!("#{f0}"))
        .replace("$F1", &format!("#{f1}"));
    let text = format!("{}{own}{more}{}", &text[..at], &text[at..]);
    (parse(&text).unwrap().exchange, pds, [f0, f1])
}

const SIMPLE: &str = "#90011=DESCRIPTIVE_REPRESENTATION_ITEM('equivalent unicode string','SRF');\n";

/// A text item and the link of an annotation written as complex instances have their attributes
/// in the records of `REPRESENTATION_ITEM` and of the usage the link is a kind of: the symbol is
/// read, on its feature and not on the whole part.
#[test]
fn a_drawn_symbol_in_complex_instances_is_read_on_its_feature() {
    let property = "#90020=DRAUGHTING_CALLOUT('',());\n\
         #90021=PROPERTY_DEFINITION('pmi validation property','',#90020);\n\
         #90022=PROPERTY_DEFINITION_REPRESENTATION(#90021,#90010);\n";
    let texts = [
        SIMPLE,
        "#90011=(DESCRIPTIVE_REPRESENTATION_ITEM('SRF') \
         REPRESENTATION_ITEM('equivalent unicode string'));\n",
    ];
    let links = [
        "#90030=DRAUGHTING_MODEL_ITEM_ASSOCIATION('','',#90001,#90000,#90020);\n",
        "#90030=(DRAUGHTING_MODEL_ITEM_ASSOCIATION() \
         ITEM_IDENTIFIED_REPRESENTATION_USAGE('','',#90001,#90000,#90020));\n",
        "#90030=(ANNOTATION_PLACEHOLDER_LINK() DRAUGHTING_MODEL_ITEM_ASSOCIATION() \
         DRAUGHTING_MODEL_ITEM_ASSOCIATION_WITH_PLACEHOLDER($) \
         ITEM_IDENTIFIED_REPRESENTATION_USAGE('','',#90001,#90000,#90020));\n",
    ];
    for text in texts {
        for link in links {
            let (ex, pds, [face, _]) = file_with(&format!("{property}{text}{link}"));
            let got = drawn(&ex);
            assert_eq!(got.skipped, vec![]);
            let [one] = &got.symbols[..] else {
                panic!("{text} {link} {got:?}")
            };
            assert_eq!((one.shape, one.note.text()), (Some(pds), "SRF".to_owned()));
            assert_eq!(one.note.on, NoteOn::Items(vec![FileItem::Face(face)]));
        }
    }
}

/// A symbol on a feature the file gives only in part, or one past what is read of the file, is
/// left out and named: on the whole part it would say something else.
#[test]
fn a_drawn_symbol_whose_feature_is_not_read_is_named() {
    let one = |id: u64, to: u64| {
        format!(
            "#{id}=DRAUGHTING_CALLOUT('',());\n\
             #{}=PROPERTY_DEFINITION('pmi validation property','',#{id});\n\
             #{}=PROPERTY_DEFINITION_REPRESENTATION(#{},#90010);\n\
             #{}=DRAUGHTING_MODEL_ITEM_ASSOCIATION('','',#{to},#90000,#{id});\n",
            id + 1,
            id + 2,
            id + 1,
            id + 3
        )
    };
    let (ex, ..) = file_with(&(SIMPLE.to_owned() + &one(91_000, 90_004)));
    let got = drawn(&ex);
    assert_eq!(got.symbols, vec![]);
    let skipped: Vec<_> = got.skipped.iter().map(|s| (s.entity, &s.why)).collect();
    assert_eq!(skipped, [(91_001, &Skip::NoItems)]);

    // 500 symbols, each on a group of its own over one list of 2000 items.
    let list = vec!["$F0"; 2000].join(",");
    let mut more = SIMPLE.to_owned()
        + &format!(
            "#90012=SHAPE_ASPECT('',$,$PDS,.T.);\n\
             #90013=ITEM_IDENTIFIED_REPRESENTATION_USAGE('',$,#90012,$REP,SET_REPRESENTATION_ITEM(({list})));\n"
        );
    for k in 0..500 {
        let id = 91_000 + 10 * k;
        more += &one(id, id + 5);
        more += &format!(
            "#{}=COMPOSITE_GROUP_SHAPE_ASPECT('','multiple elements',$PDS,.T.);\n\
             #{}=SHAPE_ASPECT_RELATIONSHIP('',$,#{},#90012);\n",
            id + 5,
            id + 6,
            id + 5
        );
    }
    let (ex, _, [face, _]) = file_with(&more);
    let got = drawn(&ex);
    assert!(
        (1..=33).contains(&got.symbols.len()),
        "{}",
        got.symbols.len()
    );
    let on = NoteOn::Items(vec![FileItem::Face(face)]);
    assert!(got.symbols.iter().all(|d| d.note.on == on));
    assert_eq!(got.symbols.len() + got.skipped.len(), 500);
    assert!(got.skipped.iter().all(|s| s.why == Skip::TooManyNotes));
}

/// A symbol linked to a feature whose geometry the file does not have is left out and named: not
/// on the whole part, nor on the other features alone. A link to nothing says nothing.
#[test]
fn a_drawn_symbol_on_a_feature_with_a_broken_reference_is_named() {
    let drawing = |to: &[u64]| {
        let mut more = SIMPLE.to_owned()
            + "#90020=DRAUGHTING_CALLOUT('',());\n\
               #90021=PROPERTY_DEFINITION('pmi validation property','',#90020);\n\
               #90022=PROPERTY_DEFINITION_REPRESENTATION(#90021,#90010);\n\
               #90030=SHAPE_ASPECT('',$,$PDS,.T.);\n\
               #90031=GEOMETRIC_ITEM_SPECIFIC_USAGE('',$,#90030,$REP,#99999);\n\
               #90032=SHAPE_ASPECT('',$,#99999,.T.);\n\
               #90033=DATUM_FEATURE('',$,$PDS,.T.);\n";
        for (k, to) in (90_040..).zip(to) {
            more +=
                &format!("#{k}=DRAUGHTING_MODEL_ITEM_ASSOCIATION('','',#{to},#90000,#90020);\n");
        }
        let (ex, _, [face, _]) = file_with(&more);
        (drawn(&ex), face)
    };
    for (feature, why) in [
        (90_030, Skip::Broken),
        (90_032, Skip::NotePlace { entity: 90_032 }),
        (90_033, Skip::NotePlace { entity: 90_033 }),
    ] {
        for to in [&[feature][..], &[90_001, feature], &[feature, 90_001]] {
            let (got, _) = drawing(to);
            assert_eq!(got.symbols, vec![], "{to:?}");
            let skipped: Vec<_> = got.skipped.iter().map(|s| (s.entity, &s.why)).collect();
            assert_eq!(skipped, [(90_021, &why)], "{to:?}");
        }
    }
    let (got, face) = drawing(&[99_999, 90_001]);
    assert_eq!(got.skipped, vec![]);
    assert_eq!(
        got.symbols[0].note.on,
        NoteOn::Items(vec![FileItem::Face(face)])
    );
}

/// Only the validation property of a drawn element gives a drawn symbol. A note whose text has
/// the same name is read as a note, once, and another property or element draws nothing.
#[test]
fn a_note_with_a_drawn_texts_name_is_no_drawn_symbol() {
    let (ex, ..) = file_with(
        "#90011=DESCRIPTIVE_REPRESENTATION_ITEM('equivalent unicode string','SRFAPA');\n\
         #90020=PROPERTY_DEFINITION('semantic text',$,$PDS);\n\
         #90021=PROPERTY_DEFINITION_REPRESENTATION(#90020,#90010);\n\
         #90022=DRAUGHTING_CALLOUT('',());\n\
         #90023=PROPERTY_DEFINITION('user defined attribute',$,#90022);\n\
         #90024=PROPERTY_DEFINITION_REPRESENTATION(#90023,#90010);\n\
         #90025=PROPERTY_DEFINITION('pmi validation property',$,#90001);\n\
         #90026=PROPERTY_DEFINITION_REPRESENTATION(#90025,#90010);\n",
    );
    let read = read_pmi(&ex);
    assert_eq!(read.parts[0].pmi.notes.len(), 1);
    assert!(read.parts[0].pmi.notes[0].symbol().is_some());
    assert_eq!(drawn(&ex), Drawings::default());
}

/// Texts or links that many properties share count as often as they are gone through, and a
/// property past what is read is named once, not for each of its texts.
#[test]
fn drawn_symbols_that_share_their_texts_or_links_do_not_multiply_them() {
    // `n` properties of one callout, each of the same representation of `texts` texts.
    let file = |n: u64, texts: usize, says: &str, links: u64| {
        let list = vec!["#90011"; texts].join(",");
        let mut more = format!(
            "#90011=DESCRIPTIVE_REPRESENTATION_ITEM('equivalent unicode string','{says}');\n\
             #90012=REPRESENTATION('',({list}),$);\n\
             #90020=DRAUGHTING_CALLOUT('',());\n"
        );
        for id in (0..n).map(|k| 200_000 + 2 * k) {
            more += &format!(
                "#{id}=PROPERTY_DEFINITION('pmi validation property','',#90020);\n\
                 #{}=PROPERTY_DEFINITION_REPRESENTATION(#{id},#90012);\n",
                id + 1
            );
        }
        for id in 100_000..100_000 + links {
            more +=
                &format!("#{id}=DRAUGHTING_MODEL_ITEM_ASSOCIATION('','',$PDS,#90000,#90020);\n");
        }
        drawn(&file_with(&more).0)
    };
    // 65536 looks in all. The texts of another kind are no symbols, but are looked at.
    for (got, n, most) in [
        (file(1000, 1000, "SRF", 0), 1000, 65_536),
        (file(1000, 1000, "FCF", 0), 1000, 0),
        (file(500, 1, "SRF", 2000), 500, 33),
    ] {
        assert!(got.symbols.len() <= most, "{}", got.symbols.len());
        assert!(got.skipped.iter().all(|s| s.why == Skip::TooManyNotes));
        let mut named: Vec<u64> = got.skipped.iter().map(|s| s.entity).collect();
        assert!((1..n).contains(&named.len()), "{}", named.len());
        named.dedup();
        assert_eq!(named.len(), got.skipped.len());
    }
}

/// A symbol linked to a part whose shape is a complex instance is on that part.
#[test]
fn a_drawn_symbol_on_a_complex_part_shape_is_on_the_part() {
    let (ex, ..) = file_with(
        &(SIMPLE.to_owned()
            + "#90020=DRAUGHTING_CALLOUT('',());\n\
               #90021=PROPERTY_DEFINITION('pmi validation property','',#90020);\n\
               #90022=PROPERTY_DEFINITION_REPRESENTATION(#90021,#90010);\n\
               #90023=DRAUGHTING_MODEL_ITEM_ASSOCIATION('','',#90030,#90000,#90020);\n\
               #90030=(PRODUCT_DEFINITION_SHAPE() PROPERTY_DEFINITION('','',#90031));\n\
               #90031=PRODUCT_DEFINITION('','',$,$);\n"),
    );
    let got = drawn(&ex);
    assert_eq!(got.skipped, vec![]);
    let [one] = &got.symbols[..] else {
        panic!("{got:?}")
    };
    assert_eq!((one.shape, &one.note.on), (Some(90_030), &NoteOn::Part));
}

/// `DRAUGHTING_CALLOUT` and its subtypes, each as a simple and as a complex instance: a symbol
/// whose kind only the name of its geometry says is read from all of them.
#[test]
fn a_drawn_symbol_is_read_from_every_kind_of_callout() {
    for kind in [
        "ANGULAR_DIMENSION",
        "CURVE_DIMENSION",
        "DATUM_FEATURE_CALLOUT",
        "DATUM_TARGET_CALLOUT",
        "DIAMETER_DIMENSION",
        "DIMENSION_CURVE_DIRECTED_CALLOUT",
        "DRAUGHTING_CALLOUT",
        "DRAUGHTING_ELEMENTS",
        "GEOMETRICAL_TOLERANCE_CALLOUT",
        "LEADER_DIRECTED_CALLOUT",
        "LEADER_DIRECTED_DIMENSION",
        "LINEAR_DIMENSION",
        "ORDINATE_DIMENSION",
        "PROJECTION_DIRECTED_CALLOUT",
        "RADIUS_DIMENSION",
        "STRUCTURED_DIMENSION_CALLOUT",
        "SURFACE_CONDITION_CALLOUT",
    ] {
        let simple = format!("{kind}('',(#90040))");
        let own = if kind == "DRAUGHTING_CALLOUT" {
            String::new()
        } else {
            format!("{kind}() ")
        };
        let complex = format!(
            "({own}DRAUGHTING_CALLOUT((#90040)) GEOMETRIC_REPRESENTATION_ITEM() \
             REPRESENTATION_ITEM(''))"
        );
        for callout in [simple, complex] {
            let (ex, ..) = file_with(&format!(
                "#90011=DESCRIPTIVE_REPRESENTATION_ITEM('equivalent unicode string','Ra 3.2 all over');\n\
                 #90020={callout};\n\
                 #90021=PROPERTY_DEFINITION('pmi validation property','',#90020);\n\
                 #90022=PROPERTY_DEFINITION_REPRESENTATION(#90021,#90010);\n\
                 #90040=ANNOTATION_OCCURRENCE('',(),#90041);\n\
                 #90041=GEOMETRIC_CURVE_SET('surface roughness',());\n"
            ));
            let got = drawn(&ex);
            assert_eq!(got.skipped, vec![], "{callout}");
            let kinds: Vec<_> = got.symbols.iter().map(|d| d.kind).collect();
            assert_eq!(kinds, [Kind::SurfaceRoughness], "{callout}");
        }
    }
}

/// A symbol whose drawing, text or feature's component the file refers to and does not have is
/// named, as is one whose link names a set of drawings read on its feature.
#[test]
fn a_drawn_symbol_that_refers_to_what_the_file_lacks_is_named() {
    let property = "#90021=PROPERTY_DEFINITION('pmi validation property','',#90020);\n\
                    #90022=PROPERTY_DEFINITION_REPRESENTATION(#90021,#90010);\n";
    let roughness = "#90020=DRAUGHTING_CALLOUT('',(#90040));\n\
                     #90040=ANNOTATION_OCCURRENCE('',(),#90041);\n\
                     #90041=GEOMETRIC_CURVE_SET('surface roughness',());\n";
    let callout = "#90020=DRAUGHTING_CALLOUT('',());\n";
    let link = "#90030=DRAUGHTING_MODEL_ITEM_ASSOCIATION('','',#90031,#90000,#90020);\n\
                #90031=COMPOSITE_GROUP_SHAPE_ASPECT('','multiple elements',$PDS,.T.);\n\
                #90032=SHAPE_ASPECT_RELATIONSHIP('',$,#90031,#90001);\n\
                #90033=SHAPE_ASPECT_RELATIONSHIP('',$,#90031,#99999);\n";
    for case in [
        // No callout, by itself and in a drawing.
        SIMPLE.to_owned(),
        SIMPLE.to_owned()
            + "#90020=CHARACTERIZED_ITEM_WITHIN_REPRESENTATION('','',#99999,#90000);\n",
        SIMPLE.to_owned() + "#90020=CHARACTERIZED_ITEM_WITHIN_REPRESENTATION('','',$,#90000);\n",
        // No text.
        roughness.to_owned(),
        // A feature that lacks a component.
        SIMPLE.to_owned() + callout + link,
    ] {
        let got = drawn(&file_with(&(property.to_owned() + &case)).0);
        assert_eq!(got.symbols, vec![], "{case}");
        let skipped: Vec<_> = got.skipped.iter().map(|s| (s.entity, &s.why)).collect();
        assert_eq!(skipped, [(90_021, &Skip::Broken)], "{case}");
    }
    let set = "#90030=DRAUGHTING_MODEL_ITEM_ASSOCIATION('','',#90001,#90000,\
               SET_REPRESENTATION_ITEM((#99998,#90020)));\n";
    let (ex, _, [face, _]) = file_with(&(property.to_owned() + SIMPLE + callout + set));
    let on = NoteOn::Items(vec![FileItem::Face(face)]);
    assert_eq!(drawn(&ex).symbols[0].note.on, on);
}

/// What a drawn symbol refers to and is not whole is told: a drawing that is not there, also
/// where a link names it; a text beside one that says it is a symbol; an aspect of no shape, and
/// an occurrence.
#[test]
fn a_drawn_symbol_that_is_not_whole_is_named() {
    let property = "#90021=PROPERTY_DEFINITION('pmi validation property','',#90020);\n\
                    #90022=PROPERTY_DEFINITION_REPRESENTATION(#90021,#90012);\n\
                    #90012=REPRESENTATION('',(#90011),$);\n";
    let callout = "#90020=DRAUGHTING_CALLOUT('',());\n";
    let link = |id: u64, to: u64| {
        format!("#{id}=DRAUGHTING_MODEL_ITEM_ASSOCIATION('','',#{to},#90000,#90020);\n")
    };
    let read = |more: String| drawn(&file_with(&(SIMPLE.to_owned() + &more)).0);
    let why = |got: &Drawings| {
        let one = |s: &scx_step::pmi::Skipped| (s.entity, s.why.clone());
        got.skipped.iter().map(one).collect::<Vec<_>>()
    };
    let broken = [(90_021, Skip::Broken)];
    // The drawing is not there, though a link names it.
    let got = read(property.to_owned() + &link(90_030, 90_001));
    assert_eq!((&got.symbols[..], &why(&got)[..]), (&[][..], &broken[..]));
    // A text after the one that says what it is.
    let lost = property.replace("(#90011)", "(#90011,#99999)");
    let got = read(lost + callout + &link(90_030, 90_001));
    assert_eq!((got.symbols.len(), &why(&got)[..]), (1, &broken[..]));
    // One of a text that is no symbol's says nothing.
    let other = property.replace("(#90011)", "(#90013,#99999)")
        + "#90013=DESCRIPTIVE_REPRESENTATION_ITEM('equivalent unicode string','FCF');\n";
    assert_eq!(read(other + callout), Drawings::default());
    // An aspect of no shape, or of an occurrence's, and that shape; by itself and beside another.
    let places = "#90040=SHAPE_ASPECT('',$,$,.T.);\n\
         #90041=SHAPE_ASPECT('',$,#90042,.T.);\n\
         #90042=PRODUCT_DEFINITION_SHAPE('','',#90043);\n\
         #90043=NEXT_ASSEMBLY_USAGE_OCCURRENCE('1','','',$,$,$);\n";
    for entity in [90_040, 90_041, 90_042] {
        for beside in [String::new(), link(90_031, 90_001)] {
            let got = read(format!(
                "{property}{callout}{places}{}{beside}",
                link(90_030, entity)
            ));
            assert_eq!(got.symbols, vec![], "{entity}");
            assert_eq!(why(&got), [(90_021, Skip::NotePlace { entity })]);
        }
    }
}

/// A long text that many properties share and that is no symbol's costs none of them what may be
/// read of the symbols beside it. No verdict here is on time: read again for each property, it
/// takes half a minute, and read once none of it.
#[test]
fn a_long_text_that_is_no_symbol_is_read_once() {
    let long = "x".repeat(2_000_000);
    let mut more = format!(
        "#90011=DESCRIPTIVE_REPRESENTATION_ITEM('equivalent unicode string','{long}');\n\
         #90013=DESCRIPTIVE_REPRESENTATION_ITEM('equivalent unicode string','SRF');\n\
         #90014=REPRESENTATION('',(#90011,#90013),$);\n\
         #90020=DRAUGHTING_CALLOUT('',());\n"
    );
    for id in (0..10_000).map(|k| 200_000 + 2 * k) {
        more += &format!(
            "#{id}=PROPERTY_DEFINITION('pmi validation property','',#90020);\n\
             #{}=PROPERTY_DEFINITION_REPRESENTATION(#{id},#90014);\n",
            id + 1
        );
    }
    let got = drawn(&file_with(&more).0);
    assert_eq!(got.skipped, vec![]);
    assert_eq!(got.symbols.len(), 10_000);
    assert!(got.symbols.iter().all(|d| d.note.text() == "SRF"));
}

/// A weld sign of plain letters is one only as all of its line: beside a group it is text.
#[test]
fn a_letter_beside_a_group_is_no_weld_sign() {
    let welds = |text: &str| -> Vec<&'static str> {
        let Symbol::Weld(weld) = Symbol::parse(text).unwrap() else {
            panic!("{text}")
        };
        let zones = weld.zones.iter().flat_map(Zone::welds);
        zones.map(|s| s.name).collect()
    };
    assert_eq!(welds(r"WLD\w\w\wY"), ["V-Butt with Broad Root Face"]);
    assert_eq!(welds(r"WLD\w\w\wa\nY"), ["V-Butt with Broad Root Face"]);
    assert_eq!(welds(r"WLD\w\w\w\uY\u"), ["V-Butt with Broad Root Face"]);
    assert_eq!(welds(r"WLD\w\w\wY\uidentifier\u"), Vec::<&str>::new());
    // Its own signs are found anywhere.
    assert_eq!(welds("WLD\\w\\w\\w\u{25fa}\\uidentifier\\u"), ["Fillet"]);
}

/// A reading fixture, independent of the writer. Two explicitly named faces, the upper
/// limit before the lower, a method and the original note. See research 100, issue 938.
pub(super) const SURFACES: &str = r"
#90011=DESCRIPTIVE_REPRESENTATION_ITEM('','SRFMRR\\w\\w\\wTURN\\w0.8 / Ra 0.8');
#90100=(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MICRO.,.METRE.));
#90101=(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.));
#90102=REPRESENTATION_CONTEXT('','');
#90103=GEOMETRIC_ITEM_SPECIFIC_USAGE('',$,#90003,$REP,$F1);
#90104=PROPERTY_DEFINITION('semantic text',$,#90001);
#90105=PROPERTY_DEFINITION_REPRESENTATION(#90104,#90010);
#90106=PROPERTY_DEFINITION('surface_condition',$,#90001);
#90107=PROPERTY_DEFINITION_REPRESENTATION(#90106,#90108);
#90108=SURFACE_TEXTURE_REPRESENTATION('',(#90109,#90110,#90111,#90112,#90113,#90114),#90102);
#90109=MEASURE_REPRESENTATION_ITEM('upper limit',LENGTH_MEASURE(0.8),#90100);
#90110=DESCRIPTIVE_REPRESENTATION_ITEM('parameter','Ra');
#90111=(LENGTH_MEASURE_WITH_UNIT() MEASURE_REPRESENTATION_ITEM() MEASURE_WITH_UNIT(LENGTH_MEASURE(0.4),#90100) REPRESENTATION_ITEM('lower limit'));
#90112=DESCRIPTIVE_REPRESENTATION_ITEM('measuring method','stylus');
#90113=DESCRIPTIVE_REPRESENTATION_ITEM('indication standard','ISO 21920-1');
#90114=DESCRIPTIVE_REPRESENTATION_ITEM('edition','2021');
#90120=PROPERTY_DEFINITION('surface_condition',$,#90003);
#90121=PROPERTY_DEFINITION_REPRESENTATION(#90120,#90122);
#90122=HARDNESS_REPRESENTATION('',(#90123,#90124,#90125,#90126),#90102);
#90123=VALUE_REPRESENTATION_ITEM('hardness',NUMERIC_MEASURE(60.));
#90124=MEASURE_REPRESENTATION_ITEM('depth',LENGTH_MEASURE(0.30),#90101);
#90125=DESCRIPTIVE_REPRESENTATION_ITEM('scale','HRC');
#90126=DESCRIPTIVE_REPRESENTATION_ITEM('method','Rockwell');
";

/// The one parameter of a texture.
fn parameter(kind: &scx_step::pmi::surface::Kind) -> &scx_step::pmi::surface::Texture {
    let scx_step::pmi::surface::Kind::Texture(all) = kind else {
        panic!()
    };
    let [one] = &all[..] else { panic!() };
    one
}

#[test]
fn texture_and_hardness_keep_their_own_faces_units_and_text() {
    use scx_step::pmi::surface::{Finding, Kind as Requirement};

    let (ex, shape, [a, b]) = file_with(SURFACES);
    let read = read_pmi(&ex);
    let attrs = scx_step::attributes::read(&ex, &Default::default());
    assert!(
        attrs
            .attributes
            .iter()
            .all(|a| !matches!(a.entity, 90106 | 90120))
    );
    assert!(
        attrs
            .left_out
            .iter()
            .all(|a| !matches!(a.entity, 90106 | 90120))
    );
    assert!(read.unbound_surfaces.is_empty());
    let part = &read.parts[0];
    assert_eq!(part.shape, shape);
    assert_eq!(part.ids.surfaces, [90107, 90121]);
    assert_eq!(read.records()[&90121], (0, Record::Surface(1)));
    let [texture, hardness] = &part.pmi.surfaces[..] else {
        panic!()
    };
    assert_eq!(texture.faces, [FileItem::Face(a)]);
    assert_eq!(hardness.faces, [FileItem::Face(b)]);
    let t = &texture.requirement;
    assert_eq!(
        (t.property, t.aspect, t.representation),
        (90106, Some(90001), 90108)
    );
    assert_eq!(t.method.as_deref(), Some("stylus"));
    assert_eq!(t.standard.as_deref(), Some("ISO 21920-1"));
    assert_eq!(t.edition.as_deref(), Some("2021"));
    let [said] = &t.text[..] else { panic!() };
    assert_eq!(
        (said.source, said.name.as_deref(), &said.text[..]),
        (90104, None, r"SRFMRR\w\w\wTURN\w0.8 / Ra 0.8")
    );
    assert!(t.findings.is_empty(), "{:?}", t.findings);
    let range = parameter(&t.kind);
    assert_eq!(range.parameter.as_deref(), Some("Ra"));
    let (lo, hi) = (range.lower.unwrap(), range.upper.unwrap());
    assert_eq!(
        (lo.value, hi.value, lo.unit, hi.unit),
        (0.4, 0.8, 90100, 90100)
    );
    close(lo.mm, 0.0004, 1e-16);
    close(hi.mm, 0.0008, 1e-16);
    let h = &hardness.requirement;
    assert!(h.text.is_empty() && h.findings.is_empty());
    assert_eq!(h.method.as_deref(), Some("Rockwell"));
    let Requirement::Hardness(observation) = &h.kind else {
        panic!()
    };
    assert_eq!(observation.value, Some(60.0));
    assert_eq!(observation.scale.as_deref(), Some("HRC"));
    let depth = observation.depth.unwrap();
    assert_eq!((depth.unit, depth.value, depth.mm), (90101, 0.30, 0.30));

    // Reopen after changing one number in the file. The note still says 0.8.
    let edited = SURFACES.replace("LENGTH_MEASURE(0.8)", "LENGTH_MEASURE(1.0)");
    let changed = read_pmi(&file_with(&edited).0);
    let next = &changed.parts[0].pmi.surfaces;
    assert_eq!(next[1], *hardness);
    assert_eq!(next[0].faces, texture.faces);
    let now = &next[0].requirement;
    assert_eq!(now.text, t.text);
    assert_eq!(now.findings, [Finding::Disagreement(90104)]);
    let range = parameter(&now.kind);
    assert_eq!(range.lower, Some(lo));
    close(range.upper.unwrap().mm, 0.001, 1e-16);
}

#[test]
fn an_unreadable_member_and_a_unitless_symbol_leave_the_typed_limits_intact() {
    use scx_step::pmi::surface::Finding;

    let input = SURFACES.replace("#90113,#90114", "$,#90114");
    let read = read_pmi(&file_with(&input).0);
    let data = &read.parts[0].pmi.surfaces[0].requirement;
    assert!(data.standard.is_none());
    assert_eq!(data.edition.as_deref(), Some("2021"));
    assert_eq!(
        data.findings,
        [Finding::Unread(90108), Finding::NotCompared(90104)]
    );
    let range = parameter(&data.kind);
    close(range.lower.unwrap().mm, 0.0004, 1e-16);
    close(range.upper.unwrap().mm, 0.0008, 1e-16);
}

#[test]
fn missing_faces_and_unknown_scales_do_not_supply_a_requirement_by_guessing() {
    use scx_step::pmi::surface::{Finding, Kind as Requirement};

    let missing = SURFACES.replace("#90003,$REP,$F1", "#90003,$REP,#99999");
    let read = read_pmi(&file_with(&missing).0);
    assert_eq!(read.parts[0].ids.surfaces, [90107]);
    assert!(
        read.skipped
            .iter()
            .any(|s| s.entity == 90121 && s.why == Skip::Broken)
    );
    let [data] = &read.unbound_surfaces[..] else {
        panic!()
    };
    assert_eq!(data.aspect, Some(90003));
    assert_eq!(data.link, 90121);
    let Requirement::Hardness(h) = &data.kind else {
        panic!()
    };
    assert_eq!((h.value, h.scale.as_deref()), (Some(60.0), Some("HRC")));

    let (ex, _, [_, b]) = file_with(&SURFACES.replace("'HRC'", "'local'"));
    let read = read_pmi(&ex);
    assert!(read.unbound_surfaces.is_empty());
    let surface = &read.parts[0].pmi.surfaces[1];
    assert_eq!(surface.faces, [FileItem::Face(b)]);
    let data = &surface.requirement;
    assert_eq!(data.findings, [Finding::UnknownScale]);
    let Requirement::Hardness(h) = &data.kind else {
        panic!()
    };
    assert_eq!((h.value, h.scale.as_deref()), (Some(60.0), Some("local")));

    let wrong = SURFACES.replace("NUMERIC_MEASURE(60.)", "LENGTH_MEASURE(60.)");
    let read = read_pmi(&file_with(&wrong).0);
    let h = &read.parts[0].pmi.surfaces[1].requirement;
    assert!(h.findings.contains(&Finding::Unread(90123)));
    let Requirement::Hardness(value) = &h.kind else {
        panic!()
    };
    assert_eq!(value.value, None);

    let note = SURFACES.split("#90106=").next().unwrap();
    let read = read_pmi(&file_with(note).0);
    assert!(read.parts[0].pmi.surfaces.is_empty());
    assert!(matches!(
        read.parts[0].pmi.notes[0].symbol(),
        Some(Ok(Symbol::Surface(_)))
    ));
}

#[test]
fn a_hardness_unit_names_the_scale_without_converting_the_number() {
    use scx_step::pmi::surface::{Finding, Kind as Requirement};

    let with_unit = SURFACES
        .replace(
            "VALUE_REPRESENTATION_ITEM('hardness',NUMERIC_MEASURE(60.))",
            "MEASURE_REPRESENTATION_ITEM('hardness',NUMERIC_MEASURE(60.),#90127)",
        )
        .replace("'scale','HRC'", "'text','60 HV'");
    let units = "#90127=CONTEXT_DEPENDENT_UNIT(#90128,'HRC');\n\
                 #90128=DIMENSIONAL_EXPONENTS(0.,0.,0.,0.,0.,0.,0.);\n";
    let read = read_pmi(&file_with(&(with_unit + units)).0);
    let data = &read.parts[0].pmi.surfaces[1].requirement;
    let Requirement::Hardness(h) = &data.kind else {
        panic!()
    };
    assert_eq!((h.value, h.scale.as_deref()), (Some(60.0), Some("HRC")));
    assert_eq!(h.unit, Some((90127, "HRC".to_owned())));
    let [said] = &data.text[..] else { panic!() };
    assert_eq!(
        (said.source, said.name.as_deref(), &said.text[..]),
        (90125, Some("text"), "60 HV")
    );
    assert_eq!(data.findings, [Finding::Disagreement(90125)]);
}

#[test]
fn typed_surfaces_map_to_bodies_but_are_listed_or_refused_on_write() {
    use super::pmi::export_by;
    use scx_step::pmi::on_bodies;
    use scx_step::write::PmiCause;

    let (ex, _, [a, b]) = file_with(SURFACES);
    let read = read_pmi(&ex);
    let imported = run(|cx| import(&ex, &ReadOptions::default(), cx)).unwrap();
    let part = on_bodies(&read, &imported.built).parts.remove(0);
    assert!(part.left.is_empty());
    assert_eq!(part.ids.surfaces, [90107, 90121]);
    for (record, entity) in part.pmi.surfaces.iter().zip([a, b]) {
        let [face] = &record.faces[..] else { panic!() };
        let Item::Face(id) = face.item else { panic!() };
        assert!(imported.built[face.body].faces.contains(&(entity, id)));
    }
    let bodies: Vec<_> = imported.built.iter().map(|b| b.body.clone()).collect();
    let w = export_by(&bodies, part.pmi.clone(), WriteOptions::default()).unwrap();
    for k in 0..2 {
        assert!(w.omitted.contains(&(
            0,
            Omitted::Pmi {
                record: Record::Surface(k),
                cause: PmiCause::SurfaceMapping,
            }
        )));
    }
    let text = w.into_parts().0.text;
    assert!(
        !text.contains("SURFACE_TEXTURE_REPRESENTATION")
            && !text.contains("HARDNESS_REPRESENTATION")
    );
    let again = read_pmi(&parse(&text).unwrap().exchange);
    assert_eq!(again.parts[0].pmi.notes[0].text(), part.pmi.notes[0].text());
    assert!(again.parts[0].pmi.surfaces.is_empty());
    assert!(matches!(
        export(&bodies, part.pmi),
        Err(WriteError::Pmi {
            record: Record::Surface(0),
            cause: PmiCause::SurfaceMapping,
            ..
        })
    ));
}
