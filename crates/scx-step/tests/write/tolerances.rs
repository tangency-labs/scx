// Written for solidcorex (docs/research/100-step-pmi.md). Apache-2.0.
//! What a geometric tolerance says beside its kind, value and datums (scx issue 423): every
//! modifier, zone, projection, unit, shift and limit written and read back equal, what
//! contradicts itself refused both ways, centres of several faces, and the NIST files' own.

use std::collections::{BTreeMap, BTreeSet};

use super::losses::{changed, changed_twice};
use super::*;
use scx_p21::protocol::{Ap242Edition, Protocol, of_exchange};
use scx_step::pmi::{
    AffectedPlane, Contradiction, DatumModifier, DatumValue, Loss, PerUnit, Projection, Runout,
    RunoutReference, ToleranceModifier, ZoneDirection, ZoneWithDatum,
};

#[path = "unit_areas.rs"]
mod unit_areas;

/// The block of these tests with its top face.
fn plain() -> (Brep, On) {
    let b = block([0.0; 3], [40.0, 30.0, 10.0]);
    let top = on(0, Item::Face(plane(&b, 2, 10.0)));
    (b, top)
}

/// A ⌀ position of the block's top face.
fn position() -> Tolerance<On> {
    Tolerance {
        zone: Zone::Diameter,
        ..Tolerance::new(ToleranceKind::Position, 0.2, vec![plain().1])
    }
}

/// The PMI of `tolerances`, those without items of the whole part.
fn pmi_of(tolerances: Vec<Tolerance<On>>) -> Pmi<On> {
    let (overall, tolerances) = tolerances.into_iter().partition(|t| t.items.is_empty());
    Pmi {
        tolerances,
        overall,
        ..Pmi::default()
    }
}

/// Writes the block with `tolerances` and a datum `A`, and asks that they read back equal, on
/// the file's entities and on the imported body, with nothing left out. Gives the file.
fn back(tolerances: Vec<Tolerance<On>>) -> Exchange {
    let (b, _) = plain();
    let pmi = Pmi {
        datums: vec![Datum {
            letters: "A".into(),
            items: vec![on(0, Item::Face(plane(&b, 2, 0.0)))],
        }],
        ..pmi_of(tolerances)
    };
    returned(&b, &pmi)
}

fn returned(b: &Brep, pmi: &Pmi<On>) -> Exchange {
    let w = export(std::slice::from_ref(b), pmi.clone()).unwrap();
    let (ex, imp) = read_back(&w.clone().into_parts().0.text);
    let got = read_pmi(&ex);
    assert_eq!((&got.skipped, &got.partial), (&vec![], &vec![]));
    assert_eq!(got.parts[0].pmi, on_file(&w, pmi));
    let (on_body, left) = first_on_bodies(&got, &imp.built);
    assert_eq!(left, vec![]);
    let lens = |p: &Pmi<On>| [&p.tolerances, &p.overall, &p.unspecified].map(Vec::len);
    assert_eq!(lens(&on_body), lens(pmi));
    ex
}

/// Why the block with the one tolerance `t` is not written.
fn refused(t: Tolerance<On>) -> PmiCause {
    match export(&[plain().0], pmi_of(vec![t])) {
        Err(WriteError::Pmi { cause, .. }) => cause,
        other => panic!("{:?}", other.map(|_| ())),
    }
}

/// The `geometric_tolerance_modifier`s of edition 1's long form; those of editions 2 and 3 are the
/// 34 of RP 4.1's Table 14, those of edition 4 also [`NEW_IN_EDITION_4`].
const IN_EDITION_1: [&str; 15] = [
    "ANY_CROSS_SECTION",
    "COMMON_ZONE",
    "EACH_RADIAL_ELEMENT",
    "FREE_STATE",
    "LEAST_MATERIAL_REQUIREMENT",
    "LINE_ELEMENT",
    "MAJOR_DIAMETER",
    "MAXIMUM_MATERIAL_REQUIREMENT",
    "MINOR_DIAMETER",
    "NOT_CONVEX",
    "PITCH_DIAMETER",
    "RECIPROCITY_REQUIREMENT",
    "SEPARATE_REQUIREMENT",
    "STATISTICAL_TOLERANCE",
    "TANGENT_PLANE",
];

/// The ten that edition 4's long form has beside the 34, each with its type and what it is drawn
/// as.
const NEW_IN_EDITION_4: [(&str, ToleranceModifier, &str); 10] = {
    use ToleranceModifier as M;
    const ANGULAR: &str = "UNSPECIFIED_ANGULAR_TOLERANCE_ZONE_OFFSET";
    [
        ("CONTINUOUS_FEATURES", M::ContinuousFeatures, "CF"),
        ("DERIVED_FEATURE", M::DerivedFeature, "DERIVED_FEATURE"),
        ("EACH_ELEMENT", M::EachElement, "EACH ELEMENT"),
        ("INDIVIDUALLY", M::Individually, "INDIVIDUALLY"),
        ("OFFSET_ZONE", M::OffsetZone, "OZ"),
        ("SEPARATE_ZONES", M::SeparateZones, "SZ"),
        ("STOCK", M::Stock, "STOCK"),
        (ANGULAR, M::UnspecifiedAngularOffset, ANGULAR),
        (
            "UNSPECIFIED_LINEAR_TOLERANCE_ZONE_OFFSET",
            M::UnspecifiedLinearOffset,
            "OZ",
        ),
        ("VARIABLE_ANGLE", M::VariableAngle, "VARIABLE_ANGLE"),
    ]
};

/// The edition of AP242 the file `ex` says it is in.
fn edition(ex: &Exchange) -> Ap242Edition {
    match of_exchange(ex).protocol {
        Protocol::Ap242(edition) => edition.unwrap(),
        other => panic!("{other:?}"),
    }
}

/// A flatness of 0.1 mm with each of the 44 modifiers is written as its word and reads back, in the
/// first edition of AP242 whose enumeration has it: 15 in edition 1, 19 in edition 2 and 10 in
/// edition 4. The two of edition 4 that are of a group of elements are on two faces.
#[test]
fn every_tolerance_modifier_writes_and_reads_back() {
    let (b, top) = plain();
    let bottom = on(0, Item::Face(plane(&b, 2, 0.0)));
    let mut words = BTreeSet::new();
    let mut editions = BTreeMap::new();
    for m in ToleranceModifier::table() {
        let word = m.word().to_owned();
        assert_eq!(ToleranceModifier::of(&word), m);
        let mut items = vec![top.clone()];
        if ["EACH_ELEMENT", "INDIVIDUALLY"].contains(&word.as_str()) {
            items.push(bottom.clone());
        }
        let ex = back(vec![Tolerance {
            modifiers: vec![m],
            ..Tolerance::new(ToleranceKind::Flatness, 0.1, items)
        }]);
        let e = named(&ex, "FLATNESS_TOLERANCE")[0].1;
        let written = &e.record("GEOMETRIC_TOLERANCE_WITH_MODIFIERS").unwrap()[0];
        assert_eq!(written.as_list().unwrap(), [Param::Enum(word.clone())]);
        let first = match word.as_str() {
            w if IN_EDITION_1.contains(&w) => Ap242Edition::First,
            w if NEW_IN_EDITION_4.iter().any(|x| x.0 == w) => Ap242Edition::Fourth,
            _ => Ap242Edition::Second,
        };
        assert_eq!(edition(&ex), first, "{word}");
        *editions.entry(first).or_insert(0) += 1;
        assert!(words.insert(word));
    }
    let counts = [
        (Ap242Edition::First, 15),
        (Ap242Edition::Second, 19),
        (Ap242Edition::Fourth, 10),
    ];
    assert_eq!(editions, BTreeMap::from(counts));
    // The practice's own spelling of two of them.
    for (spelt, m) in [
        ("TOTAL_RANGE_DEVIATION", ToleranceModifier::TotalRange),
        (
            "REFERENCE_LEAST_SQUARE_FEATURE_WITHOUT_CONTRAINT",
            ToleranceModifier::ReferenceLeastSquares,
        ),
    ] {
        assert_eq!(ToleranceModifier::of(spelt), m);
    }
}

/// A file's flatness of 0.1 mm with each of the 44 words has the modifier of that word and nothing
/// lost; the ten of edition 4 have the types and symbols listed here. A word of no edition stays
/// as it is.
#[test]
fn each_modifier_of_a_flatness_in_a_file_has_its_type() {
    let read = |word: &str| {
        let got = changed(
            "FLATNESS_TOLERANCE('flat','',#40,#22);",
            &format!(
                "(FLATNESS_TOLERANCE()GEOMETRIC_TOLERANCE('flat','',#40,#22)\
                 GEOMETRIC_TOLERANCE_WITH_MODIFIERS((.{word}.)));"
            ),
            "",
        );
        assert_eq!((&got.skipped, &got.partial), (&vec![], &vec![]), "{word}");
        let t = &got.parts[0].pmi.tolerances[1];
        assert_eq!((t.kind, t.value_mm), (ToleranceKind::Flatness, 0.1));
        let [m] = t.modifiers.as_slice() else {
            panic!("{word}: {:?}", t.modifiers)
        };
        assert_eq!(m.word(), word);
        m.clone()
    };
    for (word, m, symbol) in NEW_IN_EDITION_4 {
        assert_eq!((read(word), m.symbol()), (m.clone(), symbol));
    }
    for word in IN_EDITION_1 {
        assert!(!matches!(read(word), ToleranceModifier::Other(_)), "{word}");
    }
    let table = ToleranceModifier::table();
    assert_eq!(table.len(), 44);
    for m in table {
        assert_eq!(read(m.word()), m);
    }
    let unknown = ToleranceModifier::Other("SEPARATE_ZONE".into());
    assert_eq!(read("SEPARATE_ZONE"), unknown);
}

/// A tolerance with a word of edition 4 is left out of a file asked for in edition 3, with the
/// edition it needs in the list, and is never written without the word. The one beside it is.
#[test]
fn a_word_of_edition_4_takes_its_tolerance_out_of_edition_3() {
    let (b, top) = plain();
    let flatness = |modifiers| Tolerance {
        modifiers,
        ..Tolerance::new(ToleranceKind::Flatness, 0.1, vec![top.clone()])
    };
    let part = Part {
        name: "Part",
        bodies: vec![Body::new("Body", &b)],
        pmi: pmi_of(vec![
            flatness(vec![ToleranceModifier::SeparateZones]),
            flatness(vec![ToleranceModifier::CommonZone]),
        ]),
        ..Part::default()
    };
    let third = WriteOptions::default()
        .without_validation()
        .in_edition(Ap242Edition::Third);
    let w = run(|cx| write(std::slice::from_ref(&part), 0, &third, cx)).unwrap();
    assert_eq!(w.edition, Ap242Edition::Third);
    let first = Ap242Edition::Fourth;
    let left = Omitted::Pmi {
        record: Record::Tolerance(0),
        cause: PmiCause::Edition { first },
    };
    assert_eq!(w.omitted, [(0, left)]);
    let ex = w.into_parts().0.exchange;
    let read = read_pmi(&ex);
    let [t] = read.parts[0].pmi.tolerances.as_slice() else {
        panic!("{:?}", read.parts)
    };
    assert_eq!(t.modifiers, [ToleranceModifier::CommonZone]);
    let strict = third.refusing_unwritable();
    let refused = run(|cx| write(&[part], 0, &strict, cx));
    assert!(matches!(
        refused,
        Err(WriteError::Pmi {
            cause: PmiCause::Edition { .. },
            ..
        })
    ));
}

/// Each of RP 4.1 Table 15's 22 modifiers of a datum reference, and one with a value of each kind; on a single datum and on a common datum's.
#[test]
fn every_datum_modifier_writes_and_reads_back() {
    let table = DatumModifier::table();
    assert_eq!(table.len(), 22);
    let words: BTreeSet<&str> = table.iter().map(DatumModifier::word).collect();
    assert_eq!(words.len(), 22);
    let valued = |kind| DatumModifier::Valued {
        kind,
        value_mm: 12.5,
    };
    let kinds = DatumValue::table().into_iter();
    let all = table.into_iter().chain(kinds.map(valued));
    for m in all {
        let with = DatumRef {
            modifiers: vec![m.clone()],
            ..DatumRef::new("A")
        };
        let ex = back(vec![Tolerance {
            datums: vec![with.into()],
            ..position()
        }]);
        let c = named(&ex, "DATUM_REFERENCE_COMPARTMENT")[0].1;
        let [written] = c.params()[5].as_list().unwrap() else {
            panic!("{m:?}")
        };
        match written {
            Param::Typed { name, value } => {
                assert_eq!(name, "SIMPLE_DATUM_REFERENCE_MODIFIER");
                assert_eq!(value.as_enum(), Some(m.word()));
            }
            p => {
                let v = get(&ex, rid(p)).params();
                assert_eq!(v[0].as_enum(), Some(m.word()));
            }
        }
    }
}

/// Ⓐ on a face is of edition 2, on an aspect that is product definitional, as the rules of
/// editions 2 and 3 have it; on a centre it is of edition 4, whose rule asks for that.
#[test]
fn the_derived_feature_modifier_takes_the_edition_its_target_is_right_in() {
    let hole = pin(0.0);
    let wall = cylinders(&hole)[0].1;
    for (item, first, target, definitional) in [
        (Item::Face(wall), Ap242Edition::Second, "SHAPE_ASPECT", "T"),
        (
            Item::Centre(wall),
            Ap242Edition::Fourth,
            "CENTRE_OF_SYMMETRY",
            "F",
        ),
    ] {
        let pmi = Pmi {
            tolerances: vec![Tolerance {
                modifiers: vec![ToleranceModifier::CircleA],
                items: vec![on(0, item)],
                ..position()
            }],
            ..Pmi::default()
        };
        let ex = returned(&hole, &pmi);
        assert_eq!(edition(&ex), first);
        let e = named(&ex, "POSITION_TOLERANCE")[0].1;
        let aspect = rid(&e.record("GEOMETRIC_TOLERANCE").unwrap()[3]);
        assert_eq!(kind(&ex, aspect), target);
        let own = get(&ex, aspect).params()[3].as_enum();
        assert_eq!(own, Some(definitional));
    }
}

/// Two frames on `A`, one with free state: two datum systems, as their references differ.
#[test]
fn datum_systems_that_differ_in_a_modifier_are_two() {
    let on_a = |modifiers| Tolerance {
        datums: vec![
            DatumRef {
                modifiers,
                ..DatumRef::new("A")
            }
            .into(),
        ],
        ..position()
    };
    let free = || vec![DatumModifier::MaximumMaterial, DatumModifier::FreeState];
    let ex = back(vec![on_a(vec![]), on_a(free()), on_a(free())]);
    let names: Vec<_> = named(&ex, "DATUM_SYSTEM")
        .iter()
        .map(|s| s.1.params()[0].as_str().unwrap())
        .collect();
    assert_eq!(names, ["A", "A(M)(FREE_STATE)"]);
}

/// A word that no edition of AP242 has, of a tolerance, a datum reference, its value and a frame
/// below, is read and held. A file would be in no edition with it: the tolerance is written
/// without it, in the edition the rest asks for, and the list names each; or the file is refused.
#[test]
fn a_modifier_of_no_edition_is_left_out_and_listed() {
    // Of a datum's system `A(M)` is a name; the word `M` is still none of an edition's.
    let new = || "M".to_owned();
    let valued = DatumModifier::Valued {
        kind: DatumValue::Other("NEW_KIND".into()),
        value_mm: 2.0,
    };
    let clean = Tolerance {
        modifiers: vec![ToleranceModifier::FreeState],
        datums: vec![DatumRef::new("A").into()],
        ..position()
    };
    let mut t = clean.clone();
    t.modifiers.insert(0, ToleranceModifier::Other(new()));
    t.datums[0].references[0].modifiers = vec![DatumModifier::Other(new()), valued];
    t.lower = vec![t.clone()];
    let (b, _) = plain();
    let part = |t: Tolerance<On>| Part {
        name: "Part",
        bodies: vec![Body::new("Body", &b)],
        pmi: Pmi {
            datums: vec![Datum {
                letters: "A".into(),
                items: vec![on(0, Item::Face(plane(&b, 0, 0.0)))],
            }],
            tolerances: vec![t],
            ..Pmi::default()
        },
        ..Part::default()
    };
    let opts = WriteOptions::default().without_validation();
    let w = run(|cx| write(&[part(t.clone())], 0, &opts, cx)).unwrap();
    let left = |datum: Option<&str>, word: &str| {
        let modifier = Omitted::Modifier {
            record: Record::Tolerance(0),
            datum: datum.map(str::to_owned),
            word: word.to_owned(),
        };
        (0, modifier)
    };
    let frame = [
        left(None, "M"),
        left(Some("A"), "M"),
        left(Some("A"), "NEW_KIND"),
    ];
    assert_eq!(w.omitted, [frame.clone(), frame].concat());
    assert_eq!(w.edition, Ap242Edition::First);
    let without = Tolerance {
        lower: vec![clean.clone()],
        ..clean
    };
    let same = run(|cx| write(&[part(without)], 0, &opts, cx)).unwrap();
    assert_eq!(same.omitted, vec![]);
    assert_eq!(w.into_parts().0.text, same.into_parts().0.text);

    let strict = opts.refusing_unwritable();
    match run(|cx| write(&[part(t)], 0, &strict, cx)) {
        Err(WriteError::Pmi { record, cause, .. }) => {
            assert_eq!(record, Record::Tolerance(0));
            assert_eq!(cause, PmiCause::UnknownModifier { word: new() });
        }
        other => panic!("{:?}", other.map(|_| ())),
    }
}

/// Changing only the compartment's modifiers makes a different datum system. Reusing the
/// same one shares it. Neither the compartment nor its elements inherit the other's modifiers.
#[test]
fn a_common_datum_writes_its_own_modifiers_on_the_compartment() {
    let (b, _) = plain();
    let datum = |letters: &str, k| Datum {
        letters: letters.into(),
        items: vec![on(0, Item::Face(plane(&b, k, 0.0)))],
    };
    let to = |modifiers| Tolerance {
        datums: vec![Compartment {
            references: vec![one("A", Some(Material::Maximum)), DatumRef::new("B")],
            modifiers,
        }],
        ..position()
    };
    let own = vec![
        DatumModifier::LeastMaterial,
        DatumModifier::Valued {
            kind: DatumValue::Distance,
            value_mm: 12.5,
        },
    ];
    let pmi = Pmi {
        datums: vec![datum("A", 0), datum("B", 1)],
        tolerances: vec![to(own.clone()), to(vec![]), to(own)],
        ..Pmi::default()
    };
    let ex = returned(&b, &pmi);
    let names: Vec<_> = named(&ex, "DATUM_SYSTEM")
        .iter()
        .map(|s| s.1.params()[0].as_str())
        .collect();
    assert_eq!(names, [Some("(A(M)-B)(L)(DISTANCE 12.5)"), Some("A(M)-B")]);
    let compartments = named(&ex, "DATUM_REFERENCE_COMPARTMENT");
    let params = compartments[0].1.params();
    let Param::Typed { name, value } = &params[4] else {
        panic!()
    };
    assert_eq!(name, "COMMON_DATUM_LIST");
    let [a, b] = value.as_list().unwrap() else {
        panic!()
    };
    assert_eq!(get(&ex, rid(a)).params()[5].as_list().unwrap().len(), 1);
    assert_eq!(get(&ex, rid(b)).params()[5], Param::Unset);
    let [material, distance] = params[5].as_list().unwrap() else {
        panic!()
    };
    let Param::Typed { value, .. } = material else {
        panic!()
    };
    assert_eq!(value.as_enum(), Some("LEAST_MATERIAL_REQUIREMENT"));
    let valued = get(&ex, rid(distance));
    assert_eq!(valued.name(), "DATUM_REFERENCE_MODIFIER_WITH_VALUE");
    assert_eq!(valued.params()[0].as_enum(), Some("DISTANCE"));
    assert_eq!(compartments[1].1.params()[5], Param::Unset);
}

/// A word that no edition has is omitted only from its own level. Empty letters
/// identify the common datum in the report, as on import.
#[test]
fn an_unknown_compartment_modifier_is_listed_or_refused() {
    let (bodies, mut pmi) = every_kind();
    pmi.tolerances[1].datums = vec![Compartment {
        references: vec![one("A", None), one("B", Some(Material::Maximum))],
        modifiers: vec![DatumModifier::Translation],
    }];
    let clean = export(&bodies, pmi.clone()).unwrap();
    let word = "NEW_WORD".to_owned();
    pmi.tolerances[1].datums[0]
        .modifiers
        .push(DatumModifier::Other(word.clone()));
    let written = export_by(&bodies, pmi.clone(), WriteOptions::default()).unwrap();
    assert_eq!(
        written.omitted,
        [(
            0,
            Omitted::Modifier {
                record: Record::Tolerance(1),
                datum: Some(String::new()),
                word: word.clone(),
            }
        )]
    );
    assert_eq!(written.into_parts().0.text, clean.into_parts().0.text);
    let Err(WriteError::Pmi { record, cause, .. }) = export(&bodies, pmi) else {
        panic!("strict output must refuse the unknown modifier");
    };
    assert_eq!(record, Record::Tolerance(1));
    assert_eq!(cause, PmiCause::UnknownModifier { word });
}

/// A single datum already has a place for its modifiers. Giving it a second set
/// would lose one of them. A common datum follows the same checks as its members.
#[test]
fn a_compartments_modifiers_must_fit_its_base() {
    let to = |references, modifiers| Tolerance {
        datums: vec![Compartment {
            references,
            modifiers,
        }],
        ..position()
    };
    let a = DatumRef::new("A");
    assert_eq!(
        refused(to(vec![a.clone()], vec![DatumModifier::Basic])),
        PmiCause::Compartment
    );
    let both = vec![a, DatumRef::new("B")];
    let clash = vec![DatumModifier::MaximumMaterial, DatumModifier::LeastMaterial];
    assert_eq!(
        refused(to(both, clash)),
        PmiCause::Contradiction(Contradiction::MaximumAndLeast)
    );
}

/// Letters may hold the `-` that joins those of a common datum in a system's name: the datum
/// `A-B` and the common datum of `A` and `B` are two systems, under two names.
#[test]
fn a_datum_with_the_letters_of_a_common_datum_is_another_system() {
    let (b, _) = plain();
    let datum = |letters: &str, k, v| Datum {
        letters: letters.into(),
        items: vec![on(0, Item::Face(plane(&b, k, v)))],
    };
    let to = |compartment| Tolerance {
        datums: vec![compartment],
        ..position()
    };
    let common = || Compartment::new(vec![DatumRef::new("A"), DatumRef::new("B")]);
    let pmi = Pmi {
        datums: vec![datum("A", 0, 0.0), datum("B", 1, 0.0), datum("A-B", 2, 0.0)],
        tolerances: vec![to(common()), to(DatumRef::new("A-B").into()), to(common())],
        ..Pmi::default()
    };
    let ex = returned(&b, &pmi);
    let systems = named(&ex, "DATUM_SYSTEM");
    let names: Vec<_> = systems.iter().map(|s| s.1.params()[0].as_str()).collect();
    assert_eq!(names, [Some("A-B"), Some("A-B #2")]);
}

/// A tolerance to the datum `A` of another part, or a frame of another part below it, is none of
/// this part's: the letters would name this part's own `A`, on another face.
#[test]
fn what_is_of_another_part_is_not_read_as_this_ones() {
    let other = "#60=PRODUCT_DEFINITION_SHAPE('','',$);
#61=DATUM('',$,#60,.F.,'A');
#62=SHAPE_ASPECT('',$,#60,.T.);
#63=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#62,#10,#13);\n";
    let to = "#64=DATUM_REFERENCE_COMPARTMENT('',$,#1,.F.,#61,$);
#65=DATUM_SYSTEM('A',$,#1,.F.,(#64));
#66=PERPENDICULARITY_TOLERANCE('','',#40,#22,(#65));";
    let below = "#66=FLATNESS_TOLERANCE('','',#40,#62);
#67=GEOMETRIC_TOLERANCE_RELATIONSHIP('composite','',#46,#66);";
    for (more, want) in [
        (to, vec![(66, Skip::DatumReference)]),
        (
            below,
            vec![
                (67, Skip::ToleranceRelationship),
                (66, Skip::ToleranceRelationship),
            ],
        ),
    ] {
        let got = changed("", "", &format!("{other}{more}"));
        let skipped: Vec<_> = got
            .skipped
            .iter()
            .map(|s| (s.entity, s.why.clone()))
            .collect();
        assert_eq!(skipped, want);
        // What was read before is read as before.
        let whole = changed("", "", "");
        assert_eq!(got.parts[0].pmi.tolerances, whole.parts[0].pmi.tolerances);
    }
    // A datum is this part's where a feature, a size or a target of this part establishes it,
    // whichever part it says it is of itself, and wherever the feature is in the file.
    let away = "#70=PRODUCT_DEFINITION_SHAPE('','',$);\n";
    let own = "#32=DATUM('',$,#1,.F.,'A');";
    let by_feature = "#33=SHAPE_ASPECT_RELATIONSHIP('',$,#30,#32);";
    let after = "#80=DATUM_FEATURE('',$,#1,.T.);
#81=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#80,#10,#13);
#82=SHAPE_ASPECT_RELATIONSHIP('',$,#80,#32);\n";
    let size = "#80=DIMENSIONAL_SIZE_WITH_DATUM_FEATURE('',$,#1,.T.,#80,'diameter');
#81=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#80,#10,#13);
#82=SHAPE_ASPECT_RELATIONSHIP('',$,#80,#32);
#83=DIMENSIONAL_CHARACTERISTIC_REPRESENTATION(#80,#52);\n";
    let target = "#80=DATUM_TARGET('','area',#1,.T.,'1');
#81=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#80,#10,#13);
#82=SHAPE_ASPECT_RELATIONSHIP('',$,#80,#32);\n";
    for (relation, established) in [(by_feature, ""), ("", after), ("", size), ("", target)] {
        let data = changed_twice(
            (own, "#32=DATUM('',$,#70,.F.,'A');"),
            (by_feature, relation),
            &format!("{away}{other}{established}{to}"),
        );
        let why: Vec<_> = data.skipped.iter().map(|s| (s.entity, &s.why)).collect();
        // The feature #30 of the file establishes no datum in all but the first.
        let refused = (66, &Skip::DatumReference);
        let mut want = vec![refused];
        if relation.is_empty() {
            want.insert(0, (30, &Skip::NoLetters));
        }
        assert_eq!(why, want, "{established}");
        let tolerances = &data.parts[0].ids.tolerances;
        let frame = tolerances.iter().find(|t| t.entity == 43).unwrap();
        assert_eq!(frame.datums, [32]);
    }
    // Letters that this part has not are no other datum's (NIST ftc_09 has such a tolerance).
    let got = changed("", "", &format!("{other}{to}").replace("'A'", "'Z'"));
    assert_eq!(got.skipped, vec![]);
    let ids = &got.parts[0].ids.tolerances;
    let k = ids.iter().position(|t| t.entity == 66).unwrap();
    assert_eq!(ids[k].datums, [61]);
    let datums = &got.parts[0].pmi.tolerances[k].datums;
    assert_eq!(*datums, [Compartment::from(DatumRef::new("Z"))]);
}

/// Tolerances that share a datum system each have all its references: a file could ask for the
/// product of two of its counts, by one reference many times, by many of them, in frames below
/// one another, all over the part, or by the elements of a group. A tolerance past the room of the
/// read is skipped with its cause, and one that is read has its datum system whole.
#[test]
fn a_shared_datum_system_is_copied_within_the_room_of_the_read() {
    const TOLERANCES: usize = 400;
    const REFERENCES: usize = 400;
    let list = |id: &dyn Fn(usize) -> usize| -> String {
        let ids: Vec<_> = (0..REFERENCES).map(|k| format!("#{}", id(k))).collect();
        ids.join(",")
    };
    let repeated = list(&|_| 41);
    let distinct = list(&|k| 2000 + k);
    let compartments: String = (0..REFERENCES)
        .map(|k| {
            let k = 2000 + k;
            format!("#{k}=DATUM_REFERENCE_COMPARTMENT('',$,#1,.F.,#32,$);\n")
        })
        .collect();
    let elements = compartments.replace("COMPARTMENT", "ELEMENT");
    let common = format!(
        "{elements}#3000=DATUM_REFERENCE_COMPARTMENT('',$,#1,.F.,COMMON_DATUM_LIST(({distinct})),$);\n"
    );
    let plain = |k: usize, on: &str| {
        format!(
            "#{}=PERPENDICULARITY_TOLERANCE('','',#40,{on},(#42));\n",
            100 + k
        )
    };
    let on_face: String = (0..TOLERANCES).map(|k| plain(k, "#22")).collect();
    let all_over = on_face.replace(",#22,", ",#1,");
    let mut below = on_face.clone();
    for k in 1..TOLERANCES {
        if k % 10 != 0 {
            below += &format!(
                "#{}=GEOMETRIC_TOLERANCE_RELATIONSHIP('composite','',#{},#{});\n",
                1000 + k,
                99 + k,
                100 + k
            );
        }
    }
    for (what, system, more) in [
        ("repeated", &repeated, on_face.clone()),
        ("distinct", &distinct, compartments + &on_face),
        ("common", &"#3000".to_owned(), common + &on_face),
        ("all over", &repeated, all_over),
        ("below", &repeated, below),
    ] {
        let got = changed("(#41)", &format!("({system})"), &more);
        let ids = &got.parts[0].ids;
        let tolerances = ids.tolerances.iter().chain(&ids.overall);
        let mut frames: Vec<&scx_step::pmi::FrameIds> = tolerances.collect();
        let mut k = 0;
        while let Some(at) = frames.get(k).copied() {
            frames.extend(&at.lower);
            k += 1;
        }
        let ids: usize = frames.iter().map(|f| f.datums.len()).sum();
        let entities = 45 + 3 * TOLERANCES;
        assert!(
            ids > 0 && ids <= 64 * (entities + 1024) / 2,
            "{what}: {ids}"
        );
        for f in &frames {
            // The flatness #46 has none.
            let whole = if f.entity == 46 { 0 } else { REFERENCES };
            assert_eq!(f.datums.len(), whole, "{what}");
        }
        let entity = |e: u64| (100..100 + TOLERANCES as u64).contains(&e);
        let past = got.skipped.iter().filter(|s| entity(s.entity));
        assert!(past.clone().all(|s| s.why == Skip::TooManyItems), "{what}");
        assert!(past.clone().count() > 0, "{what}");
        assert_eq!(past.count() + frames.len(), TOLERANCES + 2, "{what}");
    }
}

/// Tolerances on one group of many elements, each element on its own: the list of them is counted
/// for each tolerance before it is gathered, though the first element has nothing to read.
#[test]
fn the_elements_of_a_shared_group_are_counted_before_they_are_gathered() {
    const TOLERANCES: usize = 2000;
    const ELEMENTS: usize = 20_000;
    let mut more =
        String::from("#90=COMPOSITE_GROUP_SHAPE_ASPECT('','multiple elements',#1,.T.);\n");
    for k in 0..ELEMENTS {
        let k = 100_000 + k;
        more += &format!("#{k}=SHAPE_ASPECT_RELATIONSHIP('','',#90,#24);\n");
    }
    for word in [".EACH_RADIAL_ELEMENT.", ".FREE_STATE."] {
        let mut text = more.clone();
        for k in 0..TOLERANCES {
            text += &format!(
                "#{}=(FLATNESS_TOLERANCE()GEOMETRIC_TOLERANCE('','',#40,#90)\
GEOMETRIC_TOLERANCE_WITH_MODIFIERS(({word})));\n",
                1000 + k
            );
        }
        let got = changed("", "", &text);
        let count = |why: Skip| got.skipped.iter().filter(|s| s.why == why).count();
        let (walked, past) = (count(Skip::NoItems), count(Skip::TooManyItems));
        assert_eq!(walked + past, TOLERANCES);
        // 64 for each entity and 1024 more, over the 20,000 of one look at the group: some 73.
        assert!((1..100).contains(&walked), "{walked}");
    }
}

/// The rules edition 4 has for a tolerance's modifiers (`geometric_tolerance_with_modifiers`):
/// those that take a feature's elements one by one are on a group of them and one at a time, and
/// Ⓐ is on one centre. What fits no edition is left out.
#[test]
fn modifiers_are_on_the_features_their_rules_have_them_on() {
    let (b, top) = plain();
    let bottom = on(0, Item::Face(plane(&b, 2, 0.0)));
    let each = |word: &str| ToleranceModifier::of(word);
    let of = |modifiers: Vec<ToleranceModifier>, items: Vec<On>| Tolerance {
        modifiers,
        items,
        ..position()
    };
    for word in ["EACH_RADIAL_ELEMENT", "EACH_ELEMENT", "INDIVIDUALLY"] {
        let ex = back(vec![of(
            vec![each(word)],
            vec![top.clone(), bottom.clone()],
        )]);
        let (_, e) = named(&ex, "POSITION_TOLERANCE")[0];
        let aspect = rid(&e.record("GEOMETRIC_TOLERANCE").unwrap()[3]);
        assert_eq!(kind(&ex, aspect), "COMPOSITE_GROUP_SHAPE_ASPECT", "{word}");
        let relations = named(&ex, "SHAPE_ASPECT_RELATIONSHIP");
        let parts = relations.iter().filter(|r| rid(&r.1.params()[2]) == aspect);
        assert_eq!(parts.count(), 2, "{word}");
    }
    let rule = |word: &str| PmiCause::ModifierRule { word: word.into() };
    let both = vec![each("EACH_RADIAL_ELEMENT"), each("INDIVIDUALLY")];
    let cases = [
        (of(both, vec![top.clone(), bottom]), "INDIVIDUALLY"),
        (of(vec![each("EACH_ELEMENT")], vec![top]), "EACH_ELEMENT"),
        (
            of(vec![ToleranceModifier::CircleA], vec![]),
            ToleranceModifier::CircleA.word(),
        ),
    ];
    for (t, word) in cases {
        assert_eq!(refused(t), rule(word));
    }
}

/// Elements of several faces that a modifier takes one by one stay the elements they are: written
/// as a group of one aspect for each, and read back so. A feature that is no group is one element.
#[test]
fn the_elements_a_modifier_takes_one_by_one_keep_their_faces() {
    let (b, _) = plain();
    let face = |k, v| on(0, Item::Face(plane(&b, k, v)));
    let items = vec![face(0, 0.0), face(0, 40.0), face(1, 0.0), face(1, 30.0)];
    let with = |word: &str, element_sizes| Tolerance {
        modifiers: vec![ToleranceModifier::of(word)],
        items: items.clone(),
        element_sizes,
        ..position()
    };
    let parts = |ex: &Exchange| -> Vec<usize> {
        let (_, e) = named(ex, "POSITION_TOLERANCE")[0];
        let aspect = rid(&e.record("GEOMETRIC_TOLERANCE").unwrap()[3]);
        let relations = named(ex, "SHAPE_ASPECT_RELATIONSHIP");
        let of = relations.iter().filter(|r| rid(&r.1.params()[2]) == aspect);
        let faces = |aspect| {
            let sets = named(ex, "ITEM_IDENTIFIED_REPRESENTATION_USAGE");
            let set = sets.iter().find(|u| rid(&u.1.params()[2]) == aspect);
            set.map_or(1, |u| match &u.1.params()[4] {
                Param::Typed { value, .. } => value.as_list().unwrap().len(),
                p => panic!("{p:?}"),
            })
        };
        of.map(|r| faces(rid(&r.1.params()[3]))).collect()
    };
    for word in ["EACH_RADIAL_ELEMENT", "EACH_ELEMENT", "INDIVIDUALLY"] {
        assert_eq!(parts(&back(vec![with(word, vec![2, 2])])), [2, 2]);
        assert_eq!(parts(&back(vec![with(word, vec![1, 3])])), [1, 3]);
        assert_eq!(parts(&back(vec![with(word, vec![])])), [1; 4]);
    }
    // One element of all, which is no group.
    assert_eq!(parts(&back(vec![with("EACH_RADIAL_ELEMENT", vec![4])])), []);
    let cause = refused(with("EACH_ELEMENT", vec![4]));
    assert_eq!(cause.name(), "step_pmi_modifier_rule");

    // A face that comes in as two is still of its element, and one that was an element is one.
    let split = |sizes| {
        let pmi = Pmi {
            tolerances: vec![with("EACH_ELEMENT", sizes)],
            ..Pmi::default()
        };
        let first = items[0].clone();
        let (split, left) =
            pmi.map(|i| -> Result<_, ()> { Ok(vec![i.clone(); if *i == first { 2 } else { 1 }]) });
        assert_eq!(left, vec![]);
        split.tolerances[0].element_sizes.clone()
    };
    assert_eq!(split(vec![2, 2]), [3, 2]);
    assert_eq!(split(vec![]), [2, 1, 1, 1]);

    // An element none of whose faces is kept is no element.
    let pmi = Pmi {
        tolerances: vec![with("EACH_ELEMENT", vec![2, 1, 1])],
        ..Pmi::default()
    };
    let first = &items[..2];
    let (kept, _) = pmi.map(|i| -> Result<_, ()> {
        Ok(if first.contains(i) {
            vec![]
        } else {
            vec![i.clone()]
        })
    });
    let kept = &kept.tolerances[0];
    assert_eq!((&*kept.items, kept.contradiction()), (&items[2..], None));

    // Elements of centres: a group of groups. One element of several would be a group whose
    // centres are an element each, so it is not written.
    let centre = |k, v| on(0, Item::CentreOf(vec![plane(&b, k, 0.0), plane(&b, k, v)]));
    let centres = |element_sizes| Tolerance {
        items: vec![centre(0, 40.0), centre(1, 30.0), centre(2, 10.0)],
        ..with("EACH_RADIAL_ELEMENT", element_sizes)
    };
    back(vec![centres(vec![2, 1]), centres(vec![])]);
    assert_eq!(refused(centres(vec![3])).name(), "step_pmi_modifier_rule");
}

/// Two elements of a group that share a face each have it, in the record and written again. Without
/// a modifier that takes them one by one the feature has each face once.
#[test]
fn elements_that_share_a_face_each_have_it() {
    let group = "#60=COMPOSITE_GROUP_SHAPE_ASPECT('','multiple elements',#1,.T.);
#61=SHAPE_ASPECT_RELATIONSHIP('',$,#60,#20);
#62=SHAPE_ASPECT_RELATIONSHIP('',$,#60,#63);
#63=COMPOSITE_SHAPE_ASPECT('',$,#1,.T.);
#64=SHAPE_ASPECT_RELATIONSHIP('',$,#63,#22);
#65=SHAPE_ASPECT_RELATIONSHIP('',$,#63,#30);\n";
    let read = |modifier: &str, more: &str| {
        let more = format!(
            "{group}{more}#66=(FLATNESS_TOLERANCE()GEOMETRIC_TOLERANCE('','',#40,#60)\
GEOMETRIC_TOLERANCE_WITH_MODIFIERS((.{modifier}.)));"
        );
        let got = changed("", "", &more);
        assert_eq!(got.skipped, vec![]);
        let tolerances = &got.parts[0].pmi.tolerances;
        let t = tolerances.iter().find(|t| t.items.len() >= 3).unwrap();
        assert_eq!(got.partial, vec![]);
        (t.items.clone(), t.element_sizes.clone())
    };
    let faces = |ids: &[u64]| -> Vec<_> { ids.iter().map(|id| FileItem::Face(*id)).collect() };
    let three = faces(&[11, 12, 13]);
    assert_eq!(read("EACH_ELEMENT", ""), (three.clone(), vec![1, 2]));
    assert_eq!(read("FREE_STATE", ""), (three.clone(), vec![]));
    let shared = "#67=SHAPE_ASPECT_RELATIONSHIP('',$,#63,#20);\n";
    let each = (faces(&[11, 12, 13, 11]), vec![1, 3]);
    assert_eq!(read("EACH_ELEMENT", shared), each);
    assert_eq!(read("FREE_STATE", shared), (three, vec![]));

    let (b, top) = plain();
    let side = on(0, Item::Face(plane(&b, 0, 0.0)));
    back(vec![Tolerance {
        modifiers: vec![ToleranceModifier::of("EACH_ELEMENT")],
        items: vec![top.clone(), side.clone(), top],
        element_sizes: vec![1, 2],
        ..position()
    }]);
}

/// A plane a zone lies by is beside the representation of a body: on a part without one the
/// tolerance is left out, and the file is written. A body without a face has none either.
#[test]
fn an_affected_plane_on_a_part_without_a_body_is_left_out() {
    let (b, _) = plain();
    let far = block([100.0, 0.0, 0.0], [10.0; 3]);
    let nothing = run(|cx| boolean(&b, &far, BooleanOp::Intersect, cx))
        .unwrap()
        .body;
    assert_eq!(nothing.faces().count(), 0);
    let all_over = |affected_planes| Tolerance {
        items: vec![],
        affected_planes,
        ..position()
    };
    let part = |name, bodies, children, pmi| Part {
        name,
        part_number: "",
        revision: "",
        bodies,
        children,
        pmi,
        ..Part::default()
    };
    let child = Child::new(1, at([0.0; 3]));
    let pmi = pmi_of(vec![
        all_over(vec![AffectedPlane::Line {
            from: [0.0; 3],
            to: [1.0, 0.0, 0.0],
        }]),
        all_over(vec![]),
    ]);
    for bodies in [vec![], vec![Body::new("Nothing", &nothing)]] {
        let parts = [
            part("Root", bodies, vec![child.clone()], pmi.clone()),
            part(
                "Block",
                vec![Body::new("Block", &b)],
                vec![],
                Pmi::default(),
            ),
        ];
        let opts = WriteOptions::default().without_validation();
        let w = run(|cx| write(&parts, 0, &opts, cx)).unwrap();
        let left: Vec<_> = w.omitted.iter().map(|o| format!("{o:?}")).collect();
        assert_eq!(left.len(), 1, "{left:?}");
        assert!(left[0].contains("NoItems"), "{left:?}");
        let ex = &w.into_parts().0.exchange;
        assert_eq!(named(ex, "POSITION_TOLERANCE").len(), 1);
    }
}

/// Of a tolerance that is not read, a zone of no one width is said by its form's name.
#[test]
fn the_tapered_zone_of_a_skipped_tolerance_is_said() {
    for name in [
        Zone::NonUniform,
        Zone::BetweenNonEquidistantLines,
        Zone::BetweenNonEquidistantPlanes,
    ] {
        let form = format!("'{}'", name.name().unwrap());
        // On a feature without items.
        let got = changed(
            "'cylindrical or circular'",
            &form,
            "#60=FLATNESS_TOLERANCE('','',#40,#24);
#61=TOLERANCE_ZONE('',$,#1,.F.,(#60),#44);",
        );
        let skipped = got.skipped.iter().find(|s| s.entity == 60).unwrap();
        assert_eq!(skipped.lost, [Loss::NonUniformZone], "{form}");
        assert_eq!(got.partial, vec![], "{form}");
    }
}

/// Parts of one file whose datums have the same letters, each on another face, with other
/// modifiers and with the same ones: every frame is on its own part's datum system, compartment
/// and datum, in the file's graph and as read back.
#[test]
fn parts_with_the_same_datum_letters_keep_their_own_datum_systems() {
    let (b, top) = plain();
    let free = vec![DatumModifier::MaximumMaterial, DatumModifier::FreeState];
    let cases = [
        (
            "P1",
            plane(&b, 2, 0.0),
            vec![DatumModifier::MaximumMaterial],
        ),
        ("P2", plane(&b, 0, 0.0), free),
        (
            "P3",
            plane(&b, 1, 0.0),
            vec![DatumModifier::MaximumMaterial],
        ),
    ];
    let mut parts = vec![Part {
        name: "Root",
        part_number: "",
        revision: "",
        bodies: vec![],
        children: (1..=cases.len())
            .map(|part| Child::new(part, at([50.0 * part as f64, 0.0, 0.0])))
            .collect(),
        pmi: Pmi::default(),
        ..Part::default()
    }];
    for (name, datum, modifiers) in &cases {
        let reference = DatumRef {
            modifiers: modifiers.clone(),
            ..DatumRef::new("A")
        };
        parts.push(Part {
            name,
            part_number: "",
            revision: "",
            bodies: vec![Body::new("Block", &b)],
            children: vec![],
            pmi: Pmi {
                datums: vec![Datum {
                    letters: "A".into(),
                    items: vec![on(0, Item::Face(*datum))],
                }],
                tolerances: vec![Tolerance {
                    name: (*name).into(),
                    datums: vec![reference.into()],
                    ..Tolerance::new(ToleranceKind::Perpendicularity, 0.1, vec![top.clone()])
                }],
                ..Pmi::default()
            },
            ..Part::default()
        });
    }
    let opts = WriteOptions::default().without_validation();
    let w = run(|cx| write(&parts, 0, &opts, cx)).unwrap();
    let (ex, _) = read_back(&w.clone().into_parts().0.text);
    let names: Vec<_> = named(&ex, "DATUM_SYSTEM")
        .iter()
        .map(|s| s.1.params()[0].as_str().unwrap())
        .collect();
    assert_eq!(names, ["A(M)", "A(M)(FREE_STATE)", "A(M)"]);

    let got = read_pmi(&ex);
    assert_eq!((&got.skipped, &got.partial), (&vec![], &vec![]));
    assert_eq!(got.parts.len(), cases.len());
    let mut systems = BTreeSet::new();
    for (k, (name, face, modifiers)) in cases.iter().enumerate() {
        let part = got.parts.iter().find(|p| p.pmi.tolerances[0].name == *name);
        let part = part.unwrap();
        let (own, named_by) = (part.ids.datums[0], &part.ids.tolerances[0].datums);
        let ([datum], [t]) = (part.pmi.datums.as_slice(), part.pmi.tolerances.as_slice()) else {
            panic!("{name}: {:?}", part.pmi)
        };
        let id = w.faces[k + 1][0].iter().find(|x| x.0 == *face).unwrap().1;
        assert_eq!(datum.items, [FileItem::Face(id)], "{name}");
        let [reference] = t.datums[0].references.as_slice() else {
            panic!("{name}: {:?}", t.datums)
        };
        assert_eq!(&reference.modifiers, modifiers, "{name}");
        assert_eq!(named_by, &[own], "{name}");
        // From the tolerance to its datum, every shape aspect is of this part's shape.
        let tolerance = named(&ex, "PERPENDICULARITY_TOLERANCE")
            .into_iter()
            .find(|t| t.1.params()[0].as_str() == Some(*name))
            .unwrap()
            .1;
        let system = rid(&tolerance.params()[4].as_list().unwrap()[0]);
        assert!(systems.insert(system), "{name} shares a datum system");
        let compartment = rid(&get(&ex, system).params()[4].as_list().unwrap()[0]);
        let of = rid(&get(&ex, compartment).params()[4]);
        assert_eq!(of, own, "{name}");
        for aspect in [rid(&tolerance.params()[3]), system, compartment, of] {
            assert_eq!(rid(&get(&ex, aspect).params()[2]), part.shape, "{name}");
        }
    }
}

/// The names edition 1's `tolerance_zone_form_name_constraint` lists.
const TEN: [&str; 10] = [
    "within a circle",
    "between two concentric circles",
    "between two equidistant curves",
    "within a cylinder",
    "between two coaxial cylinders",
    "between two equidistant surfaces",
    "non uniform",
    "cylindrical or circular",
    "spherical",
    "unknown",
];

/// Each zone form of RP 4.1 Table 13, and two of another name. `symmetrical to` is in no edition's
/// list of forms: the schema has it as a kind of `DIRECTED_TOLERANCE_ZONE`.
#[test]
fn every_zone_form_writes_and_reads_back() {
    let table = Zone::table();
    let names: BTreeSet<&str> = table.iter().filter_map(Zone::name).collect();
    assert_eq!((table.len(), names.len()), (19, 19));
    let diameters = table.iter().filter(|z| z.is_diameter()).count();
    let spheres = table.iter().filter(|z| z.is_spherical_diameter()).count();
    assert_eq!((diameters, spheres), (3, 2));
    let others = ["some other", "symmetrical to"];
    let named_so = others.map(|name| Zone::Named(name.into()));
    for zone in table.into_iter().chain(named_so) {
        let name = zone.name().unwrap().to_owned();
        let ex = back(vec![Tolerance { zone, ..position() }]);
        let form = named(&ex, "TOLERANCE_ZONE_FORM")[0].1;
        assert_eq!(form.params()[0].as_str(), Some(name.as_str()));
        // Edition 1's rule of the names has ten of the table; no edition's has another name.
        let first = if TEN.contains(&name.as_str()) || others.contains(&name.as_str()) {
            Ap242Edition::First
        } else {
            Ap242Edition::Second
        };
        assert_eq!(edition(&ex), first, "{name}");
    }
}

/// A system on the zone can name the same datum as the frame with a different modifier.
fn directed(direction: ZoneDirection) -> Tolerance<On> {
    Tolerance {
        datums: vec![to("A", None)],
        zone_with_datum: Some(ZoneWithDatum {
            direction,
            datums: vec![to("A", Some(Material::Maximum))],
        }),
        ..position()
    }
}

#[test]
fn direction_and_orientation_take_their_own_system_and_edition() {
    use Ap242Edition::{Fourth, Second};
    use ZoneDirection as D;
    for (direction, first) in [
        (D::DirectedParallel, Second),
        (D::DirectedPerpendicular, Second),
        (D::Including, Second),
        (D::SymmetricalTo, Fourth),
        (D::DirectedAngular, Fourth),
        (D::OrientedParallel, Second),
        (D::OrientedPerpendicular, Second),
        (D::OrientedAngular(0.625), Second),
    ] {
        let ex = back(vec![directed(direction)]);
        assert_eq!(edition(&ex), first);
        assert_eq!(named(&ex, "DATUM_SYSTEM").len(), 2);
        let read = read_pmi(&ex);
        let part = &read.parts[0];
        let datum = part.ids.datums[0];
        assert_eq!(part.ids.tolerances[0].datums, [datum, datum]);
    }
}

/// The zone keeps the modifier of the pair separate from the modifier of B.
#[test]
fn a_directed_zone_can_reference_a_common_datum() {
    let (b, _) = plain();
    let datum = |letters: &str, k| Datum {
        letters: letters.into(),
        items: vec![on(0, Item::Face(plane(&b, k, 0.0)))],
    };
    let mut t = directed(ZoneDirection::Including);
    let common = Compartment {
        references: vec![DatumRef::new("A"), one("B", Some(Material::Least))],
        modifiers: vec![DatumModifier::MaximumMaterial],
    };
    t.zone_with_datum.as_mut().unwrap().datums = vec![common];
    let pmi = Pmi {
        datums: vec![datum("A", 0), datum("B", 1)],
        ..pmi_of(vec![t])
    };
    let ex = returned(&b, &pmi);
    let got = read_pmi(&ex);
    let ids = &got.parts[0].ids;
    let (a, b) = (ids.datums[0], ids.datums[1]);
    assert_eq!(ids.tolerances[0].datums, [a, a, b]);
}

/// A zone's datum is a real dependency even when the frame has no datum of its own.
#[test]
fn a_missing_zone_datum_or_an_earlier_edition_excludes_the_whole_frame() {
    let (b, top) = plain();
    let mut t = directed(ZoneDirection::SymmetricalTo);
    t.datums.clear();
    assert_eq!(
        refused(t.clone()),
        PmiCause::UnknownDatum {
            letters: "A".into()
        }
    );
    let pmi = Pmi {
        datums: vec![Datum {
            letters: "A".into(),
            items: vec![top],
        }],
        ..pmi_of(vec![t])
    };
    let opts = WriteOptions::default().in_edition(Ap242Edition::Third);
    let w = export_by(&[b], pmi, opts).unwrap();
    let first = Ap242Edition::Fourth;
    let left = Omitted::Pmi {
        record: Record::Tolerance(0),
        cause: PmiCause::Edition { first },
    };
    assert_eq!(w.omitted, [(0, left)]);
    assert!(named(&w.into_parts().0.exchange, "POSITION_TOLERANCE").is_empty());
}

const PLAIN_ZONE: &str = "TOLERANCE_ZONE('',$,#1,.F.,(#43),#44)";
const ANGLE: &str = "#60=(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT(.MILLI.,.RADIAN.));
#61=PLANE_ANGLE_MEASURE_WITH_UNIT(PLANE_ANGLE_MEASURE(125.),#60);";

/// The four inherited shape attributes, two zone attributes and one datum system precede
/// the orientation in a simple instance. A complex one carries each in its own record.
#[test]
fn an_oriented_zone_uses_the_stated_angle_unit_and_requires_the_right_attributes() {
    let simple = "ORIENTED_TOLERANCE_ZONE('',$,#1,.F.,(#43),#44,#42,.ANGULAR.,#61)";
    let complex = "(ORIENTED_TOLERANCE_ZONE(.ANGULAR.,#61)SHAPE_ASPECT('',$,#1,.F.)\
        TOLERANCE_ZONE((#43),#44)TOLERANCE_ZONE_WITH_DATUM(#42))";
    for zone in [simple, complex] {
        let got = changed(PLAIN_ZONE, zone, ANGLE);
        assert!(got.partial.is_empty(), "{:?}", got.partial);
        let t = &got.parts[0].pmi.tolerances[0];
        let z = t.zone_with_datum.as_ref().unwrap();
        assert_eq!(z.direction, ZoneDirection::OrientedAngular(0.125));
        assert_eq!(z.datums, t.datums);
    }
    let wrong = ANGLE.replace("PLANE_ANGLE_MEASURE_WITH_UNIT", "LENGTH_MEASURE_WITH_UNIT");
    let got = changed(PLAIN_ZONE, simple, &wrong);
    assert!(got.parts[0].pmi.tolerances[0].zone_with_datum.is_none());
    assert_eq!(got.partial.len(), 1);
    for (old, new) in [
        ("#61", "$"),
        ("#61", "#6"),
        ("#42", "#32"),
        ("#42", "$"),
        (".ANGULAR.", ".PARALLEL."),
        (".ANGULAR.", ".OTHER."),
    ] {
        let got = changed(PLAIN_ZONE, &simple.replace(old, new), ANGLE);
        assert!(got.parts[0].pmi.tolerances[0].zone_with_datum.is_none());
        assert_eq!(got.partial.len(), 1);
        let loss = Loss::Entity("ORIENTED_TOLERANCE_ZONE".into());
        assert_eq!(got.partial[0].lost, loss);
    }
}

#[test]
fn runout_keeps_both_reference_features_in_order_and_an_absolute_angle() {
    let (b, top) = plain();
    let bottom = on(0, Item::Face(plane(&b, 2, 0.0)));
    let t = Tolerance {
        kind: ToleranceKind::CircularRunout,
        datums: vec![to("A", None)],
        zone: Zone::BetweenConcentricCircles,
        runout: vec![
            Runout {
                angle_rad: 0.25,
                reference: Some(RunoutReference {
                    name: "direction".into(),
                    description: Some("top to bottom".into()),
                    relating: vec![top],
                    related: vec![bottom],
                }),
            },
            Runout {
                angle_rad: 0.0,
                reference: None,
            },
        ],
        ..position()
    };
    let ex = back(vec![t.clone()]);
    assert_eq!(edition(&ex), Ap242Edition::First);
    assert_eq!(named(&ex, "RUNOUT_ZONE_DEFINITION").len(), 2);
    assert_eq!(named(&ex, "RUNOUT_ZONE_ORIENTATION").len(), 1);
    let kind = "RUNOUT_ZONE_ORIENTATION_REFERENCE_DIRECTION";
    assert_eq!(named(&ex, kind).len(), 1);
    let mut invalid = t;
    invalid.runout[0].angle_rad = f64::INFINITY;
    assert_eq!(invalid.contradiction(), Some(Contradiction::ZoneAngle));
    invalid.runout[0].angle_rad = 0.25;
    invalid.runout[0]
        .reference
        .as_mut()
        .unwrap()
        .related
        .clear();
    assert_eq!(refused(invalid), PmiCause::NoItems);
}

#[test]
fn runout_never_loses_its_reference_or_takes_a_length_as_an_angle() {
    let relative = "RUNOUT_ZONE_ORIENTATION_REFERENCE_DIRECTION";
    let simple = format!("{relative}(#61,#64)");
    let complex = format!("(RUNOUT_ZONE_ORIENTATION(#61){relative}(#64))");
    let read = |orientation: &str, related: u64| {
        let more = format!(
            "{ANGLE}
#62=(RUNOUT_ZONE_DEFINITION(#63)TOLERANCE_ZONE_DEFINITION(#45,()));
#63={orientation};
#64=SHAPE_ASPECT_RELATIONSHIP('from',$,#20,#{related});"
        );
        changed("", "", &more)
    };
    for orientation in [&simple, &complex] {
        let got = read(orientation, 22);
        assert!(got.partial.is_empty(), "{:?}", got.partial);
        let frame = &got.parts[0].pmi.tolerances[0];
        let [r] = frame.runout.as_slice() else {
            panic!("{orientation}");
        };
        assert_eq!(r.angle_rad, 0.125);
        let reference = r.reference.as_ref().unwrap();
        assert_eq!(reference.relating, [FileItem::Face(11)]);
        assert_eq!(reference.related, [FileItem::Face(12)]);
        assert_eq!(reference.description, None);
    }
    for got in [
        read(&simple, 24),
        read(&complex, 999),
        read("RUNOUT_ZONE_ORIENTATION(#6)", 22),
        read("RUNOUT_ZONE_ORIENTATION_REFERENCE_DIRECTION(#61,$)", 22),
    ] {
        assert!(got.parts[0].pmi.tolerances[0].runout.is_empty());
        assert_eq!(got.partial.len(), 1);
        assert_eq!(got.partial[0].entity, 43);
        let loss = Loss::Entity("RUNOUT_ZONE_DEFINITION".into());
        assert_eq!(got.partial[0].lost, loss);
    }
}

/// A composite's components are what it has a relationship to, but not the second end of the
/// direction a runout is measured from: that would be a part of the first.
#[test]
fn a_runouts_direction_adds_nothing_to_the_group_it_starts_from() {
    let (b, top) = plain();
    let centre = |k, v| on(0, Item::CentreOf(vec![plane(&b, k, 0.0), plane(&b, k, v)]));
    let centres = vec![centre(0, 40.0), centre(1, 30.0)];
    let faces = vec![top.clone(), on(0, Item::Face(plane(&b, 0, 0.0)))];
    let with = |relating, related| Tolerance {
        runout: vec![Runout {
            angle_rad: 0.5,
            reference: Some(RunoutReference {
                name: String::new(),
                description: None,
                relating,
                related,
            }),
        }],
        ..position()
    };
    let bottom = on(0, Item::Face(plane(&b, 2, 0.0)));
    back(vec![
        with(vec![top.clone()], centres.clone()),
        with(centres, vec![top]),
        with(faces, vec![bottom]),
    ]);

    // Faces 11 and 13 as a set, as a group, and as the group a tolerance is on.
    let set = "#65=SHAPE_ASPECT('',$,#1,.T.);
#66=ITEM_IDENTIFIED_REPRESENTATION_USAGE('','',#65,#10,SET_REPRESENTATION_ITEM((#11,#13)));";
    let group = "#65=COMPOSITE_GROUP_SHAPE_ASPECT('','multiple elements',#1,.T.);
#66=SHAPE_ASPECT_RELATIONSHIP('',$,#65,#20);
#67=SHAPE_ASPECT_RELATIONSHIP('',$,#65,#30);
#68=FLATNESS_TOLERANCE('on the group','',#40,#65);";
    for feature in [set, group] {
        let more = format!(
            "{ANGLE}
#62=RUNOUT_ZONE_DEFINITION(#45,(),#63);
#63=RUNOUT_ZONE_ORIENTATION_REFERENCE_DIRECTION(#61,#64);
#64=SHAPE_ASPECT_RELATIONSHIP('',$,#65,#22);\n{feature}"
        );
        let got = changed("", "", &more);
        assert_eq!((&got.skipped, &got.partial), (&vec![], &vec![]));
        let tolerances = &got.parts[0].pmi.tolerances;
        let reference = tolerances[0].runout[0].reference.as_ref().unwrap();
        let first = [FileItem::Face(11), FileItem::Face(13)];
        assert_eq!(reference.relating, first, "{feature}");
        assert_eq!(reference.related, [FileItem::Face(12)], "{feature}");
        if let Some(t) = tolerances.iter().find(|t| t.name == "on the group") {
            assert_eq!(t.items, first);
        }
    }
}

/// Two parts, and one zone for a tolerance of each: the runout is held by the tolerance of the
/// part its two ends are of, whichever the zone says it is of, and is a loss for the other.
#[test]
fn a_runouts_reference_is_of_the_tolerances_own_part() {
    for of_zone in [1, 70] {
        let zone = PLAIN_ZONE
            .replace("#1,", &format!("#{of_zone},"))
            .replace("(#43)", "(#43,#76)");
        let more = format!(
            "{ANGLE}
#62=RUNOUT_ZONE_DEFINITION(#45,(),#63);
#63=RUNOUT_ZONE_ORIENTATION_REFERENCE_DIRECTION(#61,#64);
#64=SHAPE_ASPECT_RELATIONSHIP('',$,#72,#74);
#65=RUNOUT_ZONE_DEFINITION(#45,(),#66);
#66=RUNOUT_ZONE_ORIENTATION(#61);
#70=PRODUCT_DEFINITION_SHAPE('','',#9901);
#9901=PRODUCT_DEFINITION('','',$,$);
#71=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#78,#79),$);
#72=SHAPE_ASPECT('',$,#70,.T.);
#73=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#72,#71,#78);
#74=SHAPE_ASPECT('',$,#70,.T.);
#75=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#74,#71,#79);
#76=FLATNESS_TOLERANCE('B','',#40,#72);
#78=ADVANCED_FACE('',(),$,.T.);
#79=ADVANCED_FACE('',(),$,.T.);"
        );
        let got = changed(PLAIN_ZONE, &zone, &more);
        assert_eq!(got.skipped, vec![]);
        let of = |entity: u64| {
            let parts = got.parts.iter();
            let mut all = parts.flat_map(|p| p.ids.tolerances.iter().zip(&p.pmi.tolerances));
            all.find(|t| t.0.entity == entity).unwrap().1
        };
        // The angle without a reference is everyone's.
        assert_eq!(of(43).runout.len(), 1, "zone of #{of_zone}");
        assert!(of(43).runout[0].reference.is_none());
        let [measured, plain] = &of(76).runout[..] else {
            panic!("{:?}", of(76));
        };
        let reference = measured.reference.as_ref().unwrap();
        assert_eq!(reference.relating, [FileItem::Face(78)]);
        assert_eq!(reference.related, [FileItem::Face(79)]);
        assert!(plain.reference.is_none());
        let [p] = &got.partial[..] else {
            panic!("{:?}", got.partial);
        };
        assert_eq!(p.entity, 43);
        assert_eq!(p.lost, Loss::Entity("RUNOUT_ZONE_DEFINITION".into()));
    }
}

/// An end is an aspect of the tolerance's part and leads to a face of another: by a member of its
/// group that is of that part, by a usage in that part's representation, or by what a centre
/// derives from. Neither half the group nor the angle alone is held, whichever end it is; a group
/// of the part's own is.
#[test]
fn a_runouts_end_with_a_face_of_another_part_is_said() {
    let group = |member: &str| {
        format!(
            "#65=COMPOSITE_GROUP_SHAPE_ASPECT('','multiple elements',#1,.T.);
#66=SHAPE_ASPECT_RELATIONSHIP('',$,#65,#20);
#67=SHAPE_ASPECT_RELATIONSHIP('',$,#65,{member});"
        )
    };
    let centre = "#65=CENTRE_OF_SYMMETRY('',$,#1,.F.);
#66=SHAPE_ASPECT_DERIVING_RELATIONSHIP('',$,#65,#20);
#67=SHAPE_ASPECT_DERIVING_RELATIONSHIP('',$,#65,#72);";
    let member = |of: u64| {
        format!(
            "#72=SHAPE_ASPECT('',$,#{of},.T.);
#73=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#72,#71,#78);"
        )
    };
    let read = |ends: &str, feature: &str| {
        changed(
            "",
            "",
            &format!(
                "{ANGLE}
#62=RUNOUT_ZONE_DEFINITION(#45,(),#63);
#63=RUNOUT_ZONE_ORIENTATION_REFERENCE_DIRECTION(#61,#64);
#64=SHAPE_ASPECT_RELATIONSHIP('',$,{ends});
#70=PRODUCT_DEFINITION_SHAPE('','',#9901);
#9901=PRODUCT_DEFINITION('','',$,$);
#71=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#78),$);
#78=ADVANCED_FACE('',(),$,.T.);
#80=SHAPE_DEFINITION_REPRESENTATION(#1,#10);
#81=SHAPE_DEFINITION_REPRESENTATION(#70,#71);
{feature}"
            ),
        )
    };
    let set = [FileItem::Face(11), FileItem::Face(13)];
    let one = [FileItem::Face(12)];
    for (ends, first, second) in [("#65,#22", &set[..], &one[..]), ("#22,#65", &one, &set)] {
        let got = read(ends, &group("#30"));
        assert_eq!((&got.skipped, &got.partial), (&vec![], &vec![]));
        let reference = got.parts[0].pmi.tolerances[0].runout[0].reference.as_ref();
        let reference = reference.unwrap();
        assert_eq!((&*reference.relating, &*reference.related), (first, second));
        let got = read(ends, &centre.replace("#72", "#30"));
        assert_eq!((&got.skipped, &got.partial), (&vec![], &vec![]));
        let [runout] = &got.parts[0].pmi.tolerances[0].runout[..] else {
            panic!("{ends}: {:?}", got.parts[0].pmi.tolerances[0].runout);
        };
        let reference = runout.reference.as_ref().unwrap();
        let of_both = [FileItem::CentreOf(vec![11, 13])];
        let (first, second) = if ends == "#65,#22" {
            (&of_both[..], &one[..])
        } else {
            (&one[..], &of_both[..])
        };
        assert_eq!((&*reference.relating, &*reference.related), (first, second));

        for of in [70, 1] {
            for feature in [&group("#72"), centre] {
                let what = format!("{ends}, #72 of #{of}: {feature}");
                let got = read(ends, &format!("{feature}\n{}", member(of)));
                assert_eq!(got.skipped, vec![], "{what}");
                assert!(got.parts[0].pmi.tolerances[0].runout.is_empty(), "{what}");
                let [p] = &got.partial[..] else {
                    panic!("{what}: {:?}", got.partial);
                };
                assert_eq!(p.entity, 43);
                assert_eq!(p.lost, Loss::Entity("RUNOUT_ZONE_DEFINITION".into()));
            }
        }
    }
}

/// The reader takes 64 definitions of a zone, of all kinds together: 63 projections and a runout
/// come back, one projection more is refused before anything is written, or listed.
#[test]
fn a_zone_with_more_definitions_than_are_read_is_not_written() {
    let with = |projections, planes, non_uniform| {
        let projection = Projection {
            length_mm: 25.0,
            offset_mm: Some(2.5),
            from: vec![],
        };
        let plane = AffectedPlane::Line {
            from: [0.0, 0.0, 0.0],
            to: [0.0, 0.0, 1.0],
        };
        Tolerance {
            zone: if non_uniform {
                Zone::NonUniform
            } else {
                Zone::Diameter
            },
            non_uniform,
            projected: vec![projection; projections],
            runout: vec![Runout {
                angle_rad: 0.5,
                reference: None,
            }],
            affected_planes: vec![plane; planes],
            ..position()
        }
    };
    back(vec![with(63, 64, false), with(62, 0, true)]);
    for (t, count) in [
        (with(64, 0, false), 65),
        (with(63, 0, true), 65),
        (with(0, 65, false), 65),
    ] {
        let cause = PmiCause::TooManyZoneDefinitions { count };
        assert_eq!(refused(t.clone()), cause);
        let w = export_by(&[plain().0], pmi_of(vec![t]), WriteOptions::default()).unwrap();
        let record = Record::Tolerance(0);
        assert!(w.omitted.contains(&(0, Omitted::Pmi { record, cause })));
        assert!(named(&w.into_parts().0.exchange, "POSITION_TOLERANCE").is_empty());
    }
}

/// An offset of 0.0025 m beside a length of 25 mm.
#[test]
fn a_projections_positive_offset_is_in_its_own_unit() {
    let more = "#60=PROJECTED_ZONE_DEFINITION_WITH_OFFSET(#45,(),#22,#6,#61);
#61=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(0.0025),#62);
#62=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT($,.METRE.));";
    let got = changed("", "", more);
    assert_eq!((&got.skipped, &got.partial), (&vec![], &vec![]));
    let p = &got.parts[0].pmi.tolerances[0].projected[0];
    assert_eq!((p.length_mm, p.offset_mm), (25.0, Some(2.5)));
}

/// A relationship or an orientation that is of one more kind says more than the record holds.
#[test]
fn a_runouts_reference_of_another_kind_is_said() {
    let relation = "SHAPE_ASPECT_RELATIONSHIP('',$,#20,#22)";
    let orientation = "RUNOUT_ZONE_ORIENTATION(#61)";
    let reference = "RUNOUT_ZONE_ORIENTATION_REFERENCE_DIRECTION(#64)";
    let read = |relation: &str, orientation: &str| {
        let more = format!(
            "{ANGLE}
#62=RUNOUT_ZONE_DEFINITION(#45,(),#63);
#63=({orientation});
#64=({relation});"
        );
        let got = changed("", "", &more);
        (
            got.parts[0].pmi.tolerances[0].runout.len(),
            got.partial.len(),
        )
    };
    let both = format!("{orientation}{reference}");
    assert_eq!(read(relation, &both), (1, 0));
    let located = format!("DIMENSIONAL_LOCATION(){relation}");
    assert_eq!(read(&located, &both).0, 0);
    assert_eq!(read(relation, &format!("OTHER(){both}")), (0, 1));
}

/// The zone has three datums of its own, in another order than the frame's, and the strict
/// writer refuses the file whose edition has no such zone.
#[test]
fn a_zones_three_datums_keep_their_order() {
    let (b, _) = plain();
    let datum = |letters: &str, k| Datum {
        letters: letters.into(),
        items: vec![on(0, Item::Face(plane(&b, k, 0.0)))],
    };
    let mut t = directed(ZoneDirection::OrientedAngular(-0.25));
    t.datums = vec![to("A", None), to("B", None), to("C", None)];
    let own = vec![to("C", None), to("A", Some(Material::Least)), to("B", None)];
    t.zone_with_datum.as_mut().unwrap().datums = own;
    let pmi = Pmi {
        datums: vec![datum("A", 2), datum("B", 1), datum("C", 0)],
        ..pmi_of(vec![t])
    };
    let read = read_pmi(&returned(&b, &pmi));
    let ids = &read.parts[0].ids;
    let [a, second, c] = ids.datums[..] else {
        panic!("{ids:?}");
    };
    assert_eq!(ids.tolerances[0].datums, [a, second, c, c, a, second]);

    let strict = WriteOptions::default()
        .in_edition(Ap242Edition::First)
        .refusing_unwritable();
    let first = Ap242Edition::Second;
    match export_by(&[b], pmi, strict) {
        Err(WriteError::Pmi { cause, .. }) => assert_eq!(cause, PmiCause::Edition { first }),
        other => panic!("{:?}", other.map(|_| ())),
    }
}

/// Angles in degrees and an offset in inches beside a length in millimetres.
#[test]
fn a_zones_measures_are_each_in_their_own_unit() {
    let more = "#60=(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.));
#61=PLANE_ANGLE_MEASURE_WITH_UNIT(PLANE_ANGLE_MEASURE(0.0174532925199433),#60);
#62=(CONVERSION_BASED_UNIT('DEGREE',#61)NAMED_UNIT(*)PLANE_ANGLE_UNIT());
#63=PLANE_ANGLE_MEASURE_WITH_UNIT(PLANE_ANGLE_MEASURE(-30.),#62);
#64=RUNOUT_ZONE_DEFINITION(#45,(),#65);
#65=RUNOUT_ZONE_ORIENTATION(#63);
#66=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#5);
#67=(CONVERSION_BASED_UNIT('INCH',#66)LENGTH_UNIT()NAMED_UNIT(*));
#68=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(-0.5),#67);
#69=PROJECTED_ZONE_DEFINITION_WITH_OFFSET(#45,(),#22,#6,#68);";
    let zone = "ORIENTED_TOLERANCE_ZONE('',$,#1,.F.,(#43),#44,#42,.ANGULAR.,#63)";
    let got = changed(PLAIN_ZONE, zone, more);
    assert_eq!((got.skipped, got.partial), (vec![], vec![]));
    let t = &got.parts[0].pmi.tolerances[0];
    let Some(ZoneDirection::OrientedAngular(angle)) =
        t.zone_with_datum.as_ref().map(|z| z.direction)
    else {
        panic!("{t:?}");
    };
    // The degree is given to 15 digits.
    let want = -std::f64::consts::FRAC_PI_6;
    assert!((angle - want).abs() < 1e-14, "{angle}");
    assert_eq!(t.runout[0].angle_rad, angle);
    let p = &t.projected[0];
    assert!((p.offset_mm.unwrap() + 12.7).abs() < 1e-14);
    assert_eq!(p.length_mm, 25.0);
}

/// Runout references on one feature of many faces, for many tolerances, and one on a feature that
/// leads back to itself: what is held stays within the read's room, and the rest is said.
#[test]
fn the_runouts_many_tolerances_share_are_within_the_room_of_the_file() {
    const TOLERANCES: usize = 100;
    const RUNOUTS: usize = 32;
    const FACES: usize = 150;
    let list = |ids: std::ops::Range<usize>| {
        let ids: Vec<String> = ids.map(|id| format!("#{id}")).collect();
        ids.join(",")
    };
    let mut more: Vec<String> = (1000..1000 + TOLERANCES)
        .map(|id| format!("#{id}=FLATNESS_TOLERANCE('','',#40,#22);"))
        .collect();
    more.extend((2000..2000 + FACES).map(|id| format!("#{id}=ADVANCED_FACE('',(),$,.T.);")));
    more.push(ANGLE.into());
    more.push("#62=SHAPE_ASPECT('',$,#1,.T.);".into());
    more.push(format!(
        "#63=ITEM_IDENTIFIED_REPRESENTATION_USAGE('','',#62,#10,SET_REPRESENTATION_ITEM(({})));",
        list(2000..2000 + FACES)
    ));
    more.push("#64=SHAPE_ASPECT_RELATIONSHIP('',$,#62,#62);".into());
    more.push("#65=RUNOUT_ZONE_ORIENTATION_REFERENCE_DIRECTION(#61,#64);".into());
    more.extend(
        (3000..3000 + RUNOUTS).map(|id| format!("#{id}=RUNOUT_ZONE_DEFINITION(#45,(),#65);")),
    );
    let on = format!("(#43,{}),#44", list(1000..1000 + TOLERANCES));
    let got = changed("(#43),#44", &on, &more.join("\n"));
    assert_eq!(got.skipped, vec![]);
    let tolerances = &got.parts[0].pmi.tolerances;
    let references = tolerances.iter().flat_map(|t| &t.runout);
    let ends = references.filter_map(|r| r.reference.as_ref());
    let held: usize = ends.map(|d| d.relating.len() + d.related.len()).sum();
    let room = 16 * (more.len() + 60 + 1024);
    assert!(0 < held && held <= room, "{held} of {room}");
    for (t, id) in tolerances.iter().zip(&got.parts[0].ids.tolerances) {
        let said = got.partial.iter().any(|p| p.entity == id.entity);
        let whole = t.runout.len() == RUNOUTS || id.entity == 46;
        assert!(whole || said, "#{}", id.entity);
    }

    let looped = "#62=RUNOUT_ZONE_DEFINITION(#45,(),#63);
#63=RUNOUT_ZONE_ORIENTATION_REFERENCE_DIRECTION(#61,#64);
#64=SHAPE_ASPECT_RELATIONSHIP('',$,#20,#65);
#65=COMPOSITE_GROUP_SHAPE_ASPECT('',$,#1,.T.);
#66=SHAPE_ASPECT_RELATIONSHIP('',$,#65,#65);";
    let got = changed("", "", &format!("{ANGLE}\n{looped}"));
    assert!(got.parts[0].pmi.tolerances[0].runout.is_empty());
    assert_eq!(got.partial.len(), 1);
}

/// A stated offset of zero, a signed offset, and no offset remain distinct on one zone.
#[test]
fn each_projection_keeps_its_own_offset() {
    let projections = [Some(0.0), Some(-2.5), None].map(|offset_mm| Projection {
        length_mm: 25.0,
        offset_mm,
        from: vec![plain().1],
    });
    let ex = back(vec![Tolerance {
        projected: projections.to_vec(),
        ..position()
    }]);
    assert_eq!(edition(&ex), Ap242Edition::First);
    assert_eq!(named(&ex, "PROJECTED_ZONE_DEFINITION").len(), 1);
    let offset = "PROJECTED_ZONE_DEFINITION_WITH_OFFSET";
    assert_eq!(named(&ex, offset).len(), 2);

    let more = "#60=PROJECTED_ZONE_DEFINITION_WITH_OFFSET(#45,(),#22,#6,#61);
#61=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(-0.0025),#62);
#62=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT($,.METRE.));";
    let got = changed("", "", more);
    assert!(got.partial.is_empty());
    let p = &got.parts[0].pmi.tolerances[0].projected[0];
    assert_eq!((p.length_mm, p.offset_mm), (25.0, Some(-2.5)));

    for invalid in [
        more.replace("#6,#61", "#6,#99"),
        more.replace("LENGTH_MEASURE_WITH_UNIT", "PLANE_ANGLE_MEASURE_WITH_UNIT"),
    ] {
        let got = changed("", "", &invalid);
        let p = &got.parts[0].pmi.tolerances[0].projected[0];
        assert_eq!((p.length_mm, p.offset_mm), (25.0, None));
        assert_eq!(got.partial.len(), 1);
        assert_eq!(got.partial[0].lost, Loss::Entity(offset.into()));
    }
}

/// Zones that project, from a face or from a feature without items, once or for two holes; one
/// that is not uniform; and ones by a plane and by a line square to it.
#[test]
fn a_zones_projections_and_planes_write_and_read_back() {
    let (b, _) = plain();
    let bottom = on(0, Item::Face(plane(&b, 2, 0.0)));
    let projection = |length_mm, from| Projection {
        length_mm,
        offset_mm: None,
        from,
    };
    let tilt = frame([1.0, 2.0, 3.0], [0.0, 0.6, 0.8], [1.0, 0.0, 0.0]);
    let ex = back(vec![
        Tolerance {
            projected: vec![projection(50.0, vec![bottom.clone()])],
            ..position()
        },
        Tolerance {
            projected: vec![projection(0.26, vec![]), projection(6.5, vec![bottom])],
            zone: Zone::Unknown,
            ..position()
        },
        Tolerance {
            non_uniform: true,
            zone: Zone::NonUniform,
            ..position()
        },
        Tolerance {
            affected_planes: vec![
                AffectedPlane::Plane(tilt),
                AffectedPlane::Line {
                    from: [0.0, 0.0, 10.0],
                    to: [40.0, 0.0, 10.0],
                },
            ],
            zone: Zone::BetweenEquidistantCurves,
            ..position()
        },
    ]);
    assert_eq!(named(&ex, "PROJECTED_ZONE_DEFINITION").len(), 3);
    assert_eq!(named(&ex, "NON_UNIFORM_ZONE_DEFINITION").len(), 1);
    // The figures' form: the relationship is the zone's, by name; the aspect says which it is.
    let planes: Vec<_> = named(&ex, "SHAPE_ASPECT_RELATIONSHIP")
        .into_iter()
        .filter(|e| e.1.params()[0].as_str() == Some("affected plane association"))
        .map(|e| (rid(&e.1.params()[2]), rid(&e.1.params()[3])))
        .collect();
    let said: Vec<_> = planes
        .iter()
        .map(|p| {
            assert_eq!(kind(&ex, p.0), "TOLERANCE_ZONE");
            let item = used(&ex, p.1)[0];
            let said = get(&ex, p.1).params()[1].as_str().unwrap().to_owned();
            (said, kind(&ex, item))
        })
        .collect();
    let want = [
        ("representative plane element", "AXIS2_PLACEMENT_3D"),
        ("representative line element", "POLYLINE"),
    ];
    assert_eq!(said, want.map(|(a, b)| (a.to_owned(), b)));
}

/// Each unit, the shift of an unequally disposed zone (inwards and none too), an upper limit, and
/// all of it on one tolerance with datums and a frame below it.
#[test]
fn units_shifts_and_limits_write_and_read_back() {
    let units = [
        PerUnit::Length(15.0),
        PerUnit::Square(25.0),
        PerUnit::Circle(25.4),
        PerUnit::Rectangle(6.35, 12.7),
    ];
    let mut all: Vec<Tolerance<On>> = units
        .iter()
        .map(|u| Tolerance {
            per_unit: Some(*u),
            ..position()
        })
        .collect();
    all.extend([0.5, 0.0, -0.1].map(|v| Tolerance {
        unequal_mm: Some(v),
        ..Tolerance::new(ToleranceKind::SurfaceProfile, 2.5, vec![plain().1])
    }));
    all.push(Tolerance {
        modifiers: vec![ToleranceModifier::LeastMaterial],
        upper_limit_mm: Some(0.5),
        ..position()
    });
    let whole = Tolerance {
        name: "all of it".into(),
        modifiers: vec![
            ToleranceModifier::MaximumMaterial,
            ToleranceModifier::FreeState,
        ],
        upper_limit_mm: Some(0.4),
        per_unit: Some(PerUnit::Rectangle(5.0, 6.0)),
        unequal_mm: Some(0.05),
        non_uniform: true,
        zone: Zone::NonUniform,
        projected: vec![Projection {
            length_mm: 3.0,
            offset_mm: None,
            from: vec![plain().1],
        }],
        datums: vec![to("A", Some(Material::Maximum))],
        ..position()
    };
    all.push(Tolerance {
        lower: vec![whole.clone()],
        ..whole
    });
    back(all);
}

/// A tolerance all over is on the part's shape, names no item and is not a face's.
#[test]
fn a_tolerance_all_over_is_on_the_parts_shape() {
    let over = Tolerance::new(ToleranceKind::SurfaceProfile, 0.8, vec![]);
    let ex = back(vec![over]);
    let e = named(&ex, "SURFACE_PROFILE_TOLERANCE")[0].1;
    assert_eq!(kind(&ex, rid(&e.params()[3])), "PRODUCT_DEFINITION_SHAPE");
}

/// A tolerance of the whole part and one of the faces without one of their own hold what one of
/// a face does. The elements a modifier takes one by one are the members of the group, also of the
/// faces the writer finds; the whole part and a group have no derived feature (Ⓐ).
#[test]
fn a_tolerance_of_the_part_and_of_the_other_faces_keep_what_they_say() {
    let (b, top) = plain();
    let face = |k, v| on(0, Item::Face(plane(&b, k, v)));
    let of = |word: &str, items| Tolerance {
        modifiers: vec![ToleranceModifier::of(word)],
        per_unit: Some(PerUnit::Length(25.0)),
        ..Tolerance::new(ToleranceKind::SurfaceProfile, 0.8, items)
    };
    back(vec![of("FREE_STATE", vec![])]);
    let sides = vec![face(0, 0.0), face(0, 40.0), face(1, 0.0), face(1, 30.0)];
    let pairs = Tolerance {
        element_sizes: vec![2, 2],
        ..of("EACH_ELEMENT", sides.clone())
    };
    let ex = returned(
        &b,
        &Pmi {
            unspecified: vec![pairs, of("EACH_ELEMENT", sides)],
            ..Pmi::default()
        },
    );
    let groups = named(&ex, "COMPOSITE_GROUP_SHAPE_ASPECT");
    let relations = named(&ex, "SHAPE_ASPECT_RELATIONSHIP");
    let members = |id| {
        relations
            .iter()
            .filter(move |r| rid(&r.1.params()[2]) == id)
    };
    let members: Vec<_> = groups.iter().map(|g| members(g.0).count()).collect();
    assert_eq!(members, [2, 4]);

    // The faces the writer finds: all but the top one.
    let own = Tolerance::new(ToleranceKind::SurfaceProfile, 0.1, vec![top]);
    let pmi = Pmi {
        tolerances: vec![own],
        unspecified: vec![of("EACH_ELEMENT", vec![])],
        ..Pmi::default()
    };
    let w = export(std::slice::from_ref(&b), pmi).unwrap();
    let got = read_pmi(&w.into_parts().0.exchange);
    let general = &got.parts[0].pmi.unspecified[0];
    assert_eq!((general.items.len(), general.elements().len()), (5, 5));

    // A word of no edition is listed with the record it was of.
    let unknown = pmi_of(vec![of("NEW_WORD", vec![])]);
    let written = export_by(std::slice::from_ref(&b), unknown, WriteOptions::default());
    let omitted = written.unwrap().omitted;
    let modifier = Omitted::Modifier {
        record: Record::Overall(0),
        datum: None,
        word: "NEW_WORD".to_owned(),
    };
    assert_eq!(omitted, [(0, modifier)]);

    let rule = PmiCause::ModifierRule {
        word: ToleranceModifier::CircleA.word().to_owned(),
    };
    let derived = || of(ToleranceModifier::CircleA.word(), vec![]);
    assert_eq!(refused(derived()), rule);
    let pmi = Pmi {
        unspecified: vec![derived()],
        ..Pmi::default()
    };
    match export(&[b], pmi) {
        Err(WriteError::Pmi { cause, .. }) => assert_eq!(cause, rule),
        other => panic!("{:?}", other.map(|_| ())),
    }
}

/// A tolerance with nothing beside its kind is the one simple instance it was, with no zone.
#[test]
fn a_plain_tolerance_is_one_simple_instance() {
    let top = plain().1;
    let ex = back(vec![Tolerance::new(
        ToleranceKind::Flatness,
        0.1,
        vec![top],
    )]);
    let e = named(&ex, "FLATNESS_TOLERANCE")[0].1;
    assert!(!e.is_complex());
    assert_eq!(e.params().len(), 4);
    assert_eq!(named(&ex, "TOLERANCE_ZONE"), []);
}

/// What excludes itself refuses the write with its cause.
#[test]
fn a_tolerance_that_contradicts_itself_is_not_written() {
    use Contradiction as C;
    use ToleranceModifier as M;
    let datum = |modifiers| Tolerance {
        datums: vec![
            DatumRef {
                modifiers,
                ..DatumRef::new("A")
            }
            .into(),
        ],
        ..position()
    };
    let limit = |modifiers, v| Tolerance {
        modifiers,
        upper_limit_mm: Some(v),
        ..position()
    };
    let words = |words: &[M]| Tolerance {
        modifiers: words.to_vec(),
        ..position()
    };
    let zoned = |zone, length_mm| Tolerance {
        zone,
        projected: vec![Projection {
            length_mm,
            offset_mm: None,
            from: vec![],
        }],
        ..position()
    };
    let mut bad_offset = zoned(Zone::Diameter, 1.0);
    bad_offset.projected[0].offset_mm = Some(f64::NAN);
    let valued = |value_mm| DatumModifier::Valued {
        kind: DatumValue::Distance,
        value_mm,
    };
    let point = [1.0, 2.0, 3.0];
    let sized = |word: &str, element_sizes| Tolerance {
        modifiers: vec![M::of(word)],
        element_sizes,
        ..position()
    };
    let cases = [
        (
            words(&[M::MaximumMaterial, M::LeastMaterial]),
            C::MaximumAndLeast,
        ),
        (bad_offset, C::ProjectionOffset),
        (
            directed(ZoneDirection::OrientedAngular(f64::NAN)),
            C::ZoneAngle,
        ),
        (words(&[M::FreeState, M::FreeState]), C::RepeatedModifier),
        (words(&[M::Other("no word".into())]), C::NotAWord),
        (words(&[M::Other(String::new())]), C::NotAWord),
        (words(&[M::Other("FREE_STATE".into())]), C::NotAWord),
        (words(&[M::Other("SEPARATE_ZONES".into())]), C::NotAWord),
        (words(&[M::Other("A".repeat(201))]), C::NotAWord),
        (
            datum(vec![
                DatumModifier::MaximumMaterial,
                DatumModifier::LeastMaterial,
            ]),
            C::MaximumAndLeast,
        ),
        (datum(vec![DatumModifier::Basic; 2]), C::RepeatedModifier),
        (datum(vec![DatumModifier::Other("é".into())]), C::NotAWord),
        (datum(vec![valued(0.0)]), C::DatumModifierValue),
        (datum(vec![valued(f64::NAN)]), C::DatumModifierValue),
        (limit(vec![], 0.5), C::LimitWithoutMaterial),
        (limit(vec![M::MaximumMaterial], 0.2), C::LimitNotAboveValue),
        (
            limit(vec![M::MaximumMaterial], f64::INFINITY),
            C::LimitNotAboveValue,
        ),
        (
            Tolerance {
                per_unit: Some(PerUnit::Rectangle(5.0, 0.0)),
                ..position()
            },
            C::PerUnitSize,
        ),
        (
            Tolerance {
                unequal_mm: Some(f64::NAN),
                ..position()
            },
            C::Disposition,
        ),
        (zoned(Zone::Diameter, -1.0), C::ProjectionLength),
        (zoned(Zone::Width, 5.0), C::ZoneNotNamed),
        (
            Tolerance {
                affected_planes: vec![AffectedPlane::Line {
                    from: point,
                    to: point,
                }],
                ..position()
            },
            C::AffectedLine,
        ),
        (
            Tolerance {
                non_uniform: true,
                ..position()
            },
            C::NonUniformForm,
        ),
        (
            Tolerance {
                zone: Zone::Named("Spherical".into()),
                ..position()
            },
            C::ZoneName,
        ),
        (
            Tolerance {
                zone: Zone::Named("é".repeat(101)),
                ..position()
            },
            C::ZoneName,
        ),
        // Not as many as the items, an element without one, or no modifier to take them.
        (sized("EACH_ELEMENT", vec![1, 1]), C::ElementSizes),
        (sized("EACH_ELEMENT", vec![1, 0]), C::ElementSizes),
        (sized("FREE_STATE", vec![1]), C::ElementSizes),
    ];
    for (t, want) in cases {
        let cause = refused(t);
        assert_eq!(cause, PmiCause::Contradiction(want));
        assert_eq!(cause.name(), want.name());
        assert!(!cause.to_string().is_empty());
    }
}

/// What a file says beside a tolerance's kind is in its record, with nothing said to be lost:
/// each form a file has it in, on the text of `losses.rs`.
#[test]
fn what_a_file_says_of_a_tolerance_is_in_its_record() {
    let whole = changed("", "", "").parts.remove(0).pmi.tolerances.remove(0);
    let modifiers = "((.MAXIMUM_MATERIAL_REQUIREMENT.))POS";
    let position = "POSITION_TOLERANCE()";
    let datum = "(SIMPLE_DATUM_REFERENCE_MODIFIER(.MAXIMUM_MATERIAL_REQUIREMENT.))";
    let m = ToleranceModifier::MaximumMaterial;
    let base = || whole.clone();
    let projected = |from| Tolerance {
        projected: vec![Projection {
            length_mm: 25.0,
            offset_mm: None,
            from,
        }],
        ..base()
    };
    let unit = |u| Tolerance {
        per_unit: Some(u),
        ..base()
    };
    let datums = |more| {
        let mut t = base();
        t.datums[0].references[0].modifiers = more;
        t
    };
    let inch = "#8=(LENGTH_MEASURE_WITH_UNIT()MEASURE_REPRESENTATION_ITEM()\
        MEASURE_WITH_UNIT(LENGTH_MEASURE(1.),#9)REPRESENTATION_ITEM(''));\n\
        #9=(CONVERSION_BASED_UNIT('INCH',#19)LENGTH_UNIT()NAMED_UNIT(#18));\n\
        #18=DIMENSIONAL_EXPONENTS(1.,0.,0.,0.,0.,0.,0.);\n\
        #19=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#5);";
    let cases = [
        // A modifier twice is one: they are a set. One without the list is read too.
        (
            modifiers,
            "((.MAXIMUM_MATERIAL_REQUIREMENT.,.FREE_STATE.,.FREE_STATE.))POS",
            "",
            Tolerance {
                modifiers: vec![m.clone(), ToleranceModifier::FreeState],
                ..base()
            },
        ),
        (
            modifiers,
            "(.TANGENT_PLANE.)POS",
            "",
            Tolerance {
                modifiers: vec![ToleranceModifier::TangentPlane],
                ..base()
            },
        ),
        (
            position,
            "GEOMETRIC_TOLERANCE_WITH_DEFINED_UNIT(#8)POSITION_TOLERANCE()",
            inch,
            unit(PerUnit::Length(25.4)),
        ),
        (
            position,
            "GEOMETRIC_TOLERANCE_WITH_DEFINED_AREA_UNIT(.CIRCULAR.,$)\
             GEOMETRIC_TOLERANCE_WITH_DEFINED_UNIT(#6)POSITION_TOLERANCE()",
            "",
            unit(PerUnit::Circle(25.0)),
        ),
        (
            position,
            "GEOMETRIC_TOLERANCE_WITH_DEFINED_AREA_UNIT(.RECTANGULAR.,#7)\
             GEOMETRIC_TOLERANCE_WITH_DEFINED_UNIT(#6)POSITION_TOLERANCE()",
            "",
            unit(PerUnit::Rectangle(25.0, 12.0)),
        ),
        (
            position,
            "POSITION_TOLERANCE()UNEQUALLY_DISPOSED_GEOMETRIC_TOLERANCE(#6)",
            "",
            Tolerance {
                unequal_mm: Some(25.0),
                ..base()
            },
        ),
        (
            position,
            "GEOMETRIC_TOLERANCE_WITH_MAXIMUM_TOLERANCE(#6)POSITION_TOLERANCE()",
            "",
            Tolerance {
                upper_limit_mm: Some(25.0),
                ..base()
            },
        ),
        // Simple and complex; from a face, and from an aspect without items as NIST's.
        (
            "",
            "",
            "#60=PROJECTED_ZONE_DEFINITION(#45,(),#22,#6);",
            projected(vec![FileItem::Face(12)]),
        ),
        (
            "",
            "",
            "#60=(PROJECTED_ZONE_DEFINITION(#22,#6)TOLERANCE_ZONE_DEFINITION(#45,()));",
            projected(vec![FileItem::Face(12)]),
        ),
        (
            "",
            "",
            "#60=PROJECTED_ZONE_DEFINITION(#45,(),#24,#6);",
            projected(vec![]),
        ),
        (
            "'cylindrical or circular'",
            "'non uniform'",
            "#60=NON_UNIFORM_ZONE_DEFINITION(#45,());",
            Tolerance {
                non_uniform: true,
                zone: Zone::NonUniform,
                ..base()
            },
        ),
        (
            datum,
            "(#60,SIMPLE_DATUM_REFERENCE_MODIFIER(.TRANSLATION.))",
            "#60=DATUM_REFERENCE_MODIFIER_WITH_VALUE(.SPHERICAL.,#6);",
            datums(vec![
                DatumModifier::Valued {
                    kind: DatumValue::Spherical,
                    value_mm: 25.0,
                },
                DatumModifier::Translation,
            ]),
        ),
        // All over: on the part's shape.
        (
            "'pos','',#40,#20",
            "'pos','',#40,#1",
            "",
            Tolerance {
                items: vec![],
                ..base()
            },
        ),
    ];
    for (old, new, more, want) in cases {
        let got = changed(old, new, more);
        let nothing = (&vec![], &vec![]);
        assert_eq!((&got.skipped, &got.partial), nothing, "{new} {more}");
        assert_eq!(got.parts.len(), 1);
        let pmi = &got.parts[0].pmi;
        let list = if want.items.is_empty() {
            &pmi.overall
        } else {
            &pmi.tolerances
        };
        assert_eq!(list[0], want, "{new} {more}");
    }
}

/// Of what contradicts itself in a file the record holds the part that does not, and the rest is
/// said: the first of Ⓜ and Ⓛ, no upper limit without either or below the value.
#[test]
fn what_contradicts_itself_in_a_file_is_said_and_not_held() {
    let (most, least) = ("MAXIMUM_MATERIAL_REQUIREMENT", "LEAST_MATERIAL_REQUIREMENT");
    let modifiers = "((.MAXIMUM_MATERIAL_REQUIREMENT.))POS";
    let datum = "(SIMPLE_DATUM_REFERENCE_MODIFIER(.MAXIMUM_MATERIAL_REQUIREMENT.))";
    let limit =
        |m: &str, id: u64| format!("((.{m}.))GEOMETRIC_TOLERANCE_WITH_MAXIMUM_TOLERANCE(#{id})POS");
    let on_datum = Loss::DatumModifier {
        letters: "A".into(),
        word: least.into(),
        value_mm: None,
    };
    let of = |value| Loss::MaximumTolerance {
        value_mm: Some(value),
    };
    let cases = [
        (
            modifiers,
            format!("((.{most}.,.{least}.))POS"),
            Loss::Modifier(least.into()),
        ),
        (
            datum,
            format!(
                "(SIMPLE_DATUM_REFERENCE_MODIFIER(.{most}.),SIMPLE_DATUM_REFERENCE_MODIFIER(.{least}.))"
            ),
            on_datum,
        ),
        (modifiers, limit("FREE_STATE", 6), of(25.0)),
        (modifiers, limit(most, 40), of(0.1)),
    ];
    for (old, new, want) in cases {
        let got = changed(old, &new, "");
        assert_eq!(got.skipped, vec![], "{new}");
        let said: Vec<_> = got.partial.iter().map(|p| (p.entity, &p.lost)).collect();
        assert_eq!(said, [(43, &want)], "{new}");
        assert_eq!(got.parts[0].pmi.tolerances[0].contradiction(), None);
    }
}

/// What tolerances hold of a zone they share stays within the read's room, 16 times the file's
/// entities and 1024: past it a projection is said and not held, for each tolerance on its own.
#[test]
fn the_projections_many_tolerances_share_are_within_the_room_of_the_file() {
    const TOLERANCES: usize = 100;
    const PROJECTIONS: usize = 64;
    const FACES: usize = 150;
    let list = |ids: std::ops::Range<usize>| {
        let ids: Vec<String> = ids.map(|id| format!("#{id}")).collect();
        ids.join(",")
    };
    let mut more: Vec<String> = (1000..1000 + TOLERANCES)
        .map(|id| format!("#{id}=FLATNESS_TOLERANCE('','',#40,#22);"))
        .collect();
    more.extend((2000..2000 + FACES).map(|id| format!("#{id}=ADVANCED_FACE('',(),$,.T.);")));
    more.push("#60=SHAPE_ASPECT('',$,#1,.T.);".into());
    more.push(format!(
        "#61=ITEM_IDENTIFIED_REPRESENTATION_USAGE('','',#60,#10,SET_REPRESENTATION_ITEM(({})));",
        list(2000..2000 + FACES)
    ));
    more.extend(
        (3000..3000 + PROJECTIONS)
            .map(|id| format!("#{id}=PROJECTED_ZONE_DEFINITION(#45,(),#60,#6);")),
    );
    let on = format!("(#43,{}),#44", list(1000..1000 + TOLERANCES));
    let got = changed("(#43),#44", &on, &more.join("\n"));
    assert_eq!(got.skipped, vec![]);
    let tolerances = &got.parts[0].pmi.tolerances;
    let projected = tolerances.iter().flat_map(|t| &t.projected);
    let held: usize = projected.map(|p| p.from.len()).sum();
    let room = 16 * (more.len() + 60 + 1024);
    assert!(held <= room, "{held} of {room}");
    // The first tolerance has room, and what a later one does not hold is said of it.
    let ids = &got.parts[0].ids.tolerances;
    assert_eq!(tolerances[0].projected.len(), PROJECTIONS);
    for (t, id) in tolerances.iter().zip(ids).filter(|t| t.1.entity != 46) {
        let said = |p: &&scx_step::pmi::Partial| {
            p.entity == id.entity && matches!(p.lost, Loss::ProjectedZone { .. } | Loss::More)
        };
        let said = got.partial.iter().filter(said).count();
        assert!(
            t.projected.len() == PROJECTIONS || said > 0,
            "#{}",
            id.entity
        );
    }
}

/// Any number of tolerances may be on one feature of many faces, and each has them all: what a
/// read holds of features is 64 times the file's entities and 1024, and a tolerance past that is
/// listed.
#[test]
fn the_faces_many_tolerances_share_are_within_the_room_of_the_file() {
    const TOLERANCES: usize = 700;
    const FACES: usize = 1000;
    let faces: Vec<String> = (2000..2000 + FACES).map(|id| format!("#{id}")).collect();
    let mut more: Vec<String> = faces
        .iter()
        .map(|id| format!("{id}=ADVANCED_FACE('',(),$,.T.);"))
        .collect();
    more.push("#60=SHAPE_ASPECT('',$,#1,.T.);".into());
    more.push(format!(
        "#61=ITEM_IDENTIFIED_REPRESENTATION_USAGE('','',#60,#10,SET_REPRESENTATION_ITEM(({})));",
        faces.join(",")
    ));
    more.extend(
        (4000..4000 + TOLERANCES).map(|id| format!("#{id}=FLATNESS_TOLERANCE('','',#40,#60);")),
    );
    let got = changed("", "", &more.join("\n"));
    let on_all = |t: &&Tolerance<FileItem>| t.items.len() == FACES;
    let held = got.parts[0].pmi.tolerances.iter().filter(on_all).count();
    let room = 64 * (more.len() + 60 + 1024);
    assert!(
        held >= 64 && held * FACES <= room,
        "{held} tolerances, {room}"
    );
    let too_many = |s: &&Skipped| s.why == Skip::TooManyItems;
    let skipped = got.skipped.iter().filter(too_many).count();
    assert_eq!(held + skipped, TOLERANCES);
}

/// The boundaries of a zone definition have no place in a record: they are said, and the
/// definition is held without them.
#[test]
fn the_boundaries_of_a_zones_definition_are_said() {
    let form = "'cylindrical or circular'";
    let cases = [
        (
            form,
            "'non uniform'",
            "NON_UNIFORM_ZONE_DEFINITION(#45,(#20,#22))",
        ),
        ("", "", "PROJECTED_ZONE_DEFINITION(#45,(#20),#22,#6)"),
        (
            "",
            "",
            "(PROJECTED_ZONE_DEFINITION(#22,#6)TOLERANCE_ZONE_DEFINITION(#45,(#20)))",
        ),
    ];
    for (old, new, definition) in cases {
        let got = changed(old, new, &format!("#60={definition};"));
        assert_eq!(got.skipped, vec![]);
        let t = &got.parts[0].pmi.tolerances[0];
        assert!(t.non_uniform || t.projected.len() == 1, "{definition}");
        let said: Vec<_> = got.partial.iter().map(|p| p.entity).collect();
        assert_eq!(said, [43], "{definition}: {:?}", got.partial);
    }
}

/// A zone projects from a feature that names nothing only where nothing is found: one with a
/// face in one part and no items in another is said, with neither the face nor the projection
/// taken for whole.
#[test]
fn a_feature_found_in_part_is_no_empty_feature() {
    let from = |parts: [&str; 2]| {
        let more = format!(
            "#60=PROJECTED_ZONE_DEFINITION(#45,(),#61,#6);
#61=COMPOSITE_GROUP_SHAPE_ASPECT('',$,#1,.T.);
#62=SHAPE_ASPECT_RELATIONSHIP('',$,#61,{});
#63=SHAPE_ASPECT_RELATIONSHIP('',$,#61,{});",
            parts[0], parts[1]
        );
        let got = changed("", "", &more);
        let projected = got.parts[0].pmi.tolerances[0].projected.clone();
        let said: Vec<Loss> = got.partial.into_iter().map(|p| p.lost).collect();
        (projected, said)
    };
    let lost = Loss::ProjectedZone {
        definition: 60,
        length_mm: Some(25.0),
    };
    assert_eq!(from(["#20", "#24"]), (vec![], vec![lost.clone()]));
    assert_eq!(from(["#24", "#20"]), (vec![], vec![lost]));
    let (whole, said) = from(["#24", "#24"]);
    assert_eq!((whole.len(), said), (1, vec![]));
    assert_eq!(whole[0].from, []);
}

/// Two centres of one group whose faces overlap each have all of theirs.
#[test]
fn centres_that_share_a_feature_each_have_all_their_faces() {
    let derived =
        |centre, source| format!("SHAPE_ASPECT_DERIVING_RELATIONSHIP('',$,{centre},{source});\n");
    let mut more = "#60=COMPOSITE_GROUP_SHAPE_ASPECT('',$,#1,.T.);
#61=SHAPE_ASPECT_RELATIONSHIP('',$,#60,#70);
#62=SHAPE_ASPECT_RELATIONSHIP('',$,#60,#71);
#70=CENTRE_OF_SYMMETRY('',$,#1,.F.);
#71=CENTRE_OF_SYMMETRY('',$,#1,.F.);
#80=COMPOSITE_GROUP_SHAPE_ASPECT('',$,#1,.T.);
#81=SHAPE_ASPECT_RELATIONSHIP('',$,#80,#22);
"
    .to_owned();
    // #22 (face 12) is in both, by a feature with no usage of its own.
    for (k, (centre, source)) in [
        ("#70", "#20"),
        ("#70", "#80"),
        ("#71", "#80"),
        ("#71", "#30"),
    ]
    .into_iter()
    .enumerate()
    {
        more += &format!("#{}={}", 90 + k, derived(centre, source));
    }
    let got = changed("'pos','',#40,#20", "'pos','',#40,#60", &more);
    assert_eq!((&got.skipped, &got.partial), (&vec![], &vec![]));
    assert_eq!(
        got.parts[0].pmi.tolerances[0].items,
        [
            FileItem::CentreOf(vec![11, 12]),
            FileItem::CentreOf(vec![12, 13])
        ]
    );
}

/// Features that lead to one another, however long the chain and in a ring, end in a cause.
#[test]
fn a_long_chain_of_features_ends_in_a_cause() {
    const LONG: usize = 100_000;
    let link = |k: usize, to: usize| {
        format!(
            "#{}=COMPOSITE_GROUP_SHAPE_ASPECT('',$,#1,.T.);
#{}=SHAPE_ASPECT_RELATIONSHIP('',$,#{},#{});\n",
            1000 + 2 * k,
            1001 + 2 * k,
            1000 + 2 * k,
            1000 + 2 * to
        )
    };
    let chain: String = (0..LONG).map(|k| link(k, (k + 1) % LONG)).collect();
    let got = changed("'pos','',#40,#20", "'pos','',#40,#1000", &chain);
    assert_eq!(got.skipped.len(), 1);
    assert_eq!(got.skipped[0].entity, 43);
    // A centre of a feature that is that centre again.
    let ring = "#60=CENTRE_OF_SYMMETRY('',$,#1,.F.);
#61=SHAPE_ASPECT_DERIVING_RELATIONSHIP('',$,#60,#62);
#62=COMPOSITE_GROUP_SHAPE_ASPECT('',$,#1,.T.);
#63=SHAPE_ASPECT_RELATIONSHIP('',$,#62,#60);";
    let got = changed("'pos','',#40,#20", "'pos','',#40,#60", ring);
    assert_eq!(got.skipped[0].why, Skip::CentreNotOfOneFace);
}

/// A centre of several faces is one item with their faces: from one feature of them, from a
/// composite one, and from a relationship to each. One of something else is skipped.
#[test]
fn a_centre_of_several_faces_reads_as_one_item() {
    let of = |more: &str| {
        let text = format!("#70=CENTRE_OF_SYMMETRY('',$,#1,.F.);\n{more}");
        let got = changed("'pos','',#40,#20", "'pos','',#40,#70", &text);
        let first = got.parts[0].pmi.tolerances[0].clone();
        (got.skipped, first.items)
    };
    let derived = |source| format!("SHAPE_ASPECT_DERIVING_RELATIONSHIP('',$,#70,{source});");
    let both = vec![FileItem::CentreOf(vec![11, 12])];
    let one = format!(
        "#60=SHAPE_ASPECT('',$,#1,.T.);\n#61=ITEM_IDENTIFIED_REPRESENTATION_USAGE('','',#60,#10,\
         SET_REPRESENTATION_ITEM((#11,#12)));\n#71={}",
        derived("#60")
    );
    let composite = format!(
        "#60=COMPOSITE_GROUP_SHAPE_ASPECT('',$,#1,.T.);\n\
         #61=SHAPE_ASPECT_RELATIONSHIP('',$,#60,#20);\n\
         #62=SHAPE_ASPECT_RELATIONSHIP('',$,#60,#22);\n#71={}",
        derived("#60")
    );
    let each = format!("#71={}\n#72={}", derived("#20"), derived("#22"));
    for text in [one, composite, each] {
        assert_eq!(of(&text), (vec![], both.clone()), "{text}");
    }
    let twice = format!("#71={}\n#72={}", derived("#20"), derived("#20"));
    assert_eq!(of(&twice), (vec![], vec![FileItem::Centre(11)]));

    let why = |text: &str| of(text).0.into_iter().map(|s| s.why).collect::<Vec<_>>();
    assert_eq!(why(""), [Skip::CentreNotOfOneFace]);
    let point = format!(
        "#60=SHAPE_ASPECT('',$,#1,.T.);\n#61=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#60,#10,#62);\n\
         #62=VERTEX_POINT('',$);\n#71={}",
        derived("#60")
    );
    assert_eq!(why(&point), [Skip::CentreNotOfOneFace]);
}

/// The middle plane of a block's two sides and the axis of a stepped hole's two walls, written
/// with their geometry and read back as those faces' one centre, on the imported body too. Faces
/// with no one centre refuse.
#[test]
fn a_centre_of_several_faces_is_written_with_its_plane_or_axis() {
    let mut b = block([0.0; 3], [80.0, 40.0, 30.0]);
    for (radius, z) in [(4.0, -1.0), (7.0, 20.0)] {
        let hole = scx_make::cylinder(
            &at([15.0, 20.0, z]),
            mm(radius),
            mm(40.0),
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap()
        .body;
        b = run(|cx| boolean(&b, &hole, BooleanOp::Subtract, cx))
            .unwrap()
            .body;
    }
    let walls: Vec<FaceId> = cylinders(&b).iter().map(|c| c.1).collect();
    assert_eq!(walls.len(), 2);
    let sides = vec![plane(&b, 0, 0.0), plane(&b, 0, 80.0)];
    let of = |faces: Vec<FaceId>| Pmi {
        tolerances: vec![Tolerance {
            zone: Zone::Diameter,
            ..Tolerance::new(
                ToleranceKind::Position,
                0.1,
                vec![on(0, Item::CentreOf(faces))],
            )
        }],
        ..Pmi::default()
    };
    let point = |ex: &Exchange, id: u64| -> Vec<f64> {
        let p = get(ex, id).params()[1].as_list().unwrap();
        p.iter().map(|x| x.as_f64().unwrap()).collect()
    };
    let geometry = |ex: &Exchange| {
        let centre = named(ex, "CENTRE_OF_SYMMETRY")[0].0;
        used(ex, centre)[0]
    };
    let ex = returned(&b, &of(sides.clone()));
    let middle = geometry(&ex);
    // Its x-y plane, as RP 4.1 gives a plane beside a zone (Figure 54).
    assert_eq!(kind(&ex, middle), "AXIS2_PLACEMENT_3D");
    let place = get(&ex, middle).params();
    assert_eq!(point(&ex, rid(&place[1]))[0], 40.0);
    assert_eq!(point(&ex, rid(&place[2]))[0].abs(), 1.0);

    let ex = returned(&b, &of(walls.clone()));
    let axis = geometry(&ex);
    assert_eq!(kind(&ex, axis), "AXIS1_PLACEMENT");
    let place = get(&ex, axis).params();
    assert_eq!(point(&ex, rid(&place[1]))[..2], [15.0, 20.0]);

    // On the body that came in, one item of its own faces.
    let w = export(std::slice::from_ref(&b), of(sides)).unwrap();
    let (ex, imp) = read_back(&w.clone().into_parts().0.text);
    let (pmi, left) = first_on_bodies(&read_pmi(&ex), &imp.built);
    assert_eq!(left, vec![]);
    let [
        On {
            body: 0,
            item: Item::CentreOf(faces),
        },
    ] = pmi.tolerances[0].items.as_slice()
    else {
        panic!("{:?}", pmi.tolerances[0].items)
    };
    assert_eq!(faces.len(), 2);
    returned(&imp.built[0].body, &pmi);

    // A feature of two centres is a group of them; one of a centre and a face is none.
    let mut two = of(walls.clone());
    let first = on(0, Item::Centre(walls[0]));
    two.tolerances[0].items.push(first);
    let ex = returned(&b, &two);
    let (group, e) = named(&ex, "COMPOSITE_GROUP_SHAPE_ASPECT")[0];
    assert_eq!(e.params()[1].as_str(), Some("multiple elements"));
    let members: Vec<_> = named(&ex, "SHAPE_ASPECT_RELATIONSHIP")
        .into_iter()
        .filter(|r| rid(&r.1.params()[2]) == group)
        .map(|r| kind(&ex, rid(&r.1.params()[3])))
        .collect();
    assert_eq!(members, ["CENTRE_OF_SYMMETRY"; 2]);
    // Ⓐ is on one centre in edition 4 and on faces before it, never on a group of centres.
    let mut derived = two.clone();
    derived.tolerances[0].modifiers = vec![ToleranceModifier::CircleA];
    match export(std::slice::from_ref(&b), derived) {
        Err(WriteError::Pmi { cause, .. }) => {
            assert_eq!(cause.name(), "step_pmi_modifier_rule");
            assert!(cause.to_string().contains("CIRCLE_A"));
        }
        other => panic!("{:?}", other.map(|_| ())),
    }
    two.tolerances[0].items[1].item = Item::Face(walls[0]);
    match export(std::slice::from_ref(&b), two) {
        Err(WriteError::Pmi { cause, .. }) => assert_eq!(cause, PmiCause::CentreNotAlone),
        other => panic!("{:?}", other.map(|_| ())),
    }

    let none = [
        vec![walls[0], plane(&b, 0, 0.0)],
        vec![plane(&b, 0, 0.0), plane(&b, 1, 0.0)],
        vec![plane(&b, 0, 0.0), plane(&b, 0, 0.0)],
        // One face, once or twice, reads back as the centre of that face, and one face twice
        // beside another as the centre of the two.
        vec![walls[0]],
        vec![walls[0]; 2],
        vec![walls[0], walls[1], walls[0]],
    ];
    for faces in none {
        match export(std::slice::from_ref(&b), of(faces)) {
            Err(WriteError::Pmi { cause, .. }) => assert_eq!(cause.name(), "step_pmi_no_centre"),
            other => panic!("{:?}", other.map(|_| ())),
        }
    }
}

/// Ⓐ on faces and `EACH_RADIAL_ELEMENT` on one of them are in the editions before the fourth,
/// whose rules have the one on a centre and the other on a group. So they are written where they
/// ask for the edition, and left out and named where the file is in edition 4: by its name, or
/// because another tolerance needs it.
#[test]
fn what_edition_4_has_a_rule_against_is_left_out_of_it() {
    use scx_p21::protocol::Ap242Edition::{self, Fourth, Second};
    let (b, _) = plain();
    let walls = vec![plane(&b, 0, 0.0), plane(&b, 0, 40.0)];
    let face = || vec![on(0, Item::Face(walls[0]))];
    let with = |modifiers: &[ToleranceModifier], items| Tolerance {
        modifiers: modifiers.to_vec(),
        items,
        ..position()
    };
    let derived = ToleranceModifier::CircleA;
    let radial = ToleranceModifier::EachRadialElement;
    let on_face = || with(std::slice::from_ref(&derived), face());
    let one = || with(std::slice::from_ref(&radial), face());
    let on_centre = with(
        std::slice::from_ref(&derived),
        vec![on(0, Item::CentreOf(walls.clone()))],
    );
    let word = ToleranceModifier::ContinuousFeatures;
    let never = with(&[derived.clone(), word], face());
    let below = Tolerance {
        lower: vec![on_face()],
        ..with(&[], face())
    };
    let try_with = |tolerances: Vec<Tolerance<On>>, opts: &WriteOptions| {
        let part = Part {
            name: "Part",
            bodies: vec![Body::new("Body", &b)],
            pmi: Pmi {
                tolerances,
                ..Pmi::default()
            },
            ..Part::default()
        };
        run(|cx| write(&[part], 0, opts, cx))
    };
    let lowest = WriteOptions::default().without_validation();
    let written = |tolerances, opts: &WriteOptions| -> (Ap242Edition, Vec<usize>, usize) {
        let w = try_with(tolerances, opts).unwrap();
        let left = w.omitted.iter().map(|(_, o)| match o {
            Omitted::Pmi {
                record: Record::Tolerance(k),
                cause: PmiCause::ModifierRule { .. },
            } => *k,
            o => panic!("{o:?}"),
        });
        let (left, edition) = (left.collect(), w.edition);
        let ex = w.into_parts().0.exchange;
        (edition, left, read_pmi(&ex).parts[0].pmi.tolerances.len())
    };
    let named = lowest.clone().in_edition(Fourth);
    assert_eq!(
        written(vec![on_face(), one()], &lowest),
        (Second, vec![], 2)
    );
    let all = vec![on_face(), one(), below, on_centre.clone()];
    assert_eq!(written(all.clone(), &lowest), (Fourth, vec![0, 1, 2], 1));
    assert_eq!(written(all.clone(), &named), (Fourth, vec![0, 1, 2], 1));
    // One that fits no edition takes the file to none, and the other stays.
    let two = vec![never, on_face()];
    assert_eq!(written(two, &lowest), (Second, vec![0], 1));
    // Several faces one by one are a group, in every edition.
    let group = walls.iter().map(|&f| on(0, Item::Face(f))).collect();
    let several = with(std::slice::from_ref(&radial), group);
    assert_eq!(written(vec![several, on_centre], &lowest).1, [0; 0]);

    match try_with(all, &lowest.refusing_unwritable()) {
        Err(WriteError::Pmi { record, cause, .. }) => {
            let word = derived.word().to_owned();
            assert_eq!(record, Record::Tolerance(0));
            assert_eq!(cause, PmiCause::ModifierRule { word });
        }
        other => panic!("{:?}", other.map(|_| ())),
    }
}

/// With validation properties on, a tolerance on the centre of two faces states the area of both,
/// and one all over, which names no face, its datum references alone.
#[test]
fn a_centre_of_two_faces_states_the_area_of_both() {
    let (b, _) = plain();
    let sides = vec![plane(&b, 0, 0.0), plane(&b, 0, 40.0)];
    let part = Part {
        name: "Part",
        part_number: "",
        revision: "",
        bodies: vec![Body::new("Body", &b)],
        children: Vec::new(),
        pmi: pmi_of(vec![
            Tolerance {
                items: vec![on(0, Item::CentreOf(sides))],
                ..position()
            },
            Tolerance::new(ToleranceKind::SurfaceProfile, 0.8, vec![]),
        ]),
        ..Part::default()
    };
    let w = run(|cx| write(&[part], 0, &WriteOptions::default(), cx)).unwrap();
    let stated = elements::stated(&w.into_parts().0.exchange).stated;
    let [centre, over] = stated.as_slice() else {
        panic!("{stated:?}")
    };
    assert!((centre.area.unwrap() - 600.0).abs() < 1e-6);
    assert_eq!((over.area, over.length), (None, None));
    assert_eq!(over.datum_references.as_deref(), Some("none"));
}

/// `t` on the block's top face alone, once for each item list that has some, and without the
/// file's entities, which another file does not have.
fn bare(mut t: Tolerance<On>) -> Tolerance<On> {
    let projected = t.projected.iter_mut().map(|p| &mut p.from);
    for items in projected.chain([&mut t.items]) {
        items.truncate(1);
    }
    t.element_sizes.clear();
    t.lower = t.lower.into_iter().map(bare).collect();
    t
}

/// The tolerances of the 17 AP242 files of the NIST PMI corpus hold what scx issue 423 read from
/// the files' text, and every one of the files' tolerances, put on a face of a block, is written
/// and reads back with the same values. Without `SCX_CORPUS_CACHE` (or the files) the test says
/// so and passes.
#[test]
fn the_nist_files_tolerances_hold_what_they_say_and_write_again() {
    let Some(dir) = nist_dir() else { return };
    let mut files: Vec<std::path::PathBuf> = std::fs::read_dir(dir)
        .unwrap()
        .filter_map(|e| e.ok().map(|e| e.path()))
        .filter(|p| p.to_string_lossy().contains("ap242"))
        .collect();
    files.sort();
    assert_eq!(files.len(), 17);
    let (b, top) = plain();
    let mut sums = [0; 4];
    let mut centres = 0;
    let mut frames = Vec::new();
    for file in &files {
        let name = file.file_name().unwrap().to_string_lossy().into_owned();
        let bytes = std::fs::read(file).unwrap();
        let ex = parse(&String::from_utf8_lossy(&bytes)).unwrap().exchange;
        let got = read_pmi(&ex);
        for part in &got.parts {
            let all = part.pmi.tolerances.iter().chain(&part.pmi.overall);
            for t in all.flat_map(|t| t.frames()) {
                let more = t.modifiers.iter().filter(|m| m.material().is_none());
                sums[0] += more.count();
                sums[1] += t.projected.len();
                sums[2] += usize::from(t.per_unit.is_some());
                sums[3] += usize::from(t.unequal_mm.is_some());
                let of_two = |i: &FileItem| matches!(i, FileItem::CentreOf(f) if f.len() == 2);
                centres += usize::from(!t.items.is_empty() && t.items.iter().all(of_two));
                frames.push((name.clone(), t.clone()));
            }
            // A part of dimensions alone has nothing to write here.
            if part.pmi.tolerances.is_empty() && part.pmi.overall.is_empty() {
                continue;
            }
            // Each tolerance on a face of the block, with a datum for every letter.
            let (on_block, left) = part.pmi.map(|_| Ok::<_, ()>(vec![top.clone()]));
            assert_eq!(left, vec![]);
            let all = on_block.tolerances.into_iter().chain(on_block.overall);
            let tolerances: Vec<_> = all.map(bare).collect();
            let letters: BTreeSet<String> = tolerances
                .iter()
                .flat_map(|t| t.frames())
                .flat_map(|t| &t.datums)
                .flat_map(|c| &c.references)
                .map(|d| d.letters.clone())
                .collect();
            let pmi = Pmi {
                datums: letters
                    .into_iter()
                    .map(|letters| Datum {
                        letters,
                        items: vec![top.clone()],
                    })
                    .collect(),
                ..pmi_of(tolerances)
            };
            let w = export(std::slice::from_ref(&b), pmi.clone());
            let w = w.unwrap_or_else(|e| panic!("{name}: {e}"));
            let (ex, imp) = read_back(&w.clone().into_parts().0.text);
            let again = read_pmi(&ex);
            assert_eq!((again.skipped.len(), again.partial.len()), (0, 0), "{name}");
            let (again, left) = first_on_bodies(&again, &imp.built);
            assert_eq!(left, vec![]);
            let bare = |all: Vec<_>| all.into_iter().map(bare).collect::<Vec<_>>();
            assert_eq!(bare(again.tolerances), pmi.tolerances, "{name}");
            assert_eq!(bare(again.overall), pmi.overall, "{name}");
        }
    }
    // The issue's sums: 24 modifiers but Ⓜ and Ⓛ, 27 projected zones, 5 units, 3 shifts.
    assert_eq!(sums, [24, 27, 5, 3]);
    // The ten of stc_07 that no record held (`CentreNotOfOneFace`), some of them of a group of
    // holes.
    assert_eq!(centres, 10);
    // ftc_07 #13917 and ftc_10 #18511 are on the part's shape.
    assert_eq!(frames.iter().filter(|f| f.1.items.is_empty()).count(), 2);
    // The issue's own cases, by the names their entities have in the files.
    let of = |file: &str, kind: ToleranceKind, name: &str| {
        let mut found = frames
            .iter()
            .filter(|(f, t)| f.contains(file) && t.kind == kind && t.name == name)
            .map(|x| &x.1);
        let first = found.next().unwrap();
        assert!(found.next().is_none(), "{file} {name}");
        first
    };
    let near = |a: f64, b: f64| assert!((a - b).abs() < 1e-12, "{a} {b}");
    // ctc_02 #57, #56 and #58.
    for (name, shift) in [("1", 0.5), ("4", 0.0), ("2", 2.5)] {
        let name = format!("Position surfacic profile.{name}");
        let t = of("ctc_02", ToleranceKind::SurfaceProfile, &name);
        near(t.value_mm, 2.5);
        near(t.unequal_mm.unwrap(), shift);
    }
    // ctc_03 #37, ftc_07 #14257 and ftc_10 #19060.
    let t = of("ctc_03", ToleranceKind::Flatness, "Flatness.1");
    near(t.value_mm, 0.127);
    assert_eq!(t.per_unit, Some(PerUnit::Rectangle(6.35, 6.35)));
    let t = of("ftc_07", ToleranceKind::Flatness, "Flatness.1");
    near(t.value_mm, 0.254);
    assert_eq!(t.per_unit, Some(PerUnit::Circle(25.4)));
    let t = of("ftc_10", ToleranceKind::Straightness, "Straightness.1");
    near(t.value_mm, 0.2);
    assert_eq!(t.per_unit, Some(PerUnit::Length(15.0)));
    // ctc_04 #18897, the one projection of the file.
    let lengths: Vec<f64> = frames
        .iter()
        .filter(|(f, _)| f.contains("ctc_04"))
        .flat_map(|x| &x.1.projected)
        .map(|p| p.length_mm)
        .collect();
    assert_eq!(lengths, [50.0]);
    // ftc_08 #67, #69 and #91, and ftc_11 #72.
    use ToleranceModifier as M;
    let framed = |file: &str, kind, n: u32, value: f64, modifiers: &[M]| {
        let t = of(file, kind, &format!("Feature Control Frame ({n})"));
        near(t.value_mm, value);
        assert_eq!(t.modifiers, modifiers);
    };
    let ftc_08 = "ftc_08_asme1_ap242-e2";
    framed(
        ftc_08,
        ToleranceKind::Parallelism,
        22,
        0.381,
        &[M::TangentPlane],
    );
    framed(
        ftc_08,
        ToleranceKind::Parallelism,
        23,
        0.762,
        &[M::TangentPlane, M::FreeState],
    );
    framed(
        ftc_08,
        ToleranceKind::Position,
        7,
        0.5842,
        &[M::MaximumMaterial, M::FreeState],
    );
    framed(
        "ftc_11",
        ToleranceKind::CircularRunout,
        15,
        1.2,
        &[M::FreeState],
    );
}
