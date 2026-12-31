// Written for solidcorex (docs/research/100-step-pmi.md). Apache-2.0.
//! What the PMI reader says it does not keep: each thing a file states beyond the records is
//! one entry, a file scx writes has none, and the NIST files have the counts of their own
//! entities.

use super::*;
use scx_step::pmi::{
    AngleSide, DatumModifier, DimensionModifier, FilterKind, FilterParameter, FrameIds, Loss,
    Partial, Principle, RecordIds, ToleranceModifier,
};

/// A file of three faces: a position (#43) with Ⓜ, a Ø zone and datum A at Ⓜ, a flatness (#46)
/// and a size (#50), all read whole.
pub(super) const TEXT: &str = "ISO-10303-21;
HEADER;
FILE_DESCRIPTION((''),'2;1');
FILE_NAME('','',(''),(''),'','','');
FILE_SCHEMA(('AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF'));
ENDSEC;
DATA;
#1=PRODUCT_DEFINITION_SHAPE('','',#9900);
#9900=PRODUCT_DEFINITION('','',$,$);
#5=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));
#6=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(25.),#5);
#7=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(12.),#5);
#10=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#11,#12,#13),$);
#11=ADVANCED_FACE('',(),$,.T.);
#12=ADVANCED_FACE('',(),$,.T.);
#13=ADVANCED_FACE('',(),$,.T.);
#20=SHAPE_ASPECT('',$,#1,.T.);
#21=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#20,#10,#11);
#22=SHAPE_ASPECT('',$,#1,.T.);
#23=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#22,#10,#12);
#24=SHAPE_ASPECT('no items',$,#1,.T.);
#30=DATUM_FEATURE('',$,#1,.T.);
#31=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#30,#10,#13);
#32=DATUM('',$,#1,.F.,'A');
#33=SHAPE_ASPECT_RELATIONSHIP('',$,#30,#32);
#40=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(0.1),#5);
#41=DATUM_REFERENCE_COMPARTMENT('',$,#1,.F.,#32,(SIMPLE_DATUM_REFERENCE_MODIFIER(.MAXIMUM_MATERIAL_REQUIREMENT.)));
#42=DATUM_SYSTEM('A(M)',$,#1,.F.,(#41));
#43=(GEOMETRIC_TOLERANCE('pos','',#40,#20)GEOMETRIC_TOLERANCE_WITH_DATUM_REFERENCE((#42))GEOMETRIC_TOLERANCE_WITH_MODIFIERS((.MAXIMUM_MATERIAL_REQUIREMENT.))POSITION_TOLERANCE());
#44=TOLERANCE_ZONE_FORM('cylindrical or circular');
#45=TOLERANCE_ZONE('',$,#1,.F.,(#43),#44);
#46=FLATNESS_TOLERANCE('flat','',#40,#22);
#50=DIMENSIONAL_SIZE(#20,'diameter');
#51=(LENGTH_MEASURE_WITH_UNIT()MEASURE_REPRESENTATION_ITEM()MEASURE_WITH_UNIT(LENGTH_MEASURE(10.),#5)REPRESENTATION_ITEM('nominal value'));
#52=SHAPE_DIMENSION_REPRESENTATION('',(#51),$);
#53=DIMENSIONAL_CHARACTERISTIC_REPRESENTATION(#50,#52);
ENDSEC;
END-ISO-10303-21;
";

/// [`changed`] by two changes.
pub(super) fn changed_twice(a: (&str, &str), b: (&str, &str), more: &str) -> Read {
    let mut text = TEXT.to_owned();
    for (old, new) in [a, b] {
        assert_eq!(text.matches(old).count(), 1, "{old}");
        text = text.replacen(old, new, 1);
    }
    let (data, end) = text.rsplit_once("ENDSEC;").unwrap();
    read_pmi(
        &parse(&format!("{data}{more}\nENDSEC;{end}"))
            .unwrap()
            .exchange,
    )
}

/// [`TEXT`] with `old` as `new` (it has `old` once; an empty one changes nothing) and the
/// entities `more`, read.
pub(super) fn changed(old: &str, new: &str, more: &str) -> Read {
    let mut text = TEXT.to_owned();
    if !old.is_empty() {
        assert_eq!(text.matches(old).count(), 1, "{old}");
        text = text.replacen(old, new, 1);
    }
    let (data, end) = text.rsplit_once("ENDSEC;").unwrap();
    read_pmi(
        &parse(&format!("{data}{more}\nENDSEC;{end}"))
            .unwrap()
            .exchange,
    )
}

fn lost(entity: u64, lost: Loss) -> Partial {
    Partial { entity, lost }
}

/// Each single thing the records do not hold, added to a file that is read whole, is one entry
/// of the record it is on, and the record is kept as it was.
#[test]
fn each_thing_a_record_does_not_hold_is_one_entry_and_the_record_stays() {
    let whole = changed("", "", "");
    assert_eq!((&whole.skipped, &whole.partial), (&vec![], &vec![]));
    assert_eq!(whole.parts[0].pmi.tolerances.len(), 2);
    let modifiers = "((.MAXIMUM_MATERIAL_REQUIREMENT.))POS";
    let position = "POSITION_TOLERANCE()";
    let datum = "(SIMPLE_DATUM_REFERENCE_MODIFIER(.MAXIMUM_MATERIAL_REQUIREMENT.))";
    let nominal = "SHAPE_DIMENSION_REPRESENTATION('',(#51),$)";
    let noted = "SHAPE_DIMENSION_REPRESENTATION('',(#51,#60),$)";
    let word = |w: &str| w.to_owned();
    let on_datum = |word: &str, value_mm| Loss::DatumModifier {
        letters: "A".into(),
        word: word.into(),
        value_mm,
    };
    let unit = |size_mm, area: Option<&str>, second_mm| Loss::UnitBasis {
        size_mm,
        area: area.map(str::to_owned),
        second_mm,
    };
    let projected = |length_mm| Loss::ProjectedZone {
        definition: 60,
        length_mm,
    };
    #[rustfmt::skip]
    let cases = [
        // A second material modifier of a tolerance (the others are in `tolerances.rs`, as is all
        // else that a record holds).
        (modifiers, "((.LEAST_MATERIAL_REQUIREMENT.,.MAXIMUM_MATERIAL_REQUIREMENT.))POS", "",
            lost(43, Loss::Modifier(word("MAXIMUM_MATERIAL_REQUIREMENT")))),
        // A length unit with no measure. Broken areas are covered in unit_areas.rs.
        (position, "GEOMETRIC_TOLERANCE_WITH_DEFINED_UNIT($)POSITION_TOLERANCE()", "",
            lost(43, unit(None, None, None))),
        (position, "POSITION_TOLERANCE()UNEQUALLY_DISPOSED_GEOMETRIC_TOLERANCE($)", "",
            lost(43, Loss::Disposition { displacement_mm: None })),
        // An upper limit that is not above the value.
        (position, "GEOMETRIC_TOLERANCE_WITH_MAXIMUM_TOLERANCE(#40)POSITION_TOLERANCE()", "",
            lost(43, Loss::MaximumTolerance { value_mm: Some(0.1) })),
        (position, "POSITION_TOLERANCE()SOME_TOLERANCE(#6)", "",
            lost(43, Loss::Entity(word("SOME_TOLERANCE")))),
        // Its zone.
        ("", "", "#60=PROJECTED_ZONE_DEFINITION(#45,(),#22,$);", lost(43, projected(None))),
        // From no feature.
        ("", "", "#60=(PROJECTED_ZONE_DEFINITION($,#6)TOLERANCE_ZONE_DEFINITION(#45,()));",
            lost(43, projected(Some(25.0)))),
        // With the form of a cylinder.
        ("", "", "#60=NON_UNIFORM_ZONE_DEFINITION(#45,());", lost(43, Loss::NonUniformZone)),
        ("", "", "#60=RUNOUT_ZONE_DEFINITION(#45,(),$);",
            lost(43, Loss::Entity(word("RUNOUT_ZONE_DEFINITION")))),
        ("", "", "#60=SHAPE_ASPECT_RELATIONSHIP('affected plane association',$,#45,#22);",
            lost(43, Loss::AffectedPlane { aspect: 22 })),
        ("", "", "#60=SHAPE_ASPECT_RELATIONSHIP('','affected plane association',#45,#22);",
            lost(43, Loss::AffectedPlane { aspect: 22 })),
        ("", "", "#60=SHAPE_ASPECT_RELATIONSHIP('','affected plane association',#20,#24);",
            lost(43, Loss::AffectedPlane { aspect: 24 })),
        // From the plane to the zone, against the practice; #22 is a flatness's feature too.
        ("", "", "#60=SHAPE_ASPECT_RELATIONSHIP('','affected plane association',#22,#45);",
            lost(43, Loss::AffectedPlane { aspect: 22 })),
        ("TOLERANCE_ZONE('',$,#1,.F.,(#43),#44)",
            "DIRECTED_TOLERANCE_ZONE('',$,#1,.F.,(#43),#44,.PARALLEL.)", "",
            lost(43, Loss::Entity(word("DIRECTED_TOLERANCE_ZONE")))),
        ("TOLERANCE_ZONE('',$,#1,.F.,(#43),#44)",
            "DIRECTED_TOLERANCE_ZONE('',$,#1,.F.,(#43),#44,.SYMMETRICAL_TO.)", "",
            lost(43, Loss::Entity(word("DIRECTED_TOLERANCE_ZONE")))),
        // Its datum references (Table 15): a value that is none.
        (datum, "(#60,SIMPLE_DATUM_REFERENCE_MODIFIER(.MAXIMUM_MATERIAL_REQUIREMENT.))",
            "#60=DATUM_REFERENCE_MODIFIER_WITH_VALUE(.CIRCULAR_OR_CYLINDRICAL.,$);",
            lost(43, on_datum("CIRCULAR_OR_CYLINDRICAL", None))),
        // A dimension's value: what its record has no field for (Tables 5 to 7).
        ("REPRESENTATION_ITEM('nominal value'));", "QUALIFIED_REPRESENTATION_ITEM((#60))\
            REPRESENTATION_ITEM('nominal value'));", "#60=TYPE_QUALIFIER('designed');",
            lost(50, Loss::ValueQualifier(word("designed")))),
        (nominal, noted, "#60=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.),#5);",
            lost(50, Loss::Entity(word("LENGTH_MEASURE_WITH_UNIT")))),
        // A second datum of the same letters.
        ("", "", "#60=DATUM('',$,#1,.F.,'A');",
            lost(60, Loss::DuplicateDatumLetters { letters: word("A"), first: 32 })),
    ];
    for (old, new, more, want) in cases {
        let got = changed(old, new, more);
        assert_eq!(got.skipped, vec![], "{new} {more}");
        assert_eq!(got.partial, vec![want], "{new} {more}");
        assert_eq!(
            got.losses().collect::<Vec<_>>(),
            [(got.partial[0].entity, &got.partial[0].lost)]
        );
        // The first material modifier is the one kept: the one case with another one first.
        let mut parts = got.parts;
        if new.starts_with("((.LEAST") {
            let t = &mut parts[0].pmi.tolerances[0];
            assert_eq!(t.modifiers, [ToleranceModifier::LeastMaterial]);
            t.modifiers = vec![ToleranceModifier::MaximumMaterial];
        }
        assert_eq!(parts, whole.parts, "{new} {more}");
    }
}

/// The two lists of the AP242 edition 4 fixture in research 100. The second specification
/// comes first in the file. Each tolerance is on a different face.
fn gps_filters(change: impl FnOnce(&str) -> String) -> Read {
    let records = "#46=(FLATNESS_TOLERANCE()GEOMETRIC_TOLERANCE('first','',#60,#22)
GEOMETRIC_TOLERANCE_WITH_MODIFIERS((.FREE_STATE.)));
#47=(FLATNESS_TOLERANCE()GEOMETRIC_TOLERANCE('second','',#60,#20)
GEOMETRIC_TOLERANCE_WITH_MODIFIERS((.FREE_STATE.)));
#48=FLATNESS_TOLERANCE('third','',#60,#30);
#60=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(0.020),#5);
#71=GPS_FILTRATION_SPECIFICATION(#47,(#72));
#72=GPS_FILTER(GPS_FILTRATION_ENUMERATION(.GAUSSIAN.),(#73));
#73=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(2.5),#5);
#61=GPS_FILTRATION_SPECIFICATION(#46,(#62));
#62=GPS_FILTER(GPS_FILTRATION_ENUMERATION(.GAUSSIAN.),(#63));
#63=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(800.),#64);
#64=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MICRO.,.METRE.));
#65=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(0.8),#5);";
    changed(
        "#46=FLATNESS_TOLERANCE('flat','',#40,#22);",
        &change(records),
        "",
    )
}

#[test]
fn gps_filters_belong_to_their_frames_in_their_own_units() {
    let read = gps_filters(str::to_owned);
    assert_eq!(read.skipped, []);
    let part = &read.parts[0];
    let frames = &part.ids.tolerances[1..];
    let [first, second, third] = frames else {
        panic!("{frames:?}");
    };
    assert_eq!((first.entity, second.entity, third.entity), (46, 47, 48));
    for (t, face) in part.pmi.tolerances[1..].iter().zip([12, 11, 13]) {
        assert_eq!(t.kind, ToleranceKind::Flatness);
        assert_eq!(t.value_mm, 0.020);
        assert_eq!(t.items, [FileItem::Face(face)]);
    }
    assert!(third.filters.is_empty());
    let length = |frame: &FrameIds, specification, filter| {
        let [f] = frame.filters.as_slice() else {
            panic!("{frame:?}");
        };
        assert_eq!(f.specification, specification);
        assert_eq!(f.filter, Some(filter));
        assert_eq!(f.kind, FilterKind::Gaussian);
        let [FilterParameter::Length(l)] = f.parameters.as_slice() else {
            panic!("{f:?}");
        };
        *l
    };
    let a = length(first, 61, 62);
    let b = length(second, 71, 72);
    assert_eq!((a.measure, a.unit, a.value()), (63, 64, 800.0));
    assert_eq!((b.measure, b.unit, b.value()), (73, 5, 2.5));
    assert_eq!((a.mm_per_unit(), b.mm_per_unit()), (0.001, 1.0));
    assert_eq!((a.mm(), b.mm()), (0.8, 2.5));
    let same = gps_filters(|s| s.replace("(#63)", "(#65)"));
    let c = length(&same.parts[0].ids.tolerances[1], 61, 62);
    assert_eq!((c.measure, c.unit, c.value()), (65, 5, 0.8));
    assert_eq!(c.mm(), a.mm());
}

#[test]
fn gps_filters_keep_both_list_orders() {
    for (values, want) in [("(#63,#73)", [0.8, 2.5]), ("(#73,#63)", [2.5, 0.8])] {
        let read = gps_filters(|s| {
            s.replace("(#63)", values).replace("(#62)", "(#67,#62)")
                + "#67=GPS_FILTER(GPS_FILTRATION_ENUMERATION(.CUTOFF_LENGTH.),(#65));"
        });
        let filters = &read.parts[0].ids.tolerances[1].filters;
        assert_eq!(filters.len(), 2);
        assert_eq!(filters[0].kind, FilterKind::CutoffLength);
        assert_eq!(filters[1].kind, FilterKind::Gaussian);
        let lengths = filters[1].parameters.iter().map(|p| match p {
            FilterParameter::Length(l) => l.mm(),
            _ => panic!("{p:?}"),
        });
        assert_eq!(lengths.collect::<Vec<_>>(), want);
    }
}

#[test]
fn gps_filters_unread_on_one_tolerance_are_not_absent() {
    for (old, new, id) in [
        (".GAUSSIAN.", ".INVENTED.", 62),
        ("GPS_FILTRATION_ENUMERATION", "OTHER_TYPE", 62),
        ("(#62)", "(#99)", 99),
    ] {
        let read = gps_filters(|s| {
            let (before, after) = s.split_once("#61=").unwrap();
            format!("{before}#61={}", after.replace(old, new))
        });
        let frames = &read.parts[0].ids.tolerances;
        assert_eq!(frames[2].filters[0].kind, FilterKind::Gaussian);
        assert!(frames[3].filters.is_empty());
        let frame = &frames[1];
        assert_eq!(frame.entity, 46);
        assert_eq!(frame.filters[0].filter, Some(id));
        assert_eq!(frame.filters[0].kind, FilterKind::Unread);
        assert!(!frame.filters_truncated());
        let affected = read.losses().find_map(|(t, l)| match l {
            Loss::Filter {
                specification: 61, ..
            } => Some(t),
            _ => None,
        });
        assert_eq!(affected, Some(46));
    }
    for bad in ["UNKNOWN_MEASURE(800.),#64", "LENGTH_MEASURE(800.),#99"] {
        let read = gps_filters(|s| s.replace("LENGTH_MEASURE(800.),#64", bad));
        let frame = &read.parts[0].ids.tolerances[1];
        assert_eq!(frame.entity, 46);
        let parameters = &frame.filters[0].parameters;
        assert_eq!(parameters, &[FilterParameter::Unread(Some(63))]);
    }
    let read = gps_filters(|s| s.replace("(#63)", "(#63,#99,#65)"));
    let filter = &read.parts[0].ids.tolerances[1].filters[0];
    assert!(matches!(
        filter.parameters.as_slice(),
        [
            FilterParameter::Length(_),
            FilterParameter::Unread(Some(99)),
            FilterParameter::Length(_)
        ]
    ));
}

/// A filter of the flatness #46, as the records `more`, and what is said of it: its
/// specification, its word and its values.
fn filters(more: &str) -> Vec<(u64, String, Vec<Option<f64>>)> {
    let whole = changed("", "", "");
    let mut got = changed("", "", more);
    assert_eq!(got.skipped, vec![], "{more}");
    // Only the source information of #46 can differ.
    let entries = &mut got.parts[0].ids.tolerances[1].filters;
    assert_eq!(entries.is_empty(), got.partial.is_empty(), "{more}");
    entries.clear();
    assert_eq!(got.parts, whole.parts, "{more}");
    let filter = |p: Partial| match (p.entity, p.lost) {
        (
            46,
            Loss::Filter {
                specification,
                word,
                lengths_mm,
                ..
            },
        ) => (specification, word, lengths_mm),
        other => panic!("{more}: {other:?}"),
    };
    got.partial.into_iter().map(filter).collect()
}

/// The filters a file states of a tolerance are said at that tolerance, each with its word and
/// values: a cut-off length of 0.8 mm, one in inches, and a number of undulations, which is no
/// length. Those of a feature or a property are not the tolerance's.
#[test]
fn the_filters_of_a_tolerance_are_said_with_it() {
    let cut_off = "#63=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(0.8),#5);";
    let said = |k, w: &str, v: &[Option<f64>]| (k, w.to_owned(), v.to_vec());
    let one = format!(
        "#61=GPS_FILTRATION_SPECIFICATION(#46,(#62));
#62=GPS_FILTER(GPS_FILTRATION_ENUMERATION(.GAUSSIAN.),(#63));{cut_off}"
    );
    assert_eq!(filters(&one), [said(61, "GAUSSIAN", &[Some(0.8)])]);
    // One that is listed twice is said once.
    let twice = one.replace("(#62)", "(#62,#62)");
    assert_eq!(filters(&twice), [said(61, "GAUSSIAN", &[Some(0.8)])]);
    // Two that differ in what is no length are two.
    let undulations = "#61=GPS_FILTRATION_SPECIFICATION(#46,(#62,#64));
#62=GPS_FILTER(GPS_FILTRATION_ENUMERATION(.CUTOFF_UPR.),(#65));
#64=GPS_FILTER(GPS_FILTRATION_ENUMERATION(.CUTOFF_UPR.),(#66));
#65=(MEASURE_WITH_UNIT(COUNT_MEASURE(50.),#67)RATIO_MEASURE_WITH_UNIT());
#66=(MEASURE_WITH_UNIT(COUNT_MEASURE(100.),#67)RATIO_MEASURE_WITH_UNIT());
#67=(NAMED_UNIT(*)RATIO_UNIT());";
    let got = changed("", "", undulations).partial;
    let of = |p: &Partial| match &p.lost {
        Loss::Filter { filter, .. } => *filter,
        other => panic!("{other:?}"),
    };
    assert_eq!(got.iter().map(of).collect::<Vec<_>>(), [Some(62), Some(64)]);
    // Two filters of one specification, and another specification.
    let more = format!(
        "#61=GPS_FILTRATION_SPECIFICATION(#46,(#62,#64));
#62=GPS_FILTER(GPS_FILTRATION_ENUMERATION(.SPLINE.),(#63));{cut_off}
#64=GPS_FILTER(GPS_FILTRATION_ENUMERATION(.CUTOFF_UPR.),(#65,#66));
#65=(MEASURE_WITH_UNIT(COUNT_MEASURE(50.),#67)RATIO_MEASURE_WITH_UNIT());
#66=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(0.1),#68);
#67=(NAMED_UNIT(*)RATIO_UNIT());
#68=(CONVERSION_BASED_UNIT('INCH',#69)LENGTH_UNIT()NAMED_UNIT(#70));
#69=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#5);
#70=DIMENSIONAL_EXPONENTS(1.,0.,0.,0.,0.,0.,0.);
#71=GPS_FILTRATION_SPECIFICATION(#46,(#72));
#72=GPS_FILTER(GEOMETRIC_TOLERANCE_MODIFIER(.PEAK_HEIGHT.),(#63));"
    );
    let got = filters(&more);
    let inch = got[1].2[1].unwrap();
    assert!((inch - 2.54).abs() < 1e-12, "{inch}");
    let want = [
        said(61, "SPLINE", &[Some(0.8)]),
        said(61, "CUTOFF_UPR", &[None, Some(inch)]),
        said(71, "PEAK_HEIGHT", &[Some(0.8)]),
    ];
    assert_eq!(got, want);
    for of in ["#22", "#1"] {
        assert_eq!(filters(&one.replace("(#46,", &format!("({of},"))), []);
    }
    // A tolerance that is not read has them too.
    let bare = format!("#60=GEOMETRIC_TOLERANCE('','',#40,#20);{one}").replace("(#46,", "(#60,");
    let got = changed("", "", &bare);
    let filter = Loss::Filter {
        specification: 61,
        filter: Some(62),
        word: "GAUSSIAN".into(),
        lengths_mm: vec![Some(0.8)],
    };
    assert_eq!(got.skipped[0].lost, [filter]);
}

/// A specification or a filter that is broken, is something else or leads back to itself, to the
/// tolerance or to its own specification is said without what cannot be read, and the tolerance
/// stays.
#[test]
fn a_filter_that_is_broken_or_leads_back_is_said_and_nothing_more() {
    let gaussian = "GPS_FILTRATION_ENUMERATION(.GAUSSIAN.)";
    let long = format!("GPS_FILTRATION_ENUMERATION(.{}.)", "A".repeat(300));
    let filter = |kind: &str, values: &str| {
        format!("#61=GPS_FILTRATION_SPECIFICATION(#46,(#62));#62=GPS_FILTER({kind},{values});")
    };
    let long_word = "A".repeat(200);
    let cases: [(String, &str, &[Option<f64>]); 15] = [
        // No filter, none that is there, and what is none.
        ("#61=GPS_FILTRATION_SPECIFICATION(#46);".into(), "", &[]),
        ("#61=GPS_FILTRATION_SPECIFICATION(#46,$);".into(), "", &[]),
        ("#61=GPS_FILTRATION_SPECIFICATION(#46,());".into(), "", &[]),
        (
            "#61=GPS_FILTRATION_SPECIFICATION(#46,(#99));".into(),
            "",
            &[],
        ),
        (
            "#61=GPS_FILTRATION_SPECIFICATION(#46,('x'));".into(),
            "",
            &[],
        ),
        // Itself, and the tolerance.
        (
            "#61=GPS_FILTRATION_SPECIFICATION(#46,(#61));".into(),
            "",
            &[],
        ),
        ("#61=GPS_FILTRATION_SPECIFICATION(#46,#46);".into(), "", &[]),
        // A filter without a word or values.
        (filter("$", "$"), "", &[]),
        (filter("'GAUSSIAN'", "()"), "", &[]),
        (filter(gaussian, "#40"), "GAUSSIAN", &[Some(0.1)]),
        (filter(&long, "()"), &long_word, &[]),
        // Values that lead back, to the filter, to its specification and to the tolerance.
        (filter(gaussian, "(#62,#61,#46)"), "GAUSSIAN", &[None; 3]),
        (filter(gaussian, "(#99,$,1.5)"), "GAUSSIAN", &[None; 3]),
        // A value whose unit is the value, and one whose unit is made of itself.
        (
            filter(gaussian, "(#63)") + "#63=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.),#63);",
            "GAUSSIAN",
            &[None],
        ),
        (
            filter(gaussian, "(#63)")
                + "#63=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.),#64);
#64=(CONVERSION_BASED_UNIT('X',#63)LENGTH_UNIT()NAMED_UNIT($));",
            "GAUSSIAN",
            &[None],
        ),
    ];
    for (more, word, values) in cases {
        let want = [(61, word.to_owned(), values.to_vec())];
        assert_eq!(filters(&more), want, "{more}");
    }
    // One of nothing, of itself or of what is not there is no tolerance's.
    for of in ["$", "#61", "#99", "'x'"] {
        let more = format!("#61=GPS_FILTRATION_SPECIFICATION({of},(#61));");
        assert_eq!(filters(&more), [], "{more}");
    }
}

/// The 65th distinct loss ends the report. Both the rest of that specification and
/// a later one still belong to the frame, in list order.
#[test]
fn gps_filters_outlast_the_loss_report() {
    let ids: Vec<_> = (100..167).rev().map(|id| format!("#{id}")).collect();
    let mut more = format!("#61=GPS_FILTRATION_SPECIFICATION(#46,({}));", ids.join(","));
    for id in 100..167 {
        more += &format!("#{id}=GPS_FILTER(GPS_FILTRATION_ENUMERATION(.GAUSSIAN.),(#40));");
    }
    more += "#71=GPS_FILTRATION_SPECIFICATION(#46,(#72));
#72=GPS_FILTER(GPS_FILTRATION_ENUMERATION(.CUTOFF_LENGTH.),(#6));";
    let read = changed("", "", &more);
    assert_eq!(read.partial.len(), 65);
    assert_eq!(read.partial[64], lost(46, Loss::More));
    let frame = &read.parts[0].ids.tolerances[1];
    assert!(!frame.filters_truncated());
    let (last, first) = frame.filters.split_last().unwrap();
    assert_eq!(first.len(), 67);
    for (f, id) in first.iter().zip((100..167).rev()) {
        assert_eq!((f.specification, f.filter), (61, Some(id)));
        assert_eq!(f.kind, FilterKind::Gaussian);
        let [FilterParameter::Length(l)] = f.parameters.as_slice() else {
            panic!("{f:?}");
        };
        assert_eq!((l.measure, l.mm()), (40, 0.1));
    }
    assert_eq!((last.specification, last.filter), (71, Some(72)));
    assert_eq!(last.kind, FilterKind::CutoffLength);
}

/// A frame holds 64 modifiers. With 64 more, the next loss overflows the report.
/// With 65 more, the report has already overflowed before the first filter.
#[test]
fn gps_filters_survive_a_frame_full_of_modifier_losses() {
    let more = "#61=GPS_FILTRATION_SPECIFICATION(#43,(#62,#99));
#62=GPS_FILTER(GPS_FILTRATION_ENUMERATION(.GAUSSIAN.),(#40));
#71=GPS_FILTRATION_SPECIFICATION(#43,(#72));
#72=GPS_FILTER(GPS_FILTRATION_ENUMERATION(.CUTOFF_LENGTH.),(#6));";
    for count in [128, 129] {
        let words: Vec<_> = (0..count).map(|k| format!(".W{k}.")).collect();
        let read = changed(
            "((.MAXIMUM_MATERIAL_REQUIREMENT.))POS",
            &format!("(({}))POS", words.join(",")),
            more,
        );
        assert_eq!(read.partial.len(), 65);
        assert_eq!(read.partial[63], lost(43, Loss::Modifier("W127".into())));
        assert_eq!(read.partial[64], lost(43, Loss::More));
        let frame = &read.parts[0].ids.tolerances[0];
        assert!(!frame.filters_truncated());
        let [first, broken, last] = frame.filters.as_slice() else {
            panic!("{frame:?}");
        };
        assert_eq!(first.kind, FilterKind::Gaussian);
        assert_eq!(broken.filter, Some(99));
        assert_eq!(broken.kind, FilterKind::Unread);
        assert_eq!((last.specification, last.filter), (71, Some(72)));
        assert_eq!(last.kind, FilterKind::CutoffLength);
        assert_eq!(last.parameters.len(), 1);
    }
}

#[test]
fn gps_filters_stay_on_the_lower_frame_that_names_them() {
    let read = gps_filters(|s| {
        let link = "#80=GEOMETRIC_TOLERANCE_RELATIONSHIP('composite','',#48,#46);";
        s.replace("'third','',#60,#30", "'third','',#60,#22") + link
    });
    let upper = &read.parts[0].ids.tolerances[2];
    assert_eq!(upper.entity, 48);
    assert!(upper.filters.is_empty());
    let [lower] = upper.lower.as_slice() else {
        panic!("{upper:?}");
    };
    assert_eq!(lower.entity, 46);
    assert_eq!(lower.filters.len(), 1);
    assert_eq!(lower.filters[0].filter, Some(62));
    assert_eq!(lower.filters[0].kind, FilterKind::Gaussian);
}

/// Once the file has no more room for entries, each affected frame still names its
/// first omitted reference. No measure need be read to do so.
#[test]
fn gps_filters_mark_the_first_omitted_entry_on_each_frame() {
    let entities = TEXT.lines().filter(|l| l.starts_with('#')).count() + 4;
    let limit = 16 * (entities + 1024);
    let list = "#62,".repeat(limit);
    let more = format!(
        "#61=GPS_FILTRATION_SPECIFICATION(#43,({list}#64,#62));
#62=GPS_FILTER(GPS_FILTRATION_ENUMERATION(.GAUSSIAN.),(#40));
#63=GPS_FILTRATION_SPECIFICATION(#46,(#62));
#64=GPS_FILTER(GPS_FILTRATION_ENUMERATION(.CUTOFF_LENGTH.),(#6));"
    );
    let read = changed("", "", &more);
    let frames = &read.parts[0].ids.tolerances;
    let (first, second) = (&frames[0], &frames[1]);
    assert!(first.filters_truncated());
    assert_eq!(first.filters.len(), limit + 1);
    let (marker, held) = first.filters.split_last().unwrap();
    assert!(held.iter().all(|f| !f.truncated));
    assert!(marker.truncated);
    assert_eq!((marker.specification, marker.filter), (61, Some(64)));
    assert_eq!(marker.kind, FilterKind::CutoffLength);
    assert!(second.filters_truncated());
    assert_eq!(second.filters.len(), 1);
    assert_eq!(second.filters[0].filter, Some(62));
    assert_eq!(second.filters[0].kind, FilterKind::Gaussian);
}

/// Thousands of specifications of one tolerance that name one filter of thousands of values: the
/// record's list ends where every record's does, and the read goes through no more than its room.
#[test]
fn the_filters_that_specifications_share_are_within_the_room_of_the_file() {
    let count = 3_000;
    let mut more = "#900=GPS_FILTER(GPS_FILTRATION_ENUMERATION(.GAUSSIAN.),(".to_owned();
    more += &vec!["#40"; count].join(",");
    more += "));";
    for k in 0..count {
        more += &format!("#{}=GPS_FILTRATION_SPECIFICATION(#46,(#900));\n", 1000 + k);
    }
    more += "#5000=GPS_FILTRATION_SPECIFICATION(#46,(#901));
#901=GPS_FILTER(GPS_FILTRATION_ENUMERATION(.CUTOFF_LENGTH.),(#40));";
    let mut got = changed("", "", &more);
    let frame = &mut got.parts[0].ids.tolerances[1];
    assert!(frame.filters_truncated());
    let entries = std::mem::take(&mut frame.filters);
    let (short, shared) = entries.split_last().unwrap();
    assert_eq!(shared.len(), count);
    assert_eq!(short.filter, Some(901));
    assert!(!short.truncated);
    assert_eq!(short.parameters.len(), 1);
    assert_eq!(got.parts, changed("", "", "").parts);
    let (last, filters) = got.partial.split_last().unwrap();
    assert_eq!(last, &lost(46, Loss::More));
    // 16 members for each entity and for 1024 more, of the 3001 each one asks for.
    let entities = TEXT.lines().filter(|l| l.starts_with('#')).count() + count + 3;
    let limit = 16 * (entities + 1024);
    assert_eq!(filters.len(), limit / (count + 1));
    for (k, entry) in shared.iter().enumerate() {
        assert_eq!(entry.specification, 1000 + k as u64);
        assert_eq!(entry.filter, Some(900));
        assert_eq!(entry.kind, FilterKind::Gaussian);
        assert_eq!(entry.truncated, k >= limit / count);
        let expected = if entry.truncated { 0 } else { count };
        assert_eq!(entry.parameters.len(), expected);
    }
}

/// A relationship from the plane to the toleranced feature, against the practice, is not named:
/// which of the two features is the plane is not told. The records are as without it.
#[test]
fn an_affected_plane_related_to_its_feature_the_other_way_round_is_not_named() {
    let whole = changed("", "", "");
    let more = "#60=SHAPE_ASPECT_RELATIONSHIP('','affected plane association',#24,#20);";
    let got = changed("", "", more);
    assert_eq!((&got.skipped, &got.partial), (&vec![], &vec![]));
    assert_eq!(got.parts, whole.parts);
}

/// Each single entity the reader has no record for is one entry with its kind; the file's drawn
/// callouts are one entry, with their number.
#[test]
fn each_entity_without_a_record_is_one_entry_with_its_kind() {
    let whole = changed("", "", "");
    let kind = |k: &str| Skip::Kind(k.to_owned());
    let cases = [
        (
            "#60=GEOMETRIC_TOLERANCE('bare','',#40,#20);",
            kind("GEOMETRIC_TOLERANCE"),
        ),
        (
            "#60=DIMENSIONAL_LOCATION_WITH_NORMAL_CONSTRAINT('distance','',#20,#22,(.OPPOSITE.));",
            kind("DIMENSIONAL_LOCATION_WITH_NORMAL_CONSTRAINT"),
        ),
        (
            "#60=DIMENSIONAL_LOCATION_WITH_DATUM_FEATURE('',$,#1,.T.,'distance','',#20,#22);",
            kind("DIMENSIONAL_LOCATION_WITH_DATUM_FEATURE"),
        ),
        (
            "#60=EXTERNALLY_DEFINED_DIMENSION_DEFINITION(#20,'thread','external size dimension',#99);",
            kind("EXTERNALLY_DEFINED_DIMENSION_DEFINITION"),
        ),
        (
            "#60=GROUP_GEOMETRIC_TOLERANCE_WITH_DATUM_SYSTEM_REFERENCE('g','',#40,#20,(#41));",
            kind("GROUP_GEOMETRIC_TOLERANCE_WITH_DATUM_SYSTEM_REFERENCE"),
        ),
        ("#60=DRAUGHTING_CALLOUT('',());", Skip::Callouts(1)),
        (
            "#60=DRAUGHTING_CALLOUT('',());
#61=LEADER_DIRECTED_CALLOUT('',());",
            Skip::Callouts(2),
        ),
    ];
    for (more, why) in cases {
        let got = changed("", "", more);
        let want = Skipped {
            entity: 60,
            why,
            lost: vec![],
        };
        assert_eq!(got.skipped, vec![want], "{more}");
        assert_eq!(got.partial, vec![], "{more}");
        assert_eq!(got.parts, whole.parts, "{more}");
    }
}

/// A label on a dimension's value is no tolerance principle: only the names of RP 4.1 Table 5 are.
#[test]
fn a_label_on_a_dimensions_value_is_no_tolerance_principle() {
    let named = |name: &str| {
        changed(
            "SHAPE_DIMENSION_REPRESENTATION('',(#51),$)",
            &format!("SHAPE_DIMENSION_REPRESENTATION('{name}',(#51),$)"),
            "",
        )
    };
    assert_eq!(named("Linear Size.17"), changed("", "", ""));
    for name in ["envelope requirement", "Envelope Requirement"] {
        let got = named(name);
        assert_eq!(got.partial, vec![], "{name}");
        let principle = got.parts[0].pmi.dimensions[0].principle;
        assert_eq!(principle, Some(Principle::Envelope), "{name}");
    }
}

/// What hangs on an entity that is skipped is said with it, not lost with it: here the free
/// state of a tolerance without items and of one without a kind.
#[test]
fn what_hangs_on_a_skipped_entity_is_said_with_it() {
    let free = "GEOMETRIC_TOLERANCE_WITH_MODIFIERS((.FREE_STATE.))";
    let more = format!(
        "#60=(FLATNESS_TOLERANCE()GEOMETRIC_TOLERANCE('','',#40,#24){free});
#61=(GEOMETRIC_TOLERANCE('','',#40,#20){free});"
    );
    let got = changed("", "", &more);
    let skipped = |entity, why| Skipped {
        entity,
        why,
        lost: vec![Loss::Modifier("FREE_STATE".into())],
    };
    assert_eq!(
        got.skipped,
        [
            skipped(60, Skip::NoItems),
            skipped(61, Skip::Kind("GEOMETRIC_TOLERANCE".into()))
        ]
    );
    assert_eq!(got.partial, vec![]);
    let entities: Vec<u64> = got.losses().map(|l| l.0).collect();
    assert_eq!(entities, [60, 61]);
}

/// A frame below another has its own entries, and one of no kind is named by its entity, with
/// the relationship that leads to it.
#[test]
fn a_frame_below_another_has_its_own_entries() {
    let frame = |record: &str| {
        format!(
            "#60=(GEOMETRIC_TOLERANCE('low','',#40,#20)\
{record}SOME_TOLERANCE(#6));
#61=GEOMETRIC_TOLERANCE_RELATIONSHIP('composite','',#43,#60);"
        )
    };
    let other = Loss::Entity("SOME_TOLERANCE".into());
    let got = changed("", "", &frame("POSITION_TOLERANCE()"));
    assert_eq!(got.skipped, vec![]);
    assert_eq!(got.partial, vec![lost(60, other.clone())]);
    assert_eq!(got.parts[0].pmi.tolerances[0].lower.len(), 1);

    let got = changed("", "", &frame(""));
    let kind = || Skip::Kind("GEOMETRIC_TOLERANCE".into());
    assert_eq!(
        got.skipped,
        [
            Skipped {
                entity: 61,
                why: kind(),
                lost: vec![],
            },
            Skipped {
                entity: 60,
                why: kind(),
                lost: vec![other],
            },
        ]
    );
    assert_eq!(got.partial, vec![]);
}

/// A zone form is the zone of its name: each of RP 4.1 Table 13's (in `tolerances.rs`), and any
/// other as it is, whatever blanks are around it. Where there is no form to read, or two zones,
/// that is one entry.
#[test]
fn a_zone_forms_name_is_its_zone_and_a_missing_one_is_said() {
    for (name, zone) in [
        ("Within a Cylinder ", Zone::WithinCylinder),
        // Said to have no name, which is not the same as a name that is not given (below).
        ("", Zone::Unknown),
        ("unknown", Zone::Unknown),
        (" some other zone", Zone::Named("some other zone".into())),
    ] {
        let got = changed("cylindrical or circular", name, "");
        assert_eq!((got.skipped, got.partial), (vec![], vec![]), "{name}");
        assert_eq!(got.parts[0].pmi.tolerances[0].zone, zone, "{name}");
    }
    // A zone whose form is not there, and a tolerance of two zones of different shapes: the
    // last is kept, as it was, and the other said.
    let got = changed("'cylindrical or circular'", "$", "");
    assert_eq!(got.parts[0].pmi.tolerances[0].zone, Zone::Unknown);
    assert_eq!(got.partial, vec![lost(43, Loss::ZoneForm(String::new()))]);
    let got = changed("(#43),#44)", "(#43),#99)", "");
    assert_eq!(got.parts[0].pmi.tolerances[0].zone, Zone::Unknown);
    assert_eq!(got.partial, vec![lost(43, Loss::ZoneForm(String::new()))]);
    let got = changed(
        "",
        "",
        "#60=TOLERANCE_ZONE_FORM('spherical');\n#61=TOLERANCE_ZONE('',$,#1,.F.,(#43),#60);",
    );
    assert_eq!(got.parts[0].pmi.tolerances[0].zone, Zone::SphericalDiameter);
    let want = Loss::ZoneForm("cylindrical or circular".into());
    assert_eq!(got.partial, vec![lost(43, want)]);
}

/// Two datums of one part with the same letters: the part has the entity of each, and of the one the
/// frame names, and the pair is one entry. The same letters on another part are no pair.
#[test]
fn datums_of_the_same_letters_are_told_apart_by_their_entity() {
    let second = "#60=DATUM_FEATURE('',$,#1,.T.);
#61=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#60,#10,#12);
#62=DATUM('',$,#1,.F.,'A');
#63=SHAPE_ASPECT_RELATIONSHIP('',$,#60,#62);";
    for (part, named, want) in [("#1", "#32", 32), ("#1", "#62", 62), ("#2", "#32", 32)] {
        let more = format!(
            "#2=PRODUCT_DEFINITION_SHAPE('','',$);\n{}",
            second.replace("$,#1,", &format!("$,{part},"))
        );
        let got = changed(
            "$,#1,.F.,#32,(SIMPLE",
            &format!("$,#1,.F.,{named},(SIMPLE"),
            &more,
        );
        assert_eq!(got.skipped, vec![]);
        let datums: Vec<_> = got
            .parts
            .iter()
            .flat_map(|p| p.pmi.datums.iter().zip(&p.ids.datums))
            .map(|(d, id)| (d.letters.as_str(), *id))
            .collect();
        assert_eq!(datums, [("A", 32), ("A", 62)]);
        assert_eq!(got.parts[0].ids.tolerances[0].datums, [want]);
        let pair = Loss::DuplicateDatumLetters {
            letters: "A".into(),
            first: 32,
        };
        let partial = if part == "#1" {
            vec![lost(62, pair)]
        } else {
            vec![]
        };
        assert_eq!(got.partial, partial);
    }
}

/// The same word can be a modifier of either the tolerance or datum A. A type, when
/// supplied, has to agree with its place even if a valid entry repeats the word.
#[test]
fn a_modifiers_type_must_match_its_place() {
    let datum = "SIMPLE_DATUM_REFERENCE_MODIFIER";
    let tolerance = "GEOMETRIC_TOLERANCE_MODIFIER";
    let word = "MAXIMUM_MATERIAL_REQUIREMENT";
    let plain = format!(".{word}.");
    let on_a = format!("{datum}({plain})");
    let on_frame = format!("{tolerance}({plain})");
    let read = |a: &str, frame: &str| {
        changed_twice(
            (&on_a, a),
            (
                "((.MAXIMUM_MATERIAL_REQUIREMENT.))POS",
                &format!("(({frame}))POS"),
            ),
            "",
        )
    };
    let whole = changed("", "", "");
    assert_eq!(read(&plain, &plain), whole);
    assert_eq!(read(&on_a, &on_frame), whole);

    let wrong = |datum: Option<&str>, supplied: &str| {
        lost(
            43,
            Loss::ModifierType {
                datum: datum.map(str::to_owned),
                word: word.into(),
                supplied: supplied.into(),
                value_mm: None,
            },
        )
    };
    let mut swapped = whole.clone();
    let t = &mut swapped.parts[0].pmi.tolerances[0];
    t.modifiers.clear();
    t.datums[0].references[0].modifiers.clear();
    swapped.partial = vec![wrong(None, datum), wrong(Some("A"), tolerance)];
    assert_eq!(read(&on_frame, &on_a), swapped);

    // Neither a valid copy of the word nor a later, different material hides the error.
    let a = format!("{on_frame},{on_a}");
    let mut kept = whole;
    kept.partial = swapped.partial;
    assert_eq!(read(&a, &format!("{plain},{on_a}")), kept);
    let frame = format!(".FREE_STATE.,{on_a},.LEAST_MATERIAL_REQUIREMENT.");
    kept.parts[0].pmi.tolerances[0].modifiers = vec![
        ToleranceModifier::FreeState,
        ToleranceModifier::LeastMaterial,
    ];
    assert_eq!(read(&a, &frame), kept);
}

/// A wrong type on a common datum belongs to the compartment. One on a valued
/// modifier of B names B and keeps the length in the report.
#[test]
fn a_wrong_modifier_type_names_the_datum_that_carried_it() {
    let got = changed(
        "#32,(SIMPLE_DATUM_REFERENCE_MODIFIER(.MAXIMUM_MATERIAL_REQUIREMENT.))",
        "COMMON_DATUM_LIST((#60,#61)),(OTHER_TYPE(.FREE_STATE.),.TRANSLATION.)",
        "#60=DATUM_REFERENCE_ELEMENT('',$,#1,.F.,#32,(SIMPLE_DATUM_REFERENCE_MODIFIER(.NEW_WORD.)));
#61=DATUM_REFERENCE_ELEMENT('',$,#1,.F.,#62,(#63,#64));
#62=DATUM('',$,#1,.F.,'B');
#63=DATUM_REFERENCE_MODIFIER_WITH_VALUE(SIMPLE_DATUM_REFERENCE_MODIFIER(.DISTANCE.),#7);
#64=DATUM_REFERENCE_MODIFIER_WITH_VALUE(DATUM_REFERENCE_MODIFIER_TYPE(.DISTANCE.),#6);",
    );
    assert!(got.skipped.is_empty());
    let c = &got.parts[0].pmi.tolerances[0].datums[0];
    assert_eq!(c.modifiers, [DatumModifier::Translation]);
    assert_eq!(
        c.references[0].modifiers,
        [DatumModifier::Other("NEW_WORD".into())]
    );
    assert_eq!(
        c.references[1].modifiers,
        [DatumModifier::Valued {
            kind: scx_step::pmi::DatumValue::Distance,
            value_mm: 25.0,
        }]
    );
    assert_eq!(
        got.partial,
        [
            lost(
                43,
                Loss::ModifierType {
                    datum: Some(String::new()),
                    word: "FREE_STATE".into(),
                    supplied: "OTHER_TYPE".into(),
                    value_mm: None,
                }
            ),
            lost(
                43,
                Loss::ModifierType {
                    datum: Some("B".into()),
                    word: "DISTANCE".into(),
                    supplied: "SIMPLE_DATUM_REFERENCE_MODIFIER".into(),
                    value_mm: Some(12.0),
                }
            ),
        ]
    );
}

/// A wrong type is also a loss when the tolerance itself cannot be read. A material
/// word in that type must not count as one of the material modifiers held on a skip.
#[test]
fn a_skipped_tolerance_reports_a_wrong_modifier_type() {
    let kind = "GEOMETRIC_TOLERANCE_WITH_MODIFIERS";
    let supplied = "SIMPLE_DATUM_REFERENCE_MODIFIER";
    let word = "MAXIMUM_MATERIAL_REQUIREMENT";
    let (_, losses) = bare(&format!("{kind}('bare','',#40,#20,({supplied}(.{word}.)))"));
    assert_eq!(
        losses,
        [Loss::ModifierType {
            datum: None,
            word: word.into(),
            supplied: supplied.into(),
            value_mm: None,
        }]
    );
}

/// Compatibility: a right type is read in small letters too, and on a datum by the name of the select
/// its attribute has, `DATUM_REFERENCE_MODIFIER`, which Part 21 does not write (it has the type
/// chosen). That one is no type of a tolerance's modifier or of the kind of one with a value.
#[test]
fn compatibility_a_datum_modifier_is_read_by_the_name_of_its_select() {
    let on_a = "SIMPLE_DATUM_REFERENCE_MODIFIER(.MAXIMUM_MATERIAL_REQUIREMENT.)";
    let on_frame = "((.MAXIMUM_MATERIAL_REQUIREMENT.))POS";
    let whole = changed("", "", "");
    let read = |a: &str, frame: &str| {
        let frame = format!("(({frame}))POS");
        changed_twice((on_a, a), (on_frame, &frame), "")
    };
    assert_eq!(
        read(
            "simple_datum_reference_modifier(.maximum_material_requirement.)",
            "geometric_tolerance_modifier(.maximum_material_requirement.)",
        ),
        whole
    );
    let select = "DATUM_REFERENCE_MODIFIER(.MAXIMUM_MATERIAL_REQUIREMENT.)";
    assert_eq!(read(select, ".MAXIMUM_MATERIAL_REQUIREMENT."), whole);

    let wrong = |datum: Option<&str>, word: &str, value_mm| {
        lost(
            43,
            Loss::ModifierType {
                datum: datum.map(str::to_owned),
                word: word.into(),
                supplied: "DATUM_REFERENCE_MODIFIER".into(),
                value_mm,
            },
        )
    };
    let got = read(on_a, select);
    assert_eq!(
        got.partial,
        [wrong(None, "MAXIMUM_MATERIAL_REQUIREMENT", None)]
    );
    let got = changed(
        on_a,
        "#60",
        "#60=DATUM_REFERENCE_MODIFIER_WITH_VALUE(DATUM_REFERENCE_MODIFIER(.DISTANCE.),#7);",
    );
    assert_eq!(got.partial, [wrong(Some("A"), "DISTANCE", Some(12.0))]);
}

/// Wrong types count towards the 64 modifiers a record holds, and their losses towards the 64 it
/// lists: a right word after 64 wrong ones is said to be past the record, never dropped in
/// silence, and 65 losses end in [`Loss::More`].
#[test]
fn many_wrong_modifier_types_stay_within_the_limits() {
    let on_a = "SIMPLE_DATUM_REFERENCE_MODIFIER(.MAXIMUM_MATERIAL_REQUIREMENT.)";
    let on_frame = "((.MAXIMUM_MATERIAL_REQUIREMENT.))POS";
    let read = |a: &str, frame: &str| {
        let frame = format!("(({frame}))POS");
        changed_twice((on_a, a), (on_frame, &frame), "")
    };
    let wrong = |datum: Option<&str>, word: &str| {
        lost(
            43,
            Loss::ModifierType {
                datum: datum.map(str::to_owned),
                word: word.into(),
                supplied: "OTHER_TYPE".into(),
                value_mm: None,
            },
        )
    };
    let (free, plain) = ("FREE_STATE", ".FREE_STATE.");
    let same = |n: usize| format!("{}{plain}", "OTHER_TYPE(.FREE_STATE.),".repeat(n));

    // The 64th entry is held, the 65th is not; the same wrong one is said once.
    let got = read(&same(63), &same(63));
    let t = &got.parts[0].pmi.tolerances[0];
    assert_eq!(t.modifiers, [ToleranceModifier::FreeState]);
    assert_eq!(
        t.datums[0].references[0].modifiers,
        [DatumModifier::FreeState]
    );
    assert_eq!(got.partial, [wrong(None, free), wrong(Some("A"), free)]);
    let got = read(&same(64), &same(64));
    let t = &got.parts[0].pmi.tolerances[0];
    assert!(t.modifiers.is_empty() && t.datums[0].references[0].modifiers.is_empty());
    let past = Loss::DatumModifier {
        letters: "A".into(),
        word: free.into(),
        value_mm: None,
    };
    assert_eq!(
        got.partial,
        [
            wrong(None, free),
            lost(43, Loss::Modifier(free.into())),
            wrong(Some("A"), free),
            lost(43, past),
        ]
    );

    let words: Vec<String> = (0..70).map(|i| format!("W{i}")).collect();
    let each: Vec<String> = words.iter().map(|w| format!("OTHER_TYPE(.{w}.)")).collect();
    let got = read(on_a, &each.join(","));
    let mut said: Vec<Partial> = words[..64].iter().map(|w| wrong(None, w)).collect();
    said.push(lost(43, Loss::More));
    assert_eq!(got.partial, said);
    assert!(got.parts[0].pmi.tolerances[0].modifiers.is_empty());
}

/// The modifiers of a common datum's own references are held with the datum each is on.
#[test]
fn a_common_datums_modifiers_are_with_their_datum() {
    let got = changed(
        "#32,(SIMPLE_DATUM_REFERENCE_MODIFIER(.MAXIMUM_MATERIAL_REQUIREMENT.))",
        "COMMON_DATUM_LIST((#60,#61)),$",
        "#60=DATUM_REFERENCE_ELEMENT('',$,#1,.F.,#32,$);
#61=DATUM_REFERENCE_ELEMENT('',$,#1,.F.,#32,(SIMPLE_DATUM_REFERENCE_MODIFIER(.FREE_STATE.)));",
    );
    assert_eq!((&got.skipped, &got.partial), (&vec![], &vec![]));
    let datums = &got.parts[0].pmi.tolerances[0].datums[0].references;
    let modifiers: Vec<_> = datums.iter().map(|d| d.modifiers.as_slice()).collect();
    assert_eq!(modifiers, [&[][..], &[DatumModifier::FreeState]]);
}

/// The compartment has its own material and distance, independent of B's material.
/// A simple instance and a complex one give the same references and the same entity ids.
#[test]
fn the_common_datum_and_its_elements_keep_their_own_modifiers() {
    let old = "DATUM_REFERENCE_COMPARTMENT('',$,#1,.F.,#32,(SIMPLE_DATUM_REFERENCE_MODIFIER(.MAXIMUM_MATERIAL_REQUIREMENT.)))";
    let args = "COMMON_DATUM_LIST((#60,#61)),(SIMPLE_DATUM_REFERENCE_MODIFIER(.LEAST_MATERIAL_REQUIREMENT.),#63)";
    let more = "#60=DATUM_REFERENCE_ELEMENT('',$,#1,.F.,#32,$);
#61=DATUM_REFERENCE_ELEMENT('',$,#1,.F.,#62,(SIMPLE_DATUM_REFERENCE_MODIFIER(.MAXIMUM_MATERIAL_REQUIREMENT.)));
#62=DATUM('',$,#1,.F.,'B');
#63=DATUM_REFERENCE_MODIFIER_WITH_VALUE(.DISTANCE.,#7);";
    let simple = format!("DATUM_REFERENCE_COMPARTMENT('',$,#1,.F.,{args})");
    let complex = format!(
        "(DATUM_REFERENCE_COMPARTMENT()GENERAL_DATUM_REFERENCE({args})SHAPE_ASPECT('',$,#1,.F.))"
    );
    let got = changed(old, &simple, more);
    assert_eq!(got, changed(old, &complex, more));
    assert_eq!((&got.skipped, &got.partial), (&vec![], &vec![]));
    assert_eq!(got.parts[0].ids.tolerances[0].datums, [32, 62]);
    let c = &got.parts[0].pmi.tolerances[0].datums[0];
    assert_eq!(
        c.references,
        [one("A", None), one("B", Some(Material::Maximum))]
    );
    assert_eq!(
        c.modifiers,
        [
            DatumModifier::LeastMaterial,
            DatumModifier::Valued {
                kind: scx_step::pmi::DatumValue::Distance,
                value_mm: 12.0,
            },
        ]
    );
}

/// The limit of 64 applies separately to the list and each of its elements. Beyond it
/// the modifier is a loss of the common datum.
#[test]
fn the_common_datums_own_modifiers_have_the_same_bound_as_an_elements() {
    let old = "#32,(SIMPLE_DATUM_REFERENCE_MODIFIER(.MAXIMUM_MATERIAL_REQUIREMENT.))";
    let more = "#60=DATUM_REFERENCE_ELEMENT('',$,#1,.F.,#32,(SIMPLE_DATUM_REFERENCE_MODIFIER(.FREE_STATE.)));
#61=DATUM_REFERENCE_ELEMENT('',$,#1,.F.,#62,$);
#62=DATUM('',$,#1,.F.,'B');";
    let full = "SIMPLE_DATUM_REFERENCE_MODIFIER(.BASIC.),".repeat(64);
    let own = format!("({full}SIMPLE_DATUM_REFERENCE_MODIFIER(.FREE_STATE.))");
    let got = changed(old, &format!("COMMON_DATUM_LIST((#60,#61)),{own}"), more);
    assert_eq!(got.skipped, vec![]);
    let c = &got.parts[0].pmi.tolerances[0].datums[0];
    assert_eq!(c.modifiers, [DatumModifier::Basic]);
    assert_eq!(c.references[0].modifiers, [DatumModifier::FreeState]);
    assert_eq!(
        got.partial,
        [lost(
            43,
            Loss::DatumModifier {
                letters: String::new(),
                word: "FREE_STATE".into(),
                value_mm: None,
            }
        )]
    );
}

/// The schema asks for two elements. A list of one still says which datum is meant and reads as
/// that datum with the element's modifiers. Where the list has modifiers of its own beside them,
/// a single datum has no second place for those: the tolerance is skipped and they are said. An
/// empty list names no datum.
#[test]
fn a_common_datum_list_of_one_is_its_datum() {
    let old = "#32,(SIMPLE_DATUM_REFERENCE_MODIFIER(.MAXIMUM_MATERIAL_REQUIREMENT.))";
    let more = "#60=DATUM_REFERENCE_ELEMENT('',$,#1,.F.,#32,(SIMPLE_DATUM_REFERENCE_MODIFIER(.FREE_STATE.)));";
    let a = DatumRef {
        modifiers: vec![DatumModifier::FreeState],
        ..one("A", None)
    };
    for own in ["$", "()"] {
        let got = changed(old, &format!("COMMON_DATUM_LIST((#60)),{own}"), more);
        assert_eq!((&got.skipped, &got.partial), (&vec![], &vec![]), "{own}");
        let datums = &got.parts[0].pmi.tolerances[0].datums;
        assert_eq!(datums[..], [a.clone().into()], "{own}");
    }
    let said = |word: &str, letters: &str| Loss::DatumModifier {
        letters: letters.into(),
        word: word.into(),
        value_mm: None,
    };
    let own = "(SIMPLE_DATUM_REFERENCE_MODIFIER(.BASIC.))";
    for (list, lost) in [
        ("(#60)", vec![said("BASIC", ""), said("FREE_STATE", "A")]),
        ("()", vec![said("BASIC", "")]),
    ] {
        let got = changed(old, &format!("COMMON_DATUM_LIST({list}),{own}"), more);
        let [skipped] = &got.skipped[..] else {
            panic!("{list}: {:?}", got.skipped)
        };
        assert_eq!(skipped.why, Skip::DatumReference, "{list}");
        assert_eq!(skipped.lost, lost, "{list}");
    }
}

/// The first element names a feature instead of a datum. The skipped tolerance lists
/// the compartment's modifiers, including a material modifier.
#[test]
fn a_common_datums_own_material_modifier_is_said_with_the_skipped_tolerance() {
    for (word, more) in [
        ("MAXIMUM_MATERIAL_REQUIREMENT", None),
        ("LEAST_MATERIAL_REQUIREMENT", Some("FREE_STATE")),
    ] {
        let mut own = format!("SIMPLE_DATUM_REFERENCE_MODIFIER(.{word}.)");
        if let Some(m) = more {
            own += &format!(",SIMPLE_DATUM_REFERENCE_MODIFIER(.{m}.)");
        }
        let got = changed(
            "#32,(SIMPLE_DATUM_REFERENCE_MODIFIER(.MAXIMUM_MATERIAL_REQUIREMENT.))",
            &format!("COMMON_DATUM_LIST((#60,#61)),({own})"),
            "#60=DATUM_REFERENCE_ELEMENT('',$,#1,.F.,#30,$);
#61=DATUM_REFERENCE_ELEMENT('',$,#1,.F.,#32,(SIMPLE_DATUM_REFERENCE_MODIFIER(.MAXIMUM_MATERIAL_REQUIREMENT.)));",
        );
        let said = |word: &str| Loss::DatumModifier {
            letters: String::new(),
            word: word.into(),
            value_mm: None,
        };
        let want = Skipped {
            entity: 43,
            why: Skip::DatumReference,
            lost: [word].into_iter().chain(more).map(said).collect(),
        };
        assert_eq!(got.skipped, vec![want]);
    }
}

/// Two datums of the same letters that no feature establishes are no records, and are said to
/// be a pair all the same: an entry of `Read::partial` that no record joins.
#[test]
fn a_pair_of_datums_without_a_record_is_said_too() {
    let got = changed(
        "",
        "",
        "#60=DATUM('',$,#1,.F.,'Q');\n#61=DATUM('',$,#1,.F.,'Q');",
    );
    let pair = Loss::DuplicateDatumLetters {
        letters: "Q".into(),
        first: 60,
    };
    assert_eq!(got.partial, vec![lost(61, pair)]);
    let records = got.parts[0].ids.records();
    assert_eq!((records.get(&60), records.get(&61)), (None, None));
}

/// A simple tolerance of a kind the reader has no record for is skipped, and counts as the
/// tolerance and the element the file's own figures have it as.
#[test]
fn a_skipped_tolerance_of_no_kind_accounts_for_the_files_counts() {
    let datum = "GEOMETRIC_TOLERANCE_WITH_DATUM_REFERENCE('bare','',#40,#20,(#42))";
    for bare in [
        "GEOMETRIC_TOLERANCE('bare','',#40,#20)",
        datum,
        "GEOMETRIC_TOLERANCE_WITH_MODIFIERS('bare','',#40,#20,(.FREE_STATE.))",
        "GEOMETRIC_TOLERANCE_WITH_DEFINED_UNIT('bare','',#40,#20,#6)",
        "GEOMETRIC_TOLERANCE_WITH_DEFINED_AREA_UNIT('bare','',#40,#20,#6,.CIRCULAR.,$)",
        "GEOMETRIC_TOLERANCE_WITH_MAXIMUM_TOLERANCE('bare','',#40,#20,(.FREE_STATE.),#6)",
        "UNEQUALLY_DISPOSED_GEOMETRIC_TOLERANCE('bare','',#40,#20,#6)",
        "MODIFIED_GEOMETRIC_TOLERANCE('bare','',#40,#20,.MAXIMUM_MATERIAL_CONDITION.)",
        "GROUP_GEOMETRIC_TOLERANCE_WITH_DATUM_SYSTEM_REFERENCE('bare','',#40,#20,(#42))",
        "(GEOMETRIC_TOLERANCE('bare','',#40,#20)\
         GROUP_GEOMETRIC_TOLERANCE_WITH_DATUM_SYSTEM_REFERENCE((#42)))",
    ] {
        let (data, end) = TEXT.rsplit_once("ENDSEC;").unwrap();
        // Two tolerances, a datum and a size are read.
        let text = format!(
            "{data}#60={bare};
#61=INTEGER_REPRESENTATION_ITEM('number of geometric tolerances',3.);
#62=INTEGER_REPRESENTATION_ITEM('number of semantic pmi elements',5.);
#63=PROPERTY_DEFINITION('pmi validation property','',#1);
#64=REPRESENTATION('',(#61,#62),$);
#65=PROPERTY_DEFINITION_REPRESENTATION(#63,#64);
ENDSEC;{end}"
        );
        let ex = parse(&text).unwrap().exchange;
        let got = read_pmi(&ex);
        assert_eq!(got.skipped.len(), 1, "{bare}");
        let found = counts::check(&ex, &got).mismatches;
        let is: Vec<_> = found
            .iter()
            .map(|m| (m.count, m.stated, m.read, m.skipped, m.accounted()))
            .collect();
        let want = [
            (Count::Tolerances, 3, 2, 1, true),
            (Count::Elements, 5, 4, 1, true),
        ];
        assert_eq!(is, want, "{bare}");
    }
}

/// A simple dimension of a kind the reader has no record for counts as what the file's own
/// figures have it as; written complex it names the dimension it also is and is read as that,
/// with its kind said.
#[test]
fn a_skipped_dimension_accounts_for_the_files_counts() {
    let normal = "DIMENSIONAL_LOCATION_WITH_NORMAL_CONSTRAINT";
    let defined = "EXTERNALLY_DEFINED_DIMENSION_DEFINITION";
    let on_datum = "DIMENSIONAL_LOCATION_WITH_DATUM_FEATURE";
    // The figures: sizes, locations, datum features. A size and a datum are read.
    for (kind, own, figures) in [
        (normal, "'','',#20,#22,(.OPPOSITE.)", [1, 1, 1]),
        (
            defined,
            "#20,'diameter','external size dimension',#99",
            [2, 0, 1],
        ),
        (on_datum, "'',$,#1,.T.,'','',#20,#22", [1, 1, 2]),
    ] {
        let [sizes, locations, datums] = figures;
        let (data, end) = TEXT.rsplit_once("ENDSEC;").unwrap();
        let text = format!(
            "{data}#60={kind}({own});
#61=INTEGER_REPRESENTATION_ITEM('number of dimensional sizes',{sizes}.);
#62=INTEGER_REPRESENTATION_ITEM('number of dimensional locations',{locations}.);
#63=INTEGER_REPRESENTATION_ITEM('number of datum features',{datums}.);
#64=PROPERTY_DEFINITION('pmi validation property','',#1);
#65=REPRESENTATION('',(#61,#62,#63),$);
#66=PROPERTY_DEFINITION_REPRESENTATION(#64,#65);
ENDSEC;{end}"
        );
        let ex = parse(&text).unwrap().exchange;
        let got = read_pmi(&ex);
        let skipped: Vec<_> = got.skipped.iter().map(|s| (s.entity, &s.why)).collect();
        assert_eq!(skipped, [(60, &Skip::Kind(kind.into()))]);
        let found = counts::check(&ex, &got).mismatches;
        assert!(!found.is_empty(), "{kind}");
        assert!(found.iter().all(counts::Mismatch::accounted), "{found:?}");
        assert!(found.iter().all(|m| m.skipped == 1), "{found:?}");
    }
    let value = "#61=DIMENSIONAL_CHARACTERISTIC_REPRESENTATION(#60,#52);";
    for (kind, complex) in [
        (
            normal,
            format!(
                "(DIMENSIONAL_LOCATION(){normal}((.OPPOSITE.))DIRECTED_DIMENSIONAL_LOCATION()\
                 SHAPE_ASPECT_RELATIONSHIP('linear distance','',#20,#22))"
            ),
        ),
        (
            defined,
            format!("(DIMENSIONAL_SIZE(#20,'diameter')EXTERNALLY_DEFINED_ITEM('',#99){defined}())"),
        ),
    ] {
        let got = changed("", "", &format!("#60={complex};{value}"));
        assert_eq!(got.skipped, vec![], "{complex}");
        let said = lost(60, Loss::Entity(kind.into()));
        assert!(got.partial.contains(&said), "{:?}", got.partial);
        assert!(got.parts[0].ids.records().contains_key(&60));
    }
}

/// A file scx writes, with a record of every kind, a zone not known, a common datum, a frame
/// below another and a datum target, reads back with nothing said; [`on_bodies`] passes on what
/// is said of a file that has something.
#[test]
fn a_written_file_has_no_entry_and_the_entries_come_along_onto_the_bodies() {
    let (bodies, mut pmi) = every_kind();
    pmi.tolerances[5].zone = Zone::Unknown;
    pmi.tolerances[1].datums = vec![Compartment::new(vec![
        one("A", None),
        one("B", Some(Material::Maximum)),
    ])];
    let mut lower = pmi.tolerances[2].clone();
    lower.value_mm = 0.1;
    pmi.tolerances[2].lower = vec![lower];
    pmi.targets = vec![target(&pmi, "A", "1", TargetShape::Point)];
    let w = export(&bodies, pmi.clone()).unwrap();
    let text = w.clone().into_parts().0.text;
    let (ex, imp) = read_back(&text);
    let got = read_pmi(&ex);
    assert_eq!(got.skipped, vec![]);
    assert_eq!(got.partial, vec![]);
    assert_eq!(got.parts[0].pmi, on_file(&w, &pmi));
    let on = on_bodies(&got, &imp.built);
    assert_eq!((on.skipped, on.partial), (vec![], vec![]));
    assert_eq!(on.parts.len(), 1);
    assert_eq!(on.parts[0].left, vec![]);

    let read = changed(
        "((.MAXIMUM_MATERIAL_REQUIREMENT.))POS",
        "((.FREE_STATE.))SOME_TOLERANCE(#6)POS",
        "#60=GEOMETRIC_TOLERANCE('bare','',#40,#20);",
    );
    assert_eq!((read.skipped.len(), read.partial.len()), (1, 1));
    let on = on_bodies(&read, &[]);
    assert_eq!(on.parts[0].shape, 1);
    assert_eq!((on.skipped, on.partial), (read.skipped, read.partial));
}

/// Two datums A of one part, on a face each (#13 and #12), with a target of the same number each
/// (on #11 and #12) and a frame each (#43 and #81). Before the second frame two are skipped: one
/// has no items, one names the second A and then no `DATUM`.
const TWO_DATUMS_A: &str = "#60=DATUM_FEATURE('',$,#1,.T.);
#61=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#60,#10,#12);
#62=DATUM('',$,#1,.F.,'A');
#63=SHAPE_ASPECT_RELATIONSHIP('',$,#60,#62);
#64=DATUM_TARGET('','area',#1,.T.,'1');
#65=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#64,#10,#11);
#66=SHAPE_ASPECT_RELATIONSHIP('',$,#64,#32);
#67=DATUM_TARGET('','area',#1,.T.,'1');
#68=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#67,#10,#12);
#69=SHAPE_ASPECT_RELATIONSHIP('',$,#67,#62);
#70=DATUM_REFERENCE_COMPARTMENT('',$,#1,.F.,#62,$);
#71=DATUM_REFERENCE_COMPARTMENT('',$,#1,.F.,#30,$);
#72=DATUM_SYSTEM('A',$,#1,.F.,(#70));
#73=DATUM_SYSTEM('A|?',$,#1,.F.,(#70,#71));
#79=PERPENDICULARITY_TOLERANCE('no items','',#40,#24,(#72));
#80=PERPENDICULARITY_TOLERANCE('no datum','',#40,#22,(#73));
#81=PERPENDICULARITY_TOLERANCE('perp','',#40,#22,(#72));";

/// The names, by `DATUM`, of the frames' first references and of the targets.
fn named_by(ids: &RecordIds) -> (Vec<Option<u64>>, &[u64]) {
    let first = |f: &FrameIds| f.datums.first().copied();
    (ids.tolerances.iter().map(first).collect(), &ids.targets)
}

/// With two datums of the same letters each frame and each target keeps the one it names, where
/// others are skipped before it, where a datum is not read, and where records do not come in on
/// the bodies: a datum that is not there is found by nobody, not taken for the other.
#[test]
fn a_reference_never_goes_over_to_another_datum_of_its_letters() {
    let whole = changed("", "", TWO_DATUMS_A);
    let skipped: Vec<_> = whole.skipped.iter().map(|s| (s.entity, &s.why)).collect();
    assert_eq!(skipped, [(79, &Skip::NoItems), (80, &Skip::DatumReference)]);
    let ids = &whole.parts[0].ids;
    assert_eq!(ids.datums, [32, 62]);
    assert_eq!(
        named_by(ids),
        (vec![Some(32), None, Some(62)], &[32, 62][..])
    );
    assert_eq!((ids.datum(32), ids.datum(62)), (Some(0), Some(1)));

    // The first A's feature names no face: it is skipped, and the frame on it still says #32.
    let read = changed("#30,#10,#13)", "#30,#10,#99)", TWO_DATUMS_A);
    assert_eq!(read.skipped[0].entity, 30);
    let ids = &read.parts[0].ids;
    assert_eq!(ids.datums, [62]);
    assert_eq!(
        named_by(ids),
        (vec![Some(32), None, Some(62)], &[32, 62][..])
    );
    assert_eq!((ids.datum(32), ids.datum(62)), (None, Some(0)));

    // On a body with the faces `came`, whatever else it has.
    let (bodies, pmi) = every_kind();
    let mut built = read_back(&export(&bodies, pmi).unwrap().into_parts().0.text)
        .1
        .built;
    built.truncate(1);
    let face = built[0].faces[0].1;
    let mut on = |came: &[u64]| {
        built[0].faces = came.iter().map(|id| (*id, face)).collect();
        on_bodies(&whole, &built).parts.remove(0)
    };
    // Not the first A's (#13).
    let part = on(&[11, 12]);
    assert_eq!(part.left, [(Record::Datum(0), FileItem::Face(13))]);
    assert_eq!(part.ids.datums, [62]);
    assert_eq!(
        named_by(&part.ids),
        (vec![Some(32), None, Some(62)], &[32, 62][..])
    );
    assert_eq!((part.ids.datum(32), part.ids.datum(62)), (None, Some(0)));
    // The second A's alone: the first frame and the first target are left out with the first A.
    let part = on(&[12]);
    assert_eq!(part.pmi.tolerances.len(), 2);
    assert_eq!(part.ids.datums, [62]);
    assert_eq!(named_by(&part.ids), (vec![None, Some(62)], &[62][..]));
    // The first A's alone: its frame and its target were on another face.
    let part = on(&[13]);
    assert_eq!(part.ids.datums, [32]);
    assert_eq!(named_by(&part.ids), (vec![], &[][..]));
}

/// The `DATUM`s stay beside the records they belong to: those of a common datum in order, those
/// of a frame below another under its own, and on the bodies only those of the records that came.
#[test]
fn the_datums_entities_stay_beside_their_records() {
    let (bodies, mut pmi) = every_kind();
    pmi.tolerances[1].datums = vec![Compartment::new(vec![one("B", None), one("A", None)])];
    let mut lower = pmi.tolerances[2].clone();
    lower.value_mm = 0.1;
    pmi.tolerances[2].lower = vec![lower];
    pmi.targets = vec![target(&pmi, "A", "1", TargetShape::Point)];
    let w = export(&bodies, pmi).unwrap();
    let (ex, imp) = read_back(&w.into_parts().0.text);
    let letters = |id: &u64| match &ex.get(*id).unwrap().params()[4] {
        Param::Str(s) => s.clone(),
        p => panic!("{p:?}"),
    };
    // Every id names the `DATUM` with the letters its record has.
    let agree = |pmi_letters: Vec<Vec<String>>, ids: Vec<Vec<u64>>| {
        let of: Vec<Vec<String>> = ids
            .iter()
            .map(|f| f.iter().map(letters).collect())
            .collect();
        assert_eq!(of, pmi_letters);
    };
    fn frames(ids: &FrameIds) -> Vec<Vec<u64>> {
        let mut all = vec![ids];
        let mut k = 0;
        while let Some(at) = all.get(k).copied() {
            all.extend(&at.lower);
            k += 1;
        }
        all.iter().map(|f| f.datums.clone()).collect()
    }
    fn check<I>(pmi: &Pmi<I>, ids: &RecordIds, agree: impl Fn(Vec<Vec<String>>, Vec<Vec<u64>>)) {
        let one = |s: &String| vec![s.clone()];
        agree(
            pmi.datums.iter().map(|d| one(&d.letters)).collect(),
            ids.datums.iter().map(|d| vec![*d]).collect(),
        );
        agree(
            pmi.targets.iter().map(|t| one(&t.datum)).collect(),
            ids.targets.iter().map(|d| vec![*d]).collect(),
        );
        agree(
            pmi.dimensions
                .iter()
                .map(|d| d.datum.clone().into_iter().collect())
                .collect(),
            ids.dimensions
                .iter()
                .map(|d| d.iter().copied().collect())
                .collect(),
        );
        assert_eq!(pmi.tolerances.len(), ids.tolerances.len());
        for (t, f) in pmi.tolerances.iter().zip(&ids.tolerances) {
            let refs = |t: &Tolerance<I>| {
                let refs = t.datums.iter().flat_map(|c| &c.references);
                refs.map(|d| d.letters.clone()).collect::<Vec<_>>()
            };
            agree(t.frames().into_iter().map(refs).collect(), frames(f));
        }
    }
    let read = read_pmi(&ex);
    let part = &read.parts[0];
    check(&part.pmi, &part.ids, agree);
    assert_eq!(part.ids.tolerances[1].datums.len(), 2);
    assert_eq!(part.ids.tolerances[2].lower.len(), 1);
    // With one body away its records are left out, and their datums' entities with them.
    let on = &on_bodies(&read, &imp.built[..1]).parts[0];
    assert_ne!(on.left, vec![]);
    assert_ne!(on.pmi.datums, vec![]);
    check(&on.pmi, &on.ids, agree);
}

/// However much a file hangs on its records, what is listed stays within the file's size: of
/// one record 64 losses, of one text 200 characters, of a file no more than it has entities and
/// 1024; what is past that is said once per record.
#[test]
fn what_is_listed_is_bounded_by_the_file() {
    let words: Vec<String> = (0..500).map(|k| format!(".W{k}.")).collect();
    let got = changed(
        "((.MAXIMUM_MATERIAL_REQUIREMENT.))POS",
        &format!("(({}))POS", words.join(",")),
        "",
    );
    // The record holds the first 64, whatever their words, and 64 more are listed.
    assert_eq!(got.parts[0].pmi.tolerances[0].modifiers.len(), 64);
    assert_eq!(got.partial.len(), 65);
    assert_eq!(got.partial[0], lost(43, Loss::Modifier("W64".into())));
    assert_eq!(got.partial[64], lost(43, Loss::More));

    let name = "é".repeat(5000);
    let got = changed("cylindrical or circular", &name, "");
    let want = Loss::ZoneForm("é".repeat(200));
    assert_eq!(got.partial, vec![lost(43, want)]);

    // 300 frames on one datum system of 50 modifiers more than a record holds.
    let words: Vec<String> = (0..114)
        .map(|k| format!("SIMPLE_DATUM_REFERENCE_MODIFIER(.W{k}.)"))
        .collect();
    let frames: Vec<String> = (100..400)
        .map(|k| format!("#{k}=PERPENDICULARITY_TOLERANCE('','',#40,#20,(#42));"))
        .collect();
    let got = changed(
        "SIMPLE_DATUM_REFERENCE_MODIFIER(.MAXIMUM_MATERIAL_REQUIREMENT.)",
        &words.join(","),
        &frames.join("\n"),
    );
    let tolerances = got.parts[0].pmi.tolerances.len();
    assert_eq!(tolerances, 302);
    let entities = TEXT.lines().filter(|l| l.starts_with('#')).count() + frames.len();
    assert!(got.partial.len() <= entities + 1024 + tolerances);
    let past = got.partial.iter().filter(|p| p.lost == Loss::More).count();
    assert!(past > 250, "{past}");
}

/// The figures of one NIST file.
#[derive(Debug, Default, PartialEq)]
struct Figures {
    /// Tolerance modifiers, projected zones, unit bases, dispositions.
    tolerances: [usize; 4],
    /// Dimension modifiers, value ranges, value qualifiers, tolerance principles.
    dimensions: [usize; 4],
    /// Notes and drawn callouts.
    counted: [usize; 2],
    /// Skipped for a kind without a record, a centre of several faces, no value, no items.
    skipped: [usize; 4],
}

/// A part of a file's name and its [`Figures`], in their order.
type Row = (&'static str, [usize; 4], [usize; 4], [usize; 2], [usize; 4]);

/// The 17 AP242 files of the NIST PMI corpus say what their own entities have of each thing the
/// records do not hold, one by one, and nothing else. The figures of the notes and the callouts
/// are those of scx issue 421, counted from the files' text. Of the tolerances nothing is left
/// (issue 423: `tolerances.rs` has what the records hold of them), of the dimensions ctc_05's
/// `designed` alone (issue 424: `dimensions.rs`). The records read stay (their
/// numbers are `every_nist_pmi_entity_is_read_or_skipped_with_a_cause`'s, summed here).
/// Without `SCX_CORPUS_CACHE` (or the files) the test says so and passes.
#[test]
fn the_nist_files_say_what_the_records_do_not_hold() {
    let Some(dir) = nist_dir() else { return };
    let mut files: Vec<std::path::PathBuf> = std::fs::read_dir(dir)
        .unwrap()
        .filter_map(|e| e.ok().map(|e| e.path()))
        .filter(|p| p.extension().is_some_and(|x| x == "stp"))
        .filter(|p| p.to_string_lossy().contains("ap242"))
        .collect();
    files.sort();
    #[rustfmt::skip]
    const WANT: [Row; 17] = [
        ("ctc_01", [0, 0, 0, 0], [0, 0, 0, 0], [0, 23], [0, 0, 0, 0]),
        ("ctc_02", [0, 0, 0, 0], [0, 0, 0, 0], [2, 46], [0, 0, 0, 0]),
        ("ctc_03", [0, 0, 0, 0], [0, 0, 0, 0], [0, 29], [0, 0, 0, 0]),
        ("ctc_04", [0, 0, 0, 0], [0, 0, 0, 0], [4, 27], [0, 0, 0, 0]),
        ("ctc_05", [0, 0, 0, 0], [0, 0, 2, 0], [0, 22], [0, 0, 0, 0]),
        ("ftc_06", [0, 0, 0, 0], [0, 0, 0, 0], [7, 67], [0, 0, 0, 1]),
        ("ftc_07", [0, 0, 0, 0], [0, 0, 0, 0], [15, 53], [0, 0, 0, 1]),
        // The model with its drawn PMI as triangles alone.
        ("ftc_08_asme1_ap242-e1-tg", [0, 0, 0, 0], [0, 0, 0, 0], [0, 0], [0, 0, 0, 0]),
        ("ftc_08_asme1_ap242-e2", [0, 0, 0, 0], [0, 0, 0, 0], [11, 52], [0, 0, 0, 0]),
        ("ftc_09", [0, 0, 0, 0], [0, 0, 0, 0], [3, 62], [0, 0, 0, 0]),
        ("ftc_10", [0, 0, 0, 0], [0, 0, 0, 0], [18, 91], [0, 0, 0, 1]),
        ("ftc_11", [0, 0, 0, 0], [0, 0, 0, 0], [6, 14], [0, 0, 0, 0]),
        ("stc_06", [0, 0, 0, 0], [0, 0, 0, 0], [1, 82], [0, 0, 0, 0]),
        ("stc_07", [0, 0, 0, 0], [0, 0, 0, 0], [4, 102], [0, 0, 0, 0]),
        ("stc_08", [0, 0, 0, 0], [0, 0, 0, 0], [3, 44], [0, 0, 0, 1]),
        ("stc_09", [0, 0, 0, 0], [0, 0, 0, 0], [3, 58], [0, 0, 0, 0]),
        ("stc_10", [0, 0, 0, 0], [0, 0, 0, 0], [19, 68], [0, 0, 0, 0]),
    ];
    assert_eq!(files.len(), WANT.len(), "{files:?}");
    let mut words = std::collections::BTreeMap::<String, usize>::new();
    // The documents that are not the part's dimensioning standard (#2344).
    let mut documents = std::collections::BTreeMap::<&str, usize>::new();
    let mut kept = [0; 4];
    for (file, (short, tolerances, dimensions, counted, skipped)) in files.iter().zip(WANT) {
        let name = file.file_name().unwrap().to_string_lossy().into_owned();
        assert!(name.contains(short), "{name} {short}");
        let bytes = std::fs::read(file).unwrap();
        let ex = parse(&String::from_utf8_lossy(&bytes)).unwrap().exchange;
        let got = read_pmi(&ex);
        let mut found = Figures::default();
        for (entity, loss) in got.losses() {
            match loss {
                Loss::Modifier(word) => {
                    found.tolerances[0] += 1;
                    *words.entry(word.clone()).or_default() += 1;
                }
                Loss::ProjectedZone { length_mm, .. } => {
                    found.tolerances[1] += 1;
                    assert!(length_mm.is_some(), "{name} #{entity}");
                }
                Loss::UnitBasis { size_mm, .. } => {
                    found.tolerances[2] += 1;
                    assert!(size_mm.is_some(), "{name} #{entity}");
                }
                Loss::Disposition { displacement_mm } => {
                    found.tolerances[3] += 1;
                    assert!(displacement_mm.is_some(), "{name} #{entity}");
                }
                Loss::DimensionNote(word) => {
                    found.dimensions[0] += 1;
                    *words.entry(word.clone()).or_default() += 1;
                }
                Loss::ValueRange { lower, upper } => {
                    found.dimensions[1] += 1;
                    assert!(lower < upper, "{name} #{entity} {loss:?}");
                }
                Loss::ValueQualifier(_) => found.dimensions[2] += 1,
                Loss::TolerancePrinciple(_) => found.dimensions[3] += 1,
                other => panic!("{name} #{entity} {other:?}"),
            }
        }
        // The notes are read since: none is skipped.
        found.counted[0] = got.parts.iter().map(|p| p.pmi.notes.len()).sum();
        // The tolerances of a whole part name no items: they are read since, not skipped.
        found.skipped[3] = got.parts.iter().map(|p| p.pmi.overall.len()).sum();
        for s in &got.skipped {
            match &s.why {
                Skip::Callouts(n) => found.counted[1] += n,
                Skip::Kind(_) => found.skipped[0] += 1,
                Skip::CentreNotOfOneFace => found.skipped[1] += 1,
                Skip::NoValue => found.skipped[2] += 1,
                Skip::NoItems => found.skipped[3] += 1,
                Skip::Standard { .. } => *documents.entry(short).or_default() += 1,
                other => panic!("{name} #{} {other:?}", s.entity),
            }
        }
        let want = Figures {
            tolerances,
            dimensions,
            counted,
            skipped,
        };
        assert_eq!(found, want, "{name}");
        for p in &got.parts {
            kept[0] += p.pmi.datums.len();
            kept[1] += p.pmi.dimensions.len();
            kept[2] += p
                .pmi
                .tolerances
                .iter()
                .map(|t| t.frames().len())
                .sum::<usize>();
            kept[3] += p.pmi.targets.len();
        }
    }
    let passed = [("ctc_05", 1), ("ftc_07", 1), ("ftc_10", 1), ("stc_07", 3)];
    assert_eq!(documents.into_iter().collect::<Vec<_>>(), passed);
    // The two of a whole part are `overall`'s, above.
    assert_eq!(kept, [102, 268, 358, 21]);
    assert!(words.is_empty(), "{words:?}");
}

/// What records share is gone through for each of them only as long as the work stays within 16
/// times the losses the file may have. A record past that has one [`Loss::More`], so nothing is
/// left out in silence.
#[test]
fn lists_that_many_records_share_are_not_gone_through_for_each() {
    const MANY: usize = 1000;
    let ids = |first: usize| (first..first + MANY).map(|i| format!("#{i}"));
    let list = |of: &str| vec![of; MANY].join(",");
    let lines = |entity: &dyn Fn(usize) -> String| -> String { (0..MANY).map(entity).collect() };
    let tolerances = lines(&|i| {
        format!(
            "#{}=PERPENDICULARITY_TOLERANCE('','',#40,#20,(#42));\n",
            1000 + i
        )
    });
    let sizes = lines(&|i| {
        let (size, value) = (1000 + i, 3000 + i);
        format!(
            "#{size}=DIMENSIONAL_SIZE(#20,'diameter');\n\
#{value}=DIMENSIONAL_CHARACTERISTIC_REPRESENTATION(#{size},#60);\n"
        )
    });
    let zoned = format!("(#43,{}),#44", ids(1000).collect::<Vec<_>>().join(","));
    let material = "SIMPLE_DATUM_REFERENCE_MODIFIER(.MAXIMUM_MATERIAL_REQUIREMENT.)";
    let cases = [
        (
            "(#43),#44",
            zoned,
            lines(&|i| format!("#{}=NON_UNIFORM_ZONE_DEFINITION(#45,());\n", 2000 + i))
                + &tolerances,
        ),
        (
            "",
            String::new(),
            lines(&|i| {
                format!(
                    "#{}=SHAPE_ASPECT_RELATIONSHIP('affected plane association',$,#20,#22);\n",
                    2000 + i
                )
            }) + &tolerances,
        ),
        (material, list(material), tolerances.clone()),
        ("(#41)", format!("({})", list("#41")), tolerances),
        (
            "",
            String::new(),
            format!(
                "#60=SHAPE_DIMENSION_REPRESENTATION('',(#51,{}),$);
#61=DESCRIPTIVE_REPRESENTATION_ITEM('','x');\n{sizes}",
                list("#61")
            ),
        ),
        (
            "",
            String::new(),
            format!(
                "#60=SHAPE_DIMENSION_REPRESENTATION('',(#51,#62),$);
#61=DESCRIPTIVE_REPRESENTATION_ITEM('','x');
#62=COMPOUND_REPRESENTATION_ITEM('',({}));\n{sizes}",
                list("#61")
            ),
        ),
    ];
    for (old, new, more) in cases {
        let got = changed(old, &new, &more);
        // A record's own copy of a long datum system comes out of the read's room.
        let past: Vec<u64> = got.skipped.iter().map(|s| s.entity).collect();
        assert!(got.skipped.iter().all(|s| s.why == Skip::TooManyItems));
        assert_eq!(!past.is_empty(), old == "(#41)", "{old}");
        let entities = |text: &str| text.lines().filter(|l| l.starts_with('#')).count();
        let most = 16 * (entities(TEXT) + entities(&more) + 1024);
        let cut: Vec<u64> = got
            .partial
            .iter()
            .filter(|p| p.lost == Loss::More)
            .map(|p| p.entity)
            .collect();
        let whole = (1000..2000).filter(|id| !cut.contains(id) && !past.contains(id));
        let whole = whole.count();
        assert!(
            whole > 0 && whole * MANY <= most,
            "{old}: {whole} of {most}"
        );
    }
}

/// Many tolerances on one zone and one datum system, as a drawing has them, each have their
/// entries: here an offset that is no length. Its projection is still held.
#[test]
fn many_records_on_what_a_drawing_shares_have_each_loss() {
    let ids: Vec<u64> = (1000..3000).collect();
    let refs: Vec<String> = ids.iter().map(|id| format!("#{id}")).collect();
    let more: String = ids
        .iter()
        .map(|id| format!("#{id}=PERPENDICULARITY_TOLERANCE('','',#40,#20,(#42));\n"))
        .collect();
    let got = changed(
        "(#43),#44",
        &format!("(#43,{}),#44", refs.join(",")),
        &format!("{more}#60=PROJECTED_ZONE_DEFINITION_WITH_OFFSET(#45,(),#22,#6,$);"),
    );
    let offset = || Loss::Entity("PROJECTED_ZONE_DEFINITION_WITH_OFFSET".into());
    let entities = std::iter::once(43).chain(ids);
    let want: Vec<Partial> = entities.map(|id| lost(id, offset())).collect();
    assert_eq!(got.partial, want);
}

/// A projected zone with an offset is one projection with two independent lengths, whether
/// its definition is a complex instance or a simple one.
#[test]
fn a_projected_zone_with_an_offset_is_one_projected_zone() {
    for more in [
        "#60=(PROJECTED_ZONE_DEFINITION(#22,#6)PROJECTED_ZONE_DEFINITION_WITH_OFFSET(#7)\
TOLERANCE_ZONE_DEFINITION(#45,()));",
        "#60=PROJECTED_ZONE_DEFINITION_WITH_OFFSET(#45,(),#22,#6,#7);",
    ] {
        let got = changed("", "", more);
        assert_eq!(got.skipped, vec![], "{more}");
        assert_eq!(got.partial, vec![], "{more}");
        let [projected] = &got.parts[0].pmi.tolerances[0].projected[..] else {
            panic!("{more}")
        };
        assert_eq!(projected.length_mm, 25.0);
        assert_eq!(projected.offset_mm, Some(12.0));
        assert_eq!(projected.from, [FileItem::Face(12)]);
    }
}

/// A second datum of the same letters counts among the losses a file may have: past them it is
/// one [`Loss::More`] for each datum, as for any other record.
#[test]
fn datums_of_the_same_letters_are_within_the_bound_of_the_file() {
    let words: Vec<String> = (0..114)
        .map(|k| format!("SIMPLE_DATUM_REFERENCE_MODIFIER(.W{k}.)"))
        .collect();
    let mut more: Vec<String> = (100..400)
        .map(|k| format!("#{k}=PERPENDICULARITY_TOLERANCE('','',#40,#20,(#42));"))
        .collect();
    more.extend((400..500).map(|k| format!("#{k}=DATUM('',$,#1,.F.,'A');")));
    let got = changed(
        "SIMPLE_DATUM_REFERENCE_MODIFIER(.MAXIMUM_MATERIAL_REQUIREMENT.)",
        &words.join(","),
        &more.join("\n"),
    );
    let entities = TEXT.lines().filter(|l| l.starts_with('#')).count() + more.len();
    let named = got.partial.iter().filter(|p| p.lost != Loss::More).count();
    assert!(named <= entities + 1024, "{named} of {entities}");
    let datums: Vec<_> = got.partial.iter().filter(|p| p.entity >= 400).collect();
    assert_eq!(datums.len(), 100);
    assert_eq!(datums[99].lost, Loss::More);
}

/// What `#60`, a tolerance without a kind added to [`TEXT`], is skipped with: its kind and its
/// losses.
fn bare(entity: &str) -> (Skip, Vec<Loss>) {
    let got = changed("", "", &format!("#60={entity};"));
    assert_eq!(got.partial, vec![], "{entity}");
    let [skipped] = &got.skipped[..] else {
        panic!("{entity}: {:?}", got.skipped);
    };
    assert_eq!(skipped.entity, 60, "{entity}");
    (skipped.why.clone(), skipped.lost.clone())
}

/// A modifier whose word is longer than a record keeps.
fn long() -> String {
    "W".repeat(300)
}

/// The modifiers of a simple instance come after the four attributes it inherits, those of a
/// complex one first in their record.
#[test]
fn the_modifiers_of_a_simple_tolerance_are_read_after_the_inherited_attributes() {
    let past = vec![Loss::Modifier("W".repeat(200))];
    let kind = "GEOMETRIC_TOLERANCE_WITH_MODIFIERS";
    let long = long();
    assert_eq!(
        bare(&format!("{kind}('bare','',#40,#20,(.{long}.))")),
        (Skip::Kind(kind.into()), past.clone())
    );
    assert_eq!(
        bare(&format!(
            "(GEOMETRIC_TOLERANCE('bare','',#40,#20){kind}((.{long}.)))"
        )),
        (Skip::Kind("GEOMETRIC_TOLERANCE".into()), past)
    );
}

/// The unit basis, the disposition and the maximum tolerance of a simple instance come after
/// what it inherits: the four attributes of a tolerance, and those of its unit or modifiers.
#[test]
fn the_sizes_of_a_simple_tolerance_are_read_after_the_inherited_attributes() {
    let long = long();
    let unit = |area: Option<&str>, second_mm| Loss::UnitBasis {
        size_mm: Some(25.0),
        area: area.map(str::to_owned),
        second_mm,
    };
    let cases = [
        (
            "GEOMETRIC_TOLERANCE_WITH_DEFINED_UNIT",
            "#6",
            vec![unit(None, None)],
        ),
        (
            "GEOMETRIC_TOLERANCE_WITH_DEFINED_AREA_UNIT",
            "#6,.CIRCULAR.,$",
            vec![unit(Some("CIRCULAR"), None)],
        ),
        (
            "GEOMETRIC_TOLERANCE_WITH_DEFINED_AREA_UNIT",
            "#6,.RECTANGULAR.,#7",
            vec![unit(Some("RECTANGULAR"), Some(12.0))],
        ),
        (
            "UNEQUALLY_DISPOSED_GEOMETRIC_TOLERANCE",
            "#6",
            vec![Loss::Disposition {
                displacement_mm: Some(25.0),
            }],
        ),
        (
            "GEOMETRIC_TOLERANCE_WITH_MAXIMUM_TOLERANCE",
            &format!("(.MAXIMUM_MATERIAL_REQUIREMENT.,.{long}.),#6"),
            vec![
                Loss::Modifier("W".repeat(200)),
                Loss::MaximumTolerance {
                    value_mm: Some(25.0),
                },
            ],
        ),
    ];
    for (kind, own, want) in cases {
        assert_eq!(
            bare(&format!("{kind}('bare','',#40,#20,{own})")),
            (Skip::Kind(kind.into()), want),
            "{kind} {own}"
        );
    }
}

/// The datum systems of a simple instance come after the four attributes it inherits, so the
/// modifiers of their references are said with it.
#[test]
fn the_datum_systems_of_a_simple_tolerance_are_read_after_the_inherited_attributes() {
    let kind = "GEOMETRIC_TOLERANCE_WITH_DATUM_REFERENCE";
    let system = "#61=DATUM_REFERENCE_COMPARTMENT('',$,#1,.F.,#32,\
(#63));
#63=DATUM_REFERENCE_MODIFIER_WITH_VALUE(.DISTANCE.,$);
#62=DATUM_SYSTEM('A',$,#1,.F.,(#61))";
    let moved = Loss::DatumModifier {
        letters: "A".into(),
        word: "DISTANCE".into(),
        value_mm: None,
    };
    for entity in [
        format!("{kind}('bare','',#40,#20,(#62));\n{system}"),
        format!("(GEOMETRIC_TOLERANCE('bare','',#40,#20){kind}((#62)));\n{system}"),
    ] {
        assert_eq!(bare(&entity).1, vec![moved.clone()], "{entity}");
    }
}

/// The blanks around a zone form's or a value's name are no part of it, however many there are.
#[test]
fn a_name_is_the_same_with_any_number_of_blanks_around_it() {
    let form = "'cylindrical or circular'";
    let value = "SHAPE_DIMENSION_REPRESENTATION('',";
    for blanks in [1, 200, 201, 5000].map(|n| " ".repeat(n)) {
        let of = |name: &str| format!("'{blanks}{name}{blanks}'");
        let n = blanks.len();
        let got = changed(form, &of("within a cylinder"), "");
        assert_eq!(got.partial, vec![], "{n}");
        assert_eq!(
            got.parts[0].pmi.tolerances[0].zone,
            Zone::WithinCylinder,
            "{n}"
        );
        let got = changed(form, &of("within a cone"), "");
        assert_eq!(got.partial, vec![], "{n}");
        assert_eq!(got.parts[0].pmi.tolerances[0].zone, Zone::WithinCone, "{n}");
        let named = |name: &str| format!("SHAPE_DIMENSION_REPRESENTATION({},", of(name));
        assert_eq!(changed(value, &named(""), "").partial, vec![], "{n}");
        let got = changed(value, &named("independency"), "");
        assert_eq!(got.partial, vec![], "{n}");
        let principle = got.parts[0].pmi.dimensions[0].principle;
        assert_eq!(principle, Some(Principle::Independency), "{n}");
    }
}

/// The zone of a tolerance of any kind the reader has no record for is said with it, that of a
/// `MODIFIED_GEOMETRIC_TOLERANCE` too.
#[test]
fn the_zone_of_a_simple_tolerance_without_a_record_is_said_with_it() {
    for (kind, own) in [
        ("GEOMETRIC_TOLERANCE", ""),
        (
            "MODIFIED_GEOMETRIC_TOLERANCE",
            ",.MAXIMUM_MATERIAL_CONDITION.",
        ),
    ] {
        let got = bare(&format!(
            "{kind}('bare','',#40,#20{own});
#61=TOLERANCE_ZONE('',$,#1,.F.,(#60),#44);
#62=PROJECTED_ZONE_DEFINITION(#61,(),#22,#6)"
        ));
        let zone = Loss::ProjectedZone {
            definition: 62,
            length_mm: Some(25.0),
        };
        assert_eq!(got, (Skip::Kind(kind.into()), vec![zone]), "{kind}");
    }
}

/// The letters of the datums the first tolerance of `read` refers to, and their entities.
fn referred(read: &Read) -> (Vec<&str>, &[u64]) {
    let part = &read.parts[0];
    let datums = part.pmi.tolerances[0].datums.iter();
    let letters = datums.flat_map(|c| c.references.iter().map(|d| d.letters.as_str()));
    (letters.collect(), &part.ids.tolerances[0].datums)
}

/// A `DATUM` written as a complex instance, its letters in its own record, is the datum a
/// reference names, as it is the datum of its feature.
#[test]
fn a_reference_to_a_datum_written_as_a_complex_instance_is_read() {
    let simple = "DATUM('',$,#1,.F.,'A')";
    let whole = changed("", "", "");
    let got = changed(simple, "(DATUM('A')SHAPE_ASPECT('',$,#1,.F.))", "");
    assert_eq!(got, whole);
    assert_eq!(referred(&got), (vec!["A"], &[32][..]));
    // No letters are no reason to drop the tolerance: the reference keeps the entity.
    let got = changed(simple, "DATUM('',$,#1,.F.,'')", "");
    assert_eq!(referred(&got), (vec![""], &[32][..]));
    // A common datum is two datums and not one of its letters.
    let common = "(COMMON_DATUM()COMPOSITE_SHAPE_ASPECT()DATUM('A-B')SHAPE_ASPECT('',$,#1,.F.))";
    let got = changed(simple, common, "");
    let skipped: Vec<_> = got.skipped.iter().map(|s| (s.entity, &s.why)).collect();
    assert_eq!(skipped, [(43, &Skip::DatumReference)]);
}

/// An id two DATA sections define is the first one's instance, wherever the reader asks for it:
/// what the second section says under it is neither read nor counted.
#[test]
fn an_id_defined_twice_is_its_first_definition() {
    let whole = changed("", "", "#60=DRAUGHTING_CALLOUT('',());");
    let callouts: Vec<_> = whole.skipped.iter().map(|s| s.why.clone()).collect();
    assert_eq!(callouts, [Skip::Callouts(1)]);
    let again = |entities: &str| {
        let more = format!("#60=DRAUGHTING_CALLOUT('',());\nENDSEC;\nDATA;\n{entities}");
        changed("", "", &more)
    };
    for second in [
        "#44=TOLERANCE_ZONE_FORM('spherical');",
        "#44=TOLERANCE_ZONE_FORM('within a cone');",
        "#43=(GEOMETRIC_TOLERANCE('again','',#6,#22)GEOMETRIC_TOLERANCE_WITH_MODIFIERS((.FREE_STATE.))POSITION_TOLERANCE());",
        "#45=TOLERANCE_ZONE('',$,#1,.F.,(#46),#44);",
        "#32=DATUM('',$,#1,.F.,'B');",
        "#52=SHAPE_DIMENSION_REPRESENTATION('independency',(#51),$);",
        "#60=DRAUGHTING_CALLOUT('again',());",
    ] {
        assert_eq!(again(second), whole, "{second}");
    }
}

/// Datum systems, compartments and elements written as complex instances, or with one member
/// and no list around it, are those of the simple instances: the datums are read and the
/// modifiers the record does not hold are said.
#[test]
fn a_datum_system_is_the_same_in_each_way_it_is_written() {
    let system = "DATUM_SYSTEM('A(M)',$,#1,.F.,(#41))";
    let whole = changed("", "", "");
    for (old, new) in [
        (system, "(DATUM_SYSTEM((#41))SHAPE_ASPECT('A(M)',$,#1,.F.))"),
        (
            system,
            "(CHARACTERIZED_OBJECT($,$)DATUM_SYSTEM((#41))SHAPE_ASPECT('A(M)',$,#1,.F.))",
        ),
        (system, "DATUM_SYSTEM('A(M)',$,#1,.F.,#41)"),
        ("REFERENCE((#42))", "REFERENCE(#42)"),
    ] {
        assert_eq!(changed(old, new, ""), whole, "{new}");
    }
    let moved = "(SIMPLE_DATUM_REFERENCE_MODIFIER(.TRANSLATION.))";
    let held = "(SIMPLE_DATUM_REFERENCE_MODIFIER(.MAXIMUM_MATERIAL_REQUIREMENT.))";
    let compartment = format!("DATUM_REFERENCE_COMPARTMENT('',$,#1,.F.,#32,{held})");
    let complex = |kind: &str, base: &str, modifiers: &str| {
        format!("({kind}()GENERAL_DATUM_REFERENCE({base},{modifiers})SHAPE_ASPECT('',$,#1,.F.))")
    };
    let kind = "DATUM_REFERENCE_COMPARTMENT";
    assert_eq!(
        changed(&compartment, &complex(kind, "#32", held), ""),
        whole
    );
    // The modifiers of each reference of the tolerance's one compartment.
    let held_by = |got: &Read| -> Vec<Vec<DatumModifier>> {
        assert_eq!((&got.skipped, &got.partial), (&vec![], &vec![]));
        let datums = &got.parts[0].pmi.tolerances[0].datums[0].references;
        datums.iter().map(|d| d.modifiers.clone()).collect()
    };
    let got = changed(&compartment, &complex(kind, "#32", moved), "");
    assert_eq!(held_by(&got), [vec![DatumModifier::Translation]]);
    let got = changed(
        &compartment,
        &complex(kind, "COMMON_DATUM_LIST((#60,#61))", "$"),
        &format!(
            "#60={};\n#61=DATUM_REFERENCE_ELEMENT('',$,#1,.F.,#32,$);",
            complex("DATUM_REFERENCE_ELEMENT", "#32", moved)
        ),
    );
    let want = [vec![DatumModifier::Translation], vec![]];
    assert_eq!(held_by(&got), want);
    assert_eq!(referred(&got), (vec!["A", "A"], &[32, 32][..]));
    // The one datum system of a simple tolerance, without its list.
    let got = changed("", "", "#60=PERPENDICULARITY_TOLERANCE('','',#40,#20,#42);");
    assert_eq!(got.parts[0].pmi.tolerances[2].datums.len(), 1);
}

/// A dimension's value and notes are the same in simple and in complex instances, and a
/// qualifier that is no number of digits is said.
#[test]
fn a_dimensions_notes_are_the_same_in_each_way_they_are_written() {
    let value = "SHAPE_DIMENSION_REPRESENTATION('',(#51),$)";
    let noted = "SHAPE_DIMENSION_REPRESENTATION('',(#51,#60),$)";
    let complex = "(CHARACTERIZED_OBJECT($,$)CHARACTERIZED_REPRESENTATION()\
REPRESENTATION('',(#51,#60),$)SHAPE_DIMENSION_REPRESENTATION()SHAPE_REPRESENTATION())";
    let simple_note = |text: &str| format!("DESCRIPTIVE_REPRESENTATION_ITEM('n','{text}')");
    let complex_note =
        |text: &str| format!("(DESCRIPTIVE_REPRESENTATION_ITEM('{text}')REPRESENTATION_ITEM('n'))");
    for rep in [noted, complex] {
        for note in [&simple_note as &dyn Fn(&str) -> String, &complex_note] {
            let got = changed(value, rep, &format!("#60={};", note("theoretical")));
            assert_eq!((&got.skipped, &got.partial), (&vec![], &vec![]), "{rep}");
            let qualifier = got.parts[0].pmi.dimensions[0].qualifier;
            assert_eq!(qualifier, Some(Qualifier::Theoretical), "{rep}");
            let statistical = |got: &Read| {
                assert_eq!((&got.skipped, &got.partial), (&vec![], &vec![]), "{rep}");
                let modifiers = &got.parts[0].pmi.dimensions[0].modifiers;
                assert_eq!(modifiers, &[DimensionModifier::Statistical], "{rep}");
            };
            statistical(&changed(
                value,
                rep,
                &format!("#60={};", note("statistical")),
            ));
            for compound in [
                "COMPOUND_REPRESENTATION_ITEM('',SET_REPRESENTATION_ITEM((#61)))",
                "(COMPOUND_REPRESENTATION_ITEM(SET_REPRESENTATION_ITEM((#61)))REPRESENTATION_ITEM(''))",
            ] {
                let more = format!("#60={compound};\n#61={};", note("statistical"));
                statistical(&changed(value, rep, &more));
            }
        }
    }
    let nominal = "REPRESENTATION_ITEM('nominal value')";
    let qualified = format!("QUALIFIED_REPRESENTATION_ITEM((#60,#61)){nominal}");
    let got = changed(
        nominal,
        &qualified,
        "#60=VALUE_FORMAT_TYPE_QUALIFIER('NR2 2.2');\n#61=STANDARD_UNCERTAINTY('','',0.1);",
    );
    let uncertain = Loss::Entity("STANDARD_UNCERTAINTY".into());
    assert_eq!(got.partial, vec![lost(50, uncertain)]);
}

/// A distance and a datum target written as complex instances are read as the simple ones.
#[test]
fn a_location_and_a_target_are_the_same_in_each_way_they_are_written() {
    let value = "#61=DIMENSIONAL_CHARACTERISTIC_REPRESENTATION(#60,#52);";
    let read = |entity: &str| changed("", "", &format!("#60={entity};\n{value}"));
    let simple = read("DIMENSIONAL_LOCATION('linear distance','',#20,#22)");
    assert_eq!((&simple.skipped, &simple.partial), (&vec![], &vec![]));
    assert_eq!(simple.parts[0].pmi.dimensions.len(), 2);
    let complex = "(DIMENSIONAL_LOCATION()SHAPE_ASPECT_RELATIONSHIP('linear distance','',#20,#22))";
    assert_eq!(read(complex), simple);

    let more = "#61=SHAPE_ASPECT_RELATIONSHIP('',$,#60,#32);
#62=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#60,#10,#13);";
    let read = |entity: &str| changed("", "", &format!("#60={entity};\n{more}"));
    let simple = read("DATUM_TARGET('','area',#1,.T.,'1')");
    assert_eq!((&simple.skipped, &simple.partial), (&vec![], &vec![]));
    assert_eq!(simple.parts[0].pmi.targets.len(), 1);
    let complex = "(DATUM_TARGET('1')SHAPE_ASPECT('','area',#1,.T.))";
    assert_eq!(read(complex), simple);

    let more = "#61=SHAPE_ASPECT_RELATIONSHIP('',$,#60,#32);
#62=PROPERTY_DEFINITION('','',#60);
#63=SHAPE_DEFINITION_REPRESENTATION(#62,#64);
#64=SHAPE_REPRESENTATION_WITH_PARAMETERS('',(#65),#69);
#65=AXIS2_PLACEMENT_3D('orientation',#66,#67,#68);
#66=CARTESIAN_POINT('',(1.,2.,3.));
#67=DIRECTION('',(0.,0.,1.));
#68=DIRECTION('',(1.,0.,0.));
#69=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNIT_ASSIGNED_CONTEXT((#5,#70,#71))REPRESENTATION_CONTEXT('',''));
#70=(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.));
#71=(NAMED_UNIT(*)SI_UNIT($,.STERADIAN.)SOLID_ANGLE_UNIT());";
    let feature = |entity: &str| format!("{more}\n#72={entity};");
    let on = "FEATURE_FOR_DATUM_TARGET_RELATIONSHIP('',$,#22,#60)";
    let complex_on = "(FEATURE_FOR_DATUM_TARGET_RELATIONSHIP()\
SHAPE_ASPECT_RELATIONSHIP('',$,#22,#60))";
    let read = |entity: &str, on: &str| changed("", "", &format!("#60={entity};\n{}", feature(on)));
    let placed = "PLACED_DATUM_TARGET_FEATURE('','point',#1,.T.,'1')";
    let simple = read(placed, on);
    assert_eq!((&simple.skipped, &simple.partial), (&vec![], &vec![]));
    let TargetKind::Placed { on: lies_on, .. } = &simple.parts[0].pmi.targets[0].kind else {
        panic!("{simple:?}");
    };
    assert_eq!(lies_on, &[FileItem::Face(12)]);
    let complex = "(DATUM_TARGET('1')PLACED_DATUM_TARGET_FEATURE()SHAPE_ASPECT('','point',#1,.T.))";
    assert_eq!(read(complex, on), simple);
    assert_eq!(read(placed, complex_on), simple);
}

/// A size as an angle is the same in each way it is written, whatever name it has. One with a
/// length for its value is skipped for that.
#[test]
fn a_size_as_an_angle_is_the_same_in_each_way_it_is_written() {
    for entity in [
        "ANGULAR_SIZE(#20,'',.SMALL.)",
        "(ANGULAR_SIZE(.SMALL.)DIMENSIONAL_SIZE(#20,''))",
        "(ANGULAR_SIZE(.SMALL.)DIMENSIONAL_SIZE(#20,'diameter'))",
    ] {
        let more = |value: u64| {
            format!(
                "#60={entity};
#61=DIMENSIONAL_CHARACTERISTIC_REPRESENTATION(#60,#{value});
#62=SHAPE_DIMENSION_REPRESENTATION('',(#63),$);
#63=(MEASURE_REPRESENTATION_ITEM()MEASURE_WITH_UNIT(PLANE_ANGLE_MEASURE(0.5),#64)\
REPRESENTATION_ITEM('nominal value'));
#64=(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.));"
            )
        };
        let got = changed("", "", &more(52));
        let skipped: Vec<_> = got.skipped.iter().map(|s| (s.entity, &s.why)).collect();
        assert_eq!(skipped, [(60, &Skip::NoValue)], "{entity}");
        assert_eq!(got.skipped[0].lost, vec![], "{entity}");
        assert_eq!(got.partial, vec![], "{entity}");
        let got = changed("", "", &more(62));
        assert_eq!((&got.skipped, &got.partial), (&vec![], &vec![]), "{entity}");
        let d = &got.parts[0].pmi.dimensions[1];
        let angle = |m: &Measured<FileItem>| matches!(m, Measured::Size { size: Size::Angle(AngleSide::Small), items } if items.len() == 1);
        assert!(angle(&d.measured) && d.value == Some(0.5), "{d:?}");
    }
}

/// The figure a file states is accounted for by what is read and what is skipped, whatever
/// kind of tolerance or location is skipped and however it is written.
#[test]
fn a_skipped_record_counts_for_the_figure_the_file_states() {
    let location = "number of dimensional locations";
    let tolerance = "number of geometric tolerances";
    for (figure, stated, entity) in [
        (location, 1, "DIMENSIONAL_LOCATION('odd','',#20,#22)"),
        (
            location,
            1,
            "(DIMENSIONAL_LOCATION()SHAPE_ASPECT_RELATIONSHIP('odd','',#20,#22))",
        ),
        (tolerance, 3, "GEOMETRIC_TOLERANCE('','',#40,#20)"),
        (
            tolerance,
            3,
            "GEOMETRIC_TOLERANCE_WITH_MODIFIERS('','',#40,#20,(.FREE_STATE.))",
        ),
        (
            tolerance,
            3,
            "MODIFIED_GEOMETRIC_TOLERANCE('','',#40,#20,.MAXIMUM_MATERIAL_CONDITION.)",
        ),
    ] {
        let more = format!(
            "#60={entity};
#61=PROPERTY_DEFINITION('pmi validation property','',#1);
#62=PROPERTY_DEFINITION_REPRESENTATION(#61,#63);
#63=REPRESENTATION('',(#64),$);
#64=INTEGER_REPRESENTATION_ITEM('{figure}',{stated});"
        );
        let text = TEXT.replacen("ENDSEC;\nEND-ISO", &format!("{more}\nENDSEC;\nEND-ISO"), 1);
        let ex = parse(&text).unwrap().exchange;
        let got = read_pmi(&ex);
        assert_eq!(got.skipped.len(), 1, "{entity}");
        let [mismatch] = counts::check(&ex, &got).mismatches[..] else {
            panic!("{entity}: {:?}", counts::check(&ex, &got).mismatches);
        };
        assert!(mismatch.accounted(), "{entity}: {mismatch:?}");
    }
}

/// What a complex dimension has beside its size is said with it where it is skipped, here for a
/// value that is no length, and is in the record of one that is read, with a value or without.
#[test]
fn a_dimension_skipped_for_its_value_says_its_other_records() {
    let sized = "#60=(DIMENSIONAL_SIZE(#20,'curve length')DIMENSIONAL_SIZE_WITH_PATH(#22));";
    let value = |v: &str| {
        format!(
            "{sized}
#61=DIMENSIONAL_CHARACTERISTIC_REPRESENTATION(#60,#62);
#62=SHAPE_DIMENSION_REPRESENTATION('independency',(#63,#64),$);
#63=(MEASURE_REPRESENTATION_ITEM()MEASURE_WITH_UNIT({v})REPRESENTATION_ITEM('nominal value'));
#64=DESCRIPTIVE_REPRESENTATION_ITEM('','statistical');
#65=(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.));"
        )
    };
    let got = changed("", "", &value("PLANE_ANGLE_MEASURE(1.),#65"));
    let [skipped] = &got.skipped[..] else {
        panic!("{:?}", got.skipped);
    };
    assert_eq!((skipped.entity, &skipped.why), (60, &Skip::NoValue));
    let said = [
        Loss::Entity("DIMENSIONAL_SIZE_WITH_PATH".into()),
        Loss::TolerancePrinciple("independency".into()),
        Loss::DimensionNote("statistical".into()),
    ];
    assert_eq!(skipped.lost, said);
    for (more, want) in [
        (sized.to_owned(), None),
        (value("LENGTH_MEASURE(7.),#5"), Some(7.0)),
    ] {
        let got = changed("", "", &more);
        assert_eq!((&got.skipped, &got.partial), (&vec![], &vec![]));
        let d = &got.parts[0].pmi.dimensions[1];
        assert_eq!((d.value, d.path.len()), (want, 1), "{more}");
    }
}

/// Limits stated as values are in the record as they are stated, whatever its deviations or its
/// class of fit give, and nothing of them is said.
#[test]
fn limits_as_values_are_held_beside_the_deviations() {
    let measure = |v: f64, name: &str| {
        format!(
            "(LENGTH_MEASURE_WITH_UNIT()MEASURE_REPRESENTATION_ITEM()\
MEASURE_WITH_UNIT(LENGTH_MEASURE({v:?}),#5)REPRESENTATION_ITEM('{name}'))"
        )
    };
    // The nominal value is 10; the deviations are from it, the lower one negative.
    let deviations = "TOLERANCE_VALUE(#64,#65)";
    let range = |lower, upper| Some(Loss::ValueRange { lower, upper });
    let (low, high) = ("lower limit", "upper limit");
    for (held, [a, b], want) in [
        (deviations, [(9.5, low), (10.25, high)], (9.5, Some(10.25))),
        (deviations, [(9.4, low), (10.25, high)], (9.4, Some(10.25))),
        (deviations, [(9.5, low), (10.3, high)], (9.5, Some(10.3))),
        (deviations, [(-0.5, low), (0.25, high)], (-0.5, Some(0.25))),
        (
            deviations,
            [(9.5, low), (12.0, "nominal value")],
            (9.5, None),
        ),
        // A class of fit has no numbers to compare with.
        (
            "LIMITS_AND_FITS('H','hole','7','')",
            [(10.0, low), (10.015, high)],
            (10.0, Some(10.015)),
        ),
    ] {
        let more = format!(
            "#60={};\n#61={};\n#62=PLUS_MINUS_TOLERANCE(#63,#50);\n#63={held};\n#64={};\n#65={};",
            measure(a.0, a.1),
            measure(b.0, b.1),
            measure(-0.5, low),
            measure(0.25, high),
        );
        let value = "SHAPE_DIMENSION_REPRESENTATION('',(#51),$)";
        let got = changed(
            value,
            "SHAPE_DIMENSION_REPRESENTATION('',(#51,#60,#61),$)",
            &more,
        );
        assert_eq!(got.skipped, vec![], "{held} {a:?} {b:?}");
        assert_eq!(got.partial, vec![], "{held} {a:?} {b:?}");
        let d = &got.parts[0].pmi.dimensions[0];
        assert!(d.limits.is_some());
        let range = d.range.unwrap();
        let read = (range.lower.unwrap().value, range.upper.map(|l| l.value));
        assert_eq!(read, want, "{held} {a:?} {b:?}");
    }
    // A tolerance of a kind the reader does not know: the dimension is skipped, its limits said.
    let more = format!(
        "#60={};\n#61={};\n#62=PLUS_MINUS_TOLERANCE(#63,#50);\n#63=SOME_RANGE();",
        measure(9.5, low),
        measure(10.25, high),
    );
    let got = changed(
        "SHAPE_DIMENSION_REPRESENTATION('',(#51),$)",
        "SHAPE_DIMENSION_REPRESENTATION('',(#51,#60,#61),$)",
        &more,
    );
    assert_eq!(got.partial, vec![]);
    let skipped: Vec<_> = got.skipped.iter().map(|s| (s.entity, &s.why)).collect();
    assert_eq!(skipped, [(50, &Skip::RangeKind)]);
    let stated = range(Some(9.5), Some(10.25));
    assert_eq!(
        got.skipped[0].lost.iter().collect::<Vec<_>>(),
        [stated.as_ref().unwrap()]
    );
}

/// Of a limit stated more than once the record holds the last; another value is said unless the
/// deviations give it, and so is one in the other kind of unit.
#[test]
fn each_stated_limit_is_held_or_given_or_said() {
    let item = |id: u32, measure: &str, unit: &str, name: &str| {
        format!(
            "#{id}=(MEASURE_REPRESENTATION_ITEM()MEASURE_WITH_UNIT({measure},{unit})\
REPRESENTATION_ITEM('{name}'));\n"
        )
    };
    let length = |id, v: f64, name| item(id, &format!("LENGTH_MEASURE({v:?})"), "#5", name);
    let angle = |id, v: f64, name| item(id, &format!("PLANE_ANGLE_MEASURE({v:?})"), "#70", name);
    let (low, high) = ("lower limit", "upper limit");
    // The nominal value is 10, the deviations -0.5 and 0.25: they give 9.5 and 10.25.
    let more = [
        "#62=PLUS_MINUS_TOLERANCE(#63,#50);\n#63=TOLERANCE_VALUE(#64,#65);\n".to_owned(),
        "#70=(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.));\n".to_owned(),
        length(64, -0.5, low),
        length(65, 0.25, high),
        length(60, 9.5, low),
        length(61, 10.25, high),
        length(66, 9.4, low),
        length(67, 10.3, high),
        length(68, 9.5, low),
        angle(69, 9.5, low),
        angle(71, 10.25, high),
    ]
    .concat();
    let below = |v| Loss::ValueRange {
        lower: Some(v),
        upper: None,
    };
    let above = |v| Loss::ValueRange {
        lower: None,
        upper: Some(v),
    };
    let both = |lower, upper| Loss::ValueRange {
        lower: Some(lower),
        upper: Some(upper),
    };
    let read = |items: &str, more: &str| {
        changed(
            "SHAPE_DIMENSION_REPRESENTATION('',(#51),$)",
            &format!("SHAPE_DIMENSION_REPRESENTATION('',({items}),$)"),
            more,
        )
    };
    let held = |got: &Read| {
        let range = got.parts[0].pmi.dimensions[0].range.unwrap_or_default();
        (range.lower.map(|l| l.value), range.upper.map(|l| l.value))
    };
    let whole = (Some(9.5), Some(10.25));
    for (items, range, want) in [
        ("#51,#60,#61", whole, vec![]),
        ("#51,#66,#60,#61", whole, vec![below(9.4)]),
        ("#51,#60,#66,#61", (Some(9.4), Some(10.25)), vec![]),
        ("#66,#61,#60,#51", whole, vec![below(9.4)]),
        ("#51,#60,#67,#61", whole, vec![above(10.3)]),
        ("#51,#60,#61,#67", (Some(9.5), Some(10.3)), vec![]),
        (
            "#51,#66,#60,#61,#67",
            (Some(9.5), Some(10.3)),
            vec![below(9.4)],
        ),
        // Stated twice, but the same.
        ("#51,#60,#68,#61", whole, vec![]),
        // 9.5 and 10.25 rad are not 9.5 and 10.25 mm.
        ("#51,#69,#61", (None, Some(10.25)), vec![below(9.5)]),
        ("#51,#60,#71", (Some(9.5), None), vec![above(10.25)]),
        ("#51,#69,#60,#61", whole, vec![below(9.5)]),
        ("#51,#60,#69,#61", whole, vec![below(9.5)]),
        ("#51,#69,#71", (None, None), vec![both(9.5, 10.25)]),
    ] {
        let got = read(items, &more);
        assert_eq!(got.skipped, vec![], "{items}");
        let limits = &got.parts[0].pmi.dimensions[0].limits;
        assert!(
            matches!(limits, Some(Limits::Deviations { lower, upper }) if (*lower, *upper) == (-0.5, 0.25)),
            "{items}: {limits:?}"
        );
        assert_eq!(held(&got), range, "{items}");
        let want: Vec<_> = want.into_iter().map(|l| lost(50, l)).collect();
        assert_eq!(got.partial, want, "{items}");
    }
    // With a fit the deviations give nothing, so the other one is said, whichever it is.
    let fit = more.replace(
        "TOLERANCE_VALUE(#64,#65)",
        "LIMITS_AND_FITS('H','hole','7','')",
    );
    for (items, [a, b]) in [("#51,#66,#60", [9.4, 9.5]), ("#51,#60,#66", [9.5, 9.4])] {
        let got = read(items, &fit);
        assert_eq!(held(&got), (Some(b), None), "{items}");
        assert_eq!(got.partial, vec![lost(50, below(a))], "{items}");
    }
}

/// A standard and a stated count are of an id's first definition too.
#[test]
fn what_a_second_definition_of_an_id_says_of_the_part_is_not_read() {
    let standard = "#70=PRODUCT_DEFINITION('',$,$,#71);
#71=PRODUCT_DEFINITION_CONTEXT('',$,'');
#72=PRODUCT_DEFINITION_CONTEXT_ASSOCIATION(#70,#71,$);
#73=APPLIED_DOCUMENT_REFERENCE(#74,'',(#71));
#74=DOCUMENT('','','',$);
#75=DOCUMENT_PRODUCT_EQUIVALENCE('','',#74,#76);
#76=PRODUCT('ISO 1101','','',());";
    let of = "PRODUCT_DEFINITION_SHAPE('','',#9900)";
    let on = "PRODUCT_DEFINITION_SHAPE('','',#70)";
    let got = changed(of, on, standard);
    assert_eq!(got.parts[0].pmi.standard, Some(Standard::Iso1101));
    let entity = "#73=APPLIED_DOCUMENT_REFERENCE(#74,'',(#71));";
    let unrelated = standard.replace(entity, "#73=CARTESIAN_POINT('',(0.,0.,0.));");
    let got = changed(of, on, &format!("{unrelated}\nENDSEC;\nDATA;\n{entity}"));
    assert_eq!(got.parts[0].pmi.standard, None);

    // A figure of the part and one of the position #43, each by its own link.
    let stated = |links: &str| {
        let more = format!(
            "#80=PROPERTY_DEFINITION('pmi validation property','',#1);
#81=PROPERTY_DEFINITION('pmi validation property','',#43);
#82=REPRESENTATION('',(#83,#84),$);
#83=INTEGER_REPRESENTATION_ITEM('number of dimensional sizes',7);
#84=DESCRIPTIVE_REPRESENTATION_ITEM('datum references','A');
{links}"
        );
        let text = TEXT.replacen("ENDSEC;\nEND-ISO", &format!("{more}\nENDSEC;\nEND-ISO"), 1);
        let ex = parse(&text).unwrap().exchange;
        (
            counts::stated(&ex).stated.len(),
            elements::stated(&ex).stated.len(),
        )
    };
    let links = "#85=PROPERTY_DEFINITION_REPRESENTATION(#80,#82);
#86=PROPERTY_DEFINITION_REPRESENTATION(#81,#82);";
    assert_eq!(stated(links), (1, 1));
    let points = "#85=CARTESIAN_POINT('',(0.,0.,0.));\n#86=CARTESIAN_POINT('',(0.,0.,0.));";
    assert_eq!(
        stated(&format!("{points}\nENDSEC;\nDATA;\n{links}")),
        (0, 0)
    );
}

/// What an aspect lies on, where a target is placed and which standard applies are the same in
/// simple and in complex instances.
#[test]
fn the_links_of_the_pmi_are_the_same_in_each_way_they_are_written() {
    let same = |old: &str, new: &str, more: &str, entity: &str, complex: &str| {
        assert_eq!(more.matches(entity).count(), 1, "{entity}");
        let simple = changed(old, new, more);
        assert_eq!((&simple.skipped, &simple.partial), (&vec![], &vec![]));
        let got = changed(old, new, &more.replace(entity, complex));
        assert_eq!(got, simple, "{complex}");
        simple
    };
    let flat = "#60=FLATNESS_TOLERANCE('','',#40,#61);
#61=SHAPE_ASPECT('',$,#1,.T.);
#62=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#61,#10,#12);";
    let usage = "GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#61,#10,#12)";
    let complex = "(GEOMETRIC_ITEM_SPECIFIC_USAGE()\
ITEM_IDENTIFIED_REPRESENTATION_USAGE('','',#61,#10,#12))";
    let got = same("", "", flat, usage, complex);
    assert_eq!(got.parts[0].pmi.tolerances.len(), 3);

    let target = "#60=PLACED_DATUM_TARGET_FEATURE('','point',#1,.T.,'1');
#61=SHAPE_ASPECT_RELATIONSHIP('',$,#60,#32);
#62=PROPERTY_DEFINITION('','',#60);
#63=SHAPE_DEFINITION_REPRESENTATION(#62,#64);
#64=SHAPE_REPRESENTATION_WITH_PARAMETERS('',(#65),#69);
#65=AXIS2_PLACEMENT_3D('orientation',#66,#67,#68);
#66=CARTESIAN_POINT('',(1.,2.,3.));
#67=DIRECTION('',(0.,0.,1.));
#68=DIRECTION('',(1.,0.,0.));
#69=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNIT_ASSIGNED_CONTEXT((#5,#70,#71))REPRESENTATION_CONTEXT('',''));
#70=(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.));
#71=(NAMED_UNIT(*)SI_UNIT($,.STERADIAN.)SOLID_ANGLE_UNIT());";
    let shape = "SHAPE_DEFINITION_REPRESENTATION(#62,#64)";
    let complex = "(PROPERTY_DEFINITION_REPRESENTATION(#62,#64)SHAPE_DEFINITION_REPRESENTATION())";
    let got = same("", "", target, shape, complex);
    assert_eq!(got.parts[0].pmi.targets.len(), 1);

    let standard = "#70=PRODUCT_DEFINITION('',$,$,#71);
#71=PRODUCT_DEFINITION_CONTEXT('',$,'');
#72=PRODUCT_DEFINITION_CONTEXT_ASSOCIATION(#70,#71,$);
#73=APPLIED_DOCUMENT_REFERENCE(#74,'',(#71));
#74=DOCUMENT('','','',$);
#75=DOCUMENT_PRODUCT_EQUIVALENCE('','',#74,#76);
#76=PRODUCT('ISO 1101','','',());";
    for (entity, complex) in [
        (
            "APPLIED_DOCUMENT_REFERENCE(#74,'',(#71))",
            "(APPLIED_DOCUMENT_REFERENCE((#71))DOCUMENT_REFERENCE(#74,''))",
        ),
        (
            "DOCUMENT_PRODUCT_EQUIVALENCE('','',#74,#76)",
            "(DOCUMENT_PRODUCT_ASSOCIATION('','',#74,#76)DOCUMENT_PRODUCT_EQUIVALENCE())",
        ),
    ] {
        let (of, on) = (
            "PRODUCT_DEFINITION_SHAPE('','',#9900)",
            "PRODUCT_DEFINITION_SHAPE('','',#70)",
        );
        let got = same(of, on, standard, entity, complex);
        assert_eq!(got.parts[0].pmi.standard, Some(Standard::Iso1101));
    }
}

/// The direction a target may move in is read in each way it is written, and one that cannot be
/// read skips the target as a direction with a word for a number does.
#[test]
fn a_targets_movable_direction_is_never_left_out() {
    let target = |direction: &str| {
        let more = format!(
            "#60=PLACED_DATUM_TARGET_FEATURE('','point',#1,.T.,'1');
#61=SHAPE_ASPECT_RELATIONSHIP('',$,#60,#32);
#62=PROPERTY_DEFINITION('','',#60);
#63=SHAPE_DEFINITION_REPRESENTATION(#62,#64);
#64=SHAPE_REPRESENTATION_WITH_PARAMETERS('',(#65,#72),#69);
#65=AXIS2_PLACEMENT_3D('orientation',#66,#67,#68);
#66=CARTESIAN_POINT('',(1.,2.,3.));
#67=DIRECTION('',(0.,0.,1.));
#68=DIRECTION('',(1.,0.,0.));
#69=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNIT_ASSIGNED_CONTEXT((#5,#70,#71))REPRESENTATION_CONTEXT('',''));
#70=(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.));
#71=(NAMED_UNIT(*)SI_UNIT($,.STERADIAN.)SOLID_ANGLE_UNIT());
#72={direction};"
        );
        changed("", "", &more)
    };
    let simple = target("DIRECTION('movable direction',(0.,1.,0.))");
    let [read] = &simple.parts[0].pmi.targets[..] else {
        panic!("{:?}", simple.skipped);
    };
    let TargetKind::Placed { movable, .. } = &read.kind else {
        panic!("{read:?}");
    };
    assert_eq!(*movable, Some([0.0, 1.0, 0.0]));
    let complex = "(DIRECTION((0.,1.,0.))GEOMETRIC_REPRESENTATION_ITEM()\
REPRESENTATION_ITEM('movable direction'))";
    assert_eq!(target(complex), simple);
    let flat = target("DIRECTION('movable direction',(0.,1.))");
    let skipped: Vec<_> = flat.skipped.iter().map(|s| (s.entity, &s.why)).collect();
    assert_eq!(skipped, [(60, &Skip::Broken)]);
}

/// A dimension the reader does not read is no frame: a composite relationship from one to a
/// tolerance is skipped as what it is, as one from a dimension that is read, and the tolerance
/// not as a dimension.
#[test]
fn a_dimension_that_is_not_read_leads_no_frames() {
    let kind = "EXTERNALLY_DEFINED_DIMENSION_DEFINITION";
    let unread = format!("{kind}(#20,'thread','external size dimension',#99)");
    let below = |upper: u64| {
        let relationship = "GEOMETRIC_TOLERANCE_RELATIONSHIP('composite','',";
        let got = changed(
            "",
            "",
            &format!("#60={unread};\n#61={relationship}#{upper},#46);"),
        );
        let skipped = got.skipped.into_iter().map(|s| (s.entity, s.why));
        let mut skipped: Vec<_> = skipped.collect();
        skipped.sort_by_key(|s| s.0);
        skipped
    };
    let want = [
        (46, Skip::ToleranceRelationship),
        (60, Skip::Kind(kind.into())),
        (61, Skip::ToleranceRelationship),
    ];
    assert_eq!(below(50), want);
    assert_eq!(below(60), want);
}

/// A material modifier is said wherever no record holds it: one of a reference that is on no
/// datum of its own, as the second of two is, and as any other modifier. One that a record holds
/// is not said.
#[test]
fn a_material_modifier_is_held_or_said() {
    const M: &str = "MAXIMUM_MATERIAL_REQUIREMENT";
    const L: &str = "LEAST_MATERIAL_REQUIREMENT";
    const T: &str = "TRANSLATION";
    let compartment = "#32,(SIMPLE_DATUM_REFERENCE_MODIFIER(.MAXIMUM_MATERIAL_REQUIREMENT.))";
    let listed = |words: &[&str]| {
        let modifier = |w: &&str| format!("SIMPLE_DATUM_REFERENCE_MODIFIER(.{w}.)");
        words.iter().map(modifier).collect::<Vec<_>>().join(",")
    };
    // The tolerance #43 with `words` on a reference to `base`: its compartment, or an element of
    // the common datum it is on. What a skip or a record of it says, and the materials it holds.
    let read = |element: bool, base: &str, words: &[&str]| {
        let own = format!("{base},({})", listed(words));
        let (on, of) = if element {
            ("COMMON_DATUM_LIST((#60,#61)),$", own.as_str())
        } else {
            (own.as_str(), "#32,$")
        };
        let more = format!(
            "#60=DATUM_REFERENCE_ELEMENT('',$,#1,.F.,#32,$);
#61=DATUM_REFERENCE_ELEMENT('',$,#1,.F.,{of});
#62=(COMMON_DATUM()COMPOSITE_SHAPE_ASPECT()DATUM('A-A')SHAPE_ASPECT('',$,#1,.F.));"
        );
        let got = changed(compartment, on, &more);
        let tolerance = &got.parts[0].pmi.tolerances[0];
        let held: Vec<_> = match &got.skipped[..] {
            [] => tolerance.datums[0]
                .references
                .iter()
                .filter_map(DatumRef::material)
                .chain(
                    tolerance.datums[0]
                        .modifiers
                        .iter()
                        .filter_map(DatumModifier::material),
                )
                .collect(),
            [s] => {
                assert_eq!((s.entity, &s.why), (43, &Skip::DatumReference));
                vec![]
            }
            more => panic!("{more:?}"),
        };
        let partial = got.partial.into_iter().map(|p| p.lost);
        let lost = got
            .skipped
            .iter()
            .flat_map(|s| s.lost.clone())
            .chain(partial);
        let said: Vec<_> = lost
            .map(|l| match l {
                Loss::DatumModifier {
                    letters,
                    word,
                    value_mm: None,
                } => (letters, word),
                other => panic!("{other:?}"),
            })
            .collect();
        (got.skipped.is_empty(), held, said)
    };
    let (common, max, least) = (
        "COMMON_DATUM_LIST((#60,#61))",
        Material::Maximum,
        Material::Least,
    );
    for element in [false, true] {
        for (words, material, rest) in [
            (&[M][..], max, &[][..]),
            (&[L], least, &[]),
            (&[T, L], least, &[]),
            (&[M, L, M], max, &[L]),
        ] {
            let rest = rest.iter().map(|w| ("A".to_owned(), (*w).to_owned()));
            let want = (true, vec![material], rest.collect());
            assert_eq!(read(element, "#32", words), want, "{element} {words:?}");
        }
        // A COMMON_DATUM entity and a feature are no datum of a reference.
        for (base, letters) in [("#62", "A-A"), ("#30", "")] {
            for words in [&[M][..], &[L], &[T], &[M, L, T]] {
                let said = words.iter().map(|w| (letters.to_owned(), (*w).to_owned()));
                let want = (false, vec![], said.collect());
                assert_eq!(
                    read(element, base, words),
                    want,
                    "{element} {base} {words:?}"
                );
            }
        }
    }
    // Only the first material modifier of the whole compartment is held.
    for (words, held, rest) in [
        (&[][..], vec![], vec![]),
        (&[M], vec![max], vec![]),
        (&[L], vec![least], vec![]),
        (&[T], vec![], vec![]),
        (&[M, L, T], vec![max], vec![(String::new(), L.to_owned())]),
    ] {
        assert_eq!(read(false, common, words), (true, held, rest));
    }
    let frame = "GEOMETRIC_TOLERANCE_WITH_MODIFIERS((.MAXIMUM_MATERIAL_REQUIREMENT.))";
    for (own, material, other) in [
        (
            ".LEAST_MATERIAL_REQUIREMENT.,.MAXIMUM_MATERIAL_REQUIREMENT.",
            least,
            M,
        ),
        (
            ".MAXIMUM_MATERIAL_REQUIREMENT.,.LEAST_MATERIAL_REQUIREMENT.",
            max,
            L,
        ),
    ] {
        let two = format!("GEOMETRIC_TOLERANCE_WITH_MODIFIERS(({own}))");
        let got = changed(frame, &two, "");
        assert_eq!(got.parts[0].pmi.tolerances[0].modifiers, [material.into()]);
        assert_eq!(got.partial, [lost(43, Loss::Modifier(other.into()))]);
    }
}
