// Written for solidcorex (docs/research/100-step-pmi.md, slice 14). Apache-2.0.
//! Dimensions of files that say something twice, or that contradict themselves: what is right of
//! them is read, writes again and reads back; and files made to keep a reader busy.

use super::dimensions::{INCHES, block_and_pin, documents, inch_file, inches, near, of, size};
use super::*;
use scx_step::pmi::{
    AngleSide, Bound, DimensionModifier, Format, Formats, Limit, Loss, Range, Unit,
};
use scx_step::write::Omitted;

/// The dimension read of [`INCHES`] with `old` made `new` and the instances `more`, and its
/// losses. It writes, on a face of a body of ours, and reads back equal.
fn read_and_written(old: &str, new: &str, more: &str) -> (Dimension<FileItem>, Vec<Loss>) {
    let got = inch_file(old, new, more);
    assert_eq!(got.skipped, vec![], "{new}");
    let (bodies, side) = block_and_pin();
    let (pmi, left) = got.parts[0]
        .pmi
        .map(|_| Ok::<_, core::convert::Infallible>(vec![side.clone()]));
    assert_eq!(left, vec![]);
    let w = export(&bodies, pmi.clone()).unwrap();
    assert_eq!(w.omitted, vec![], "{new}");
    let want = on_file(&w, &pmi);
    let (ex, _) = read_back(&w.into_parts().0.text);
    let back = read_pmi(&ex);
    assert_eq!((&back.skipped, &back.partial), (&vec![], &vec![]), "{new}");
    assert_eq!(back.parts[0].pmi.dimensions.len(), 1);
    let (back, want) = (&back.parts[0].pmi.dimensions[0], &want.dimensions[0]);
    near(back.value, want.value.unwrap());
    let shape = |d: &Dimension<FileItem>| {
        (
            (d.measured.clone(), d.formats, d.bound, d.qualifier),
            (d.modifiers.clone(), d.range.is_some(), d.limits.is_some()),
        )
    };
    assert_eq!(shape(back), shape(want), "{new}");
    let lost = got.partial.iter().map(|p| p.lost.clone()).collect();
    (got.parts[0].pmi.dimensions[0].clone(), lost)
}

fn limit(id: u32, name: &str, value: f64) -> String {
    format!(
        "#{id}=(LENGTH_MEASURE_WITH_UNIT()MEASURE_REPRESENTATION_ITEM()\
MEASURE_WITH_UNIT(LENGTH_MEASURE({value:?}),#7)REPRESENTATION_ITEM('{name}'));\n"
    )
}

fn note(id: u32, words: &str) -> String {
    format!("#{id}=DESCRIPTIVE_REPRESENTATION_ITEM('dimensional note','{words}');\n")
}

/// Limits written as values that are not in order, or beside a basic value, are a loss and not
/// in the record, so that the dimension still writes. Of limits stated twice the last is held.
#[test]
fn limits_that_contradict_the_dimension_do_not_keep_it_from_the_file() {
    let range = |a: f64, b: f64| limit(61, "lower limit", a) + &limit(62, "upper limit", b);
    let lost = |lower: f64, upper: f64| {
        [Loss::ValueRange {
            lower: Some(lower * 25.4),
            upper: Some(upper * 25.4),
        }]
    };
    let (old, new) = ("('',(#51),$)", "('',(#51,#61,#62,#63),$)");
    for (a, b) in [(11.0, 9.0), (11.0, 11.0)] {
        let (d, said) = read_and_written(old, new, &(range(a, b) + &note(63, "square")));
        assert_eq!(d.range, None);
        assert_eq!(d.modifiers, [DimensionModifier::Square]);
        assert!(d.limits.is_some());
        assert_eq!(said, lost(a, b));
    }

    // Basic, without the deviations no basic dimension has.
    let more = range(9.0, 11.0) + &note(63, "theoretical");
    let data = INCHES
        .replacen("#57=PLUS_MINUS_TOLERANCE(#56,#50);\n", "", 1)
        .replacen(old, new, 1);
    let text = format!("{data}{more}\nENDSEC;\nEND-ISO-10303-21;\n");
    let got = read_pmi(&parse(&text).unwrap().exchange);
    let d = &got.parts[0].pmi.dimensions[0];
    assert_eq!((d.range, d.qualifier), (None, Some(Qualifier::Theoretical)));
    assert_eq!(got.partial[0].lost, lost(9.0, 11.0)[0]);

    let twice = range(9.0, 11.0) + &limit(63, "upper limit", 12.0);
    let (d, said) = read_and_written(old, new, &twice);
    near(d.extremes().0, 9.0 * 25.4);
    near(d.extremes().1, 12.0 * 25.4);
    let first = Loss::ValueRange {
        lower: None,
        upper: Some(11.0 * 25.4),
    };
    assert_eq!(said, [first]);
}

/// The words of Table 7 are its words in any case and with spaces about them, as those of the
/// other tables are: such a note is no modifier, which would not write.
#[test]
fn a_reference_dimension_is_one_in_any_case() {
    for words in ["auxiliary", " Auxiliary "] {
        let (old, new) = ("('',(#51),$)", "('',(#51,#61),$)");
        let (d, said) = read_and_written(old, new, &note(61, words));
        assert_eq!(d.qualifier, Some(Qualifier::Auxiliary));
        assert_eq!(d.modifiers, []);
        assert_eq!(said, []);
    }
}

/// Two deviations in two units, which `tolerance_value` WR2 does not allow, each have their
/// number; the upper's format is a loss, as one file cannot say both.
#[test]
fn deviations_in_two_units_keep_their_numbers() {
    let (d, said) = read_and_written("LENGTH_MEASURE(0.1),#7", "LENGTH_MEASURE(2.54),#5", "");
    near(d.extremes().1, 256.54);
    assert_eq!(d.formats.lower, Some(inches(2, 2)));
    assert_eq!(d.formats.upper, None);
    assert_eq!(said, [Loss::NumberFormat("NR2 2.2".into())]);
}

/// A second nominal value that is no number does not take the first away. An angle for a length
/// is no value: as a deviation its radians were read as millimetres.
#[test]
fn a_number_of_another_kind_is_no_value() {
    let bad = "#61=(LENGTH_MEASURE_WITH_UNIT()MEASURE_REPRESENTATION_ITEM()\
MEASURE_WITH_UNIT(LENGTH_MEASURE(1.),#999)REPRESENTATION_ITEM('nominal value'));\n";
    let (d, _) = read_and_written("('',(#51),$)", "('',(#51,#61),$)", bad);
    near(d.value, 254.0);

    let got = inch_file(
        "#54=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(-0.05),#7);",
        "#54=PLANE_ANGLE_MEASURE_WITH_UNIT(PLANE_ANGLE_MEASURE(-0.05),#2);",
        "",
    );
    assert!(got.parts.iter().all(|p| p.pmi.dimensions.is_empty()));
    let skipped: Vec<_> = got.skipped.iter().map(|s| (s.entity, &s.why)).collect();
    assert_eq!(skipped, [(50, &Skip::NoValue)]);
}

/// An angle that is also a location along a path is read as the angle; the path is a loss.
#[test]
fn an_angle_has_no_path() {
    let got = inch_file(
        "",
        "",
        "#70=(ANGULAR_LOCATION(.SMALL.)DIMENSIONAL_LOCATION()DIMENSIONAL_LOCATION_WITH_PATH(#20)\
SHAPE_ASPECT_RELATIONSHIP('','',#20,#22));
#71=(MEASURE_REPRESENTATION_ITEM()MEASURE_WITH_UNIT(PLANE_ANGLE_MEASURE(90.),#3)\
PLANE_ANGLE_MEASURE_WITH_UNIT()REPRESENTATION_ITEM('nominal value'));
#72=SHAPE_DIMENSION_REPRESENTATION('',(#71),$);
#73=DIMENSIONAL_CHARACTERISTIC_REPRESENTATION(#70,#72);",
    );
    let all = &got.parts[0].pmi.dimensions;
    let d = all.iter().find(|d| d.is_angle()).unwrap();
    assert!((d.value.unwrap() - core::f64::consts::FRAC_PI_2).abs() < 1e-10);
    assert_eq!(d.path, []);
    let lost: Vec<_> = got.partial.iter().map(|p| (p.entity, &p.lost)).collect();
    let path = Loss::Entity("DIMENSIONAL_LOCATION_WITH_PATH".into());
    assert_eq!(lost, [(70, &path)]);
}

/// Every number format, of the value, the deviations and the limits, in millimetres and in two
/// other units, in one file, reads back as it was written, and so does every number.
#[test]
fn every_format_reads_back_in_every_unit() {
    let (bodies, side) = block_and_pin();
    let forms = [(true, false), (false, false), (true, true), (false, true)];
    let mut formats = Vec::new();
    for unit in [None, Some(Unit::Inch), Some(Unit::Micrometre)] {
        for (before, after) in (0..4).flat_map(|b| (0..5).map(move |a| (b, a))) {
            formats.extend(forms.map(|(padded, signed)| Format {
                padded,
                signed,
                unit,
                ..Format::new(before, after)
            }));
        }
    }
    let dimensions = formats.iter().map(|&f| {
        let k = f64::from(f.before) + f64::from(f.after) / 8.0;
        let end = |value| {
            Some(Limit {
                value,
                format: Some(f),
            })
        };
        Dimension {
            limits: Some(Limits::Deviations {
                upper: 0.1 + k,
                lower: -0.3,
            }),
            range: Some(Range {
                lower: end(9.7 + k),
                upper: end(10.1 + 2.0 * k),
            }),
            formats: Formats {
                value: Some(f),
                upper: Some(f),
                lower: Some(f),
            },
            ..size(Size::Diameter, vec![side.clone()], 10.0 + k)
        }
    });
    let pmi = of(dimensions.collect());
    let w = export(&bodies, pmi.clone()).unwrap();
    assert_eq!(w.omitted, vec![]);
    let (ex, _) = read_back(&w.into_parts().0.text);
    let got = read_pmi(&ex);
    assert_eq!((&got.skipped, &got.partial), (&vec![], &vec![]));
    let got = &got.parts[0].pmi.dimensions;
    assert_eq!(got.len(), pmi.dimensions.len());
    let numbers = |limits: &Option<Limits>, range: Option<Range>| {
        let Some(Limits::Deviations { upper, lower }) = limits else {
            panic!("{limits:?}")
        };
        let range = range.unwrap();
        let (l, u) = (range.lower.unwrap(), range.upper.unwrap());
        ([*upper, *lower, l.value, u.value], [l.format, u.format])
    };
    for (d, want) in got.iter().zip(&pmi.dimensions) {
        assert_eq!(d.formats, want.formats);
        near(d.value, want.value.unwrap());
        let ((a, formats), (b, wanted)) = (
            numbers(&d.limits, d.range),
            numbers(&want.limits, want.range),
        );
        assert_eq!(formats, wanted);
        for (a, b) in a.into_iter().zip(b) {
            near(Some(a), b);
        }
    }
}

/// An end a range does not give is the one the deviations or the bound give.
#[test]
fn a_range_with_one_end_leaves_the_other_to_the_deviations() {
    let (_, side) = block_and_pin();
    let one = Range {
        lower: Some(Limit {
            value: 9.0,
            format: None,
        }),
        upper: None,
    };
    let d = Dimension {
        range: Some(one),
        limits: Some(Limits::Deviations {
            upper: 0.5,
            lower: -0.5,
        }),
        ..size(Size::Diameter, vec![side.clone()], 10.0)
    };
    assert_eq!(d.extremes(), (Some(9.0), Some(10.5)));
    let d = Dimension {
        limits: None,
        bound: Some(Bound::Maximum),
        ..d
    };
    assert_eq!(d.extremes(), (Some(9.0), Some(10.0)));
    let d = size(Size::Angle(AngleSide::Small), vec![side], 1.0);
    assert_eq!(d.extremes(), (None, None));
}

/// The file of `pmi` on the block and the pin.
fn write_by(bodies: &[Brep], pmi: Pmi<On>, options: WriteOptions) -> Result<Written, WriteError> {
    let part = Part {
        name: "Part",
        bodies: vec![Body::new("Block", &bodies[0]), Body::new("Pin", &bodies[1])],
        pmi,
        ..Part::default()
    };
    run(|cx| write(&[part], 0, &options, cx))
}

fn strict() -> WriteOptions {
    WriteOptions::default().refusing_unwritable()
}

/// What the strict file of the one dimension `d` reads back as, with nothing lost on the way.
fn strictly_back(bodies: &[Brep], d: &Dimension<On>) -> Dimension<FileItem> {
    let w = write_by(bodies, of(vec![d.clone()]), strict()).unwrap();
    assert_eq!(w.omitted, vec![]);
    let got = read_pmi(&read_back(&w.into_parts().0.text).0);
    assert_eq!((&got.skipped, &got.partial), (&vec![], &vec![]));
    got.parts[0].pmi.dimensions[0].clone()
}

/// A number its format's unit does not hold would be another one in the file: the dimension is
/// left out and listed, or the file refused. In millimetres the same numbers write and read back.
#[test]
fn numbers_that_their_unit_does_not_hold_are_not_written() {
    const TINY: f64 = f64::from_bits(1);
    let (bodies, side) = block_and_pin();
    let show = |unit| Format {
        unit,
        ..Format::new(1, 3)
    };
    let plain = |value| size(Size::Diameter, vec![side.clone()], value);
    let shown = |value, unit| Dimension {
        formats: Formats {
            value: Some(show(unit)),
            ..Formats::default()
        },
        ..plain(value)
    };
    let range = |ends: [(f64, Option<Unit>); 2]| {
        let [lower, upper] = ends.map(|(value, unit)| {
            let format = Some(show(unit));
            Some(Limit { value, format })
        });
        Dimension {
            range: Some(Range { lower, upper }),
            ..plain(7.0)
        }
    };
    // One of the two has the format, and both are written in its unit.
    let deviations = |[lower, upper]: [f64; 2], unit| Dimension {
        limits: Some(Limits::Deviations { upper, lower }),
        formats: Formats {
            upper: Some(show(unit)),
            ..Formats::default()
        },
        ..plain(7.0)
    };
    let near = [7.000000000000001, 7.000000000000002];
    let (inch, micrometre) = (Some(Unit::Inch), Some(Unit::Micrometre));
    for (lost, held) in [
        (shown(TINY, inch), shown(TINY, None)),
        (shown(1e306, micrometre), shown(1e306, None)),
        (
            range(near.map(|v| (v, inch))),
            range(near.map(|v| (v, None))),
        ),
        (
            range([(TINY, inch), (8.0, None)]),
            range([(TINY, None), (8.0, None)]),
        ),
        (deviations([TINY, 0.1], inch), deviations([TINY, 0.1], None)),
        (
            deviations([-0.1, -TINY], inch),
            deviations([-0.1, -TINY], None),
        ),
        (
            deviations([0.1, 1e306], micrometre),
            deviations([0.1, 1e306], None),
        ),
        (deviations(near, inch), deviations(near, None)),
    ] {
        let e = write_by(&bodies, of(vec![lost.clone()]), strict()).unwrap_err();
        let WriteError::Pmi { record, cause, .. } = &e else {
            panic!("{e:?}");
        };
        assert_eq!(*record, Record::Dimension(0));
        assert_eq!(cause.name(), "step_pmi_value_in_unit", "{lost:?}");
        assert!(cause.to_string().contains("when written in "), "{cause}");
        // The one beside it is in the file.
        let both = of(vec![lost.clone(), plain(3.0)]);
        let w = write_by(&bodies, both, WriteOptions::default()).unwrap();
        let left = Omitted::Pmi {
            record: Record::Dimension(0),
            cause: cause.clone(),
        };
        assert_eq!(w.omitted, vec![(0, left)]);
        let got = read_pmi(&read_back(&w.into_parts().0.text).0);
        assert_eq!(got.parts[0].pmi.dimensions.len(), 1);

        let back = strictly_back(&bodies, &held);
        assert_eq!(back.value, held.value);
        assert_eq!((back.limits, back.range), (held.limits, held.range));
    }
    // Limits in two units are in their order when they are read.
    let two = range([(7.0, inch), (7.1, None)]);
    let back = strictly_back(&bodies, &two).range.unwrap();
    assert!(back.lower.unwrap().value < back.upper.unwrap().value);
}

/// The reader takes 64 notes of a dimension, its qualifier among them. What the writer has past
/// that is listed, or the file refused, so that a file reads back as it was said to be.
#[test]
fn modifiers_past_those_a_reader_takes_are_listed() {
    let (bodies, side) = block_and_pin();
    let word = |k| DimensionModifier::of(&format!("text{k}"));
    let with = |count, qualifier| Dimension {
        qualifier,
        modifiers: (0..count).map(word).collect(),
        ..size(Size::Diameter, vec![side.clone()], 10.0)
    };
    let auxiliary = Some(Qualifier::Auxiliary);
    for (qualifier, held) in [(None, 64), (auxiliary, 63)] {
        let all = with(held, qualifier);
        assert_eq!(strictly_back(&bodies, &all).modifiers, all.modifiers);
        let more = of(vec![with(held + 2, qualifier)]);
        let e = write_by(&bodies, more.clone(), strict()).unwrap_err();
        let first = format!("text{held}");
        assert!(
            matches!(&e, WriteError::Pmi { cause: PmiCause::TooManyModifiers { word }, .. }
                if *word == first),
            "{e:?}"
        );
        let w = write_by(&bodies, more, WriteOptions::default()).unwrap();
        let left = [held, held + 1].map(|k| Omitted::Modifier {
            record: Record::Dimension(0),
            datum: None,
            word: format!("text{k}"),
        });
        assert_eq!(w.omitted, left.map(|o| (0, o)));
        let got = read_pmi(&read_back(&w.into_parts().0.text).0);
        assert_eq!((&got.skipped, &got.partial), (&vec![], &vec![]));
        let back = &got.parts[0].pmi.dimensions[0];
        assert_eq!(
            (back.qualifier, &back.modifiers),
            (qualifier, &all.modifiers)
        );
    }
}

/// A standard without an agreed text refuses the file where nothing may be left out, and a
/// document of another of the part's contexts is no standard of its dimensions.
#[test]
fn another_standard_refuses_a_file_that_leaves_nothing_out() {
    const DIMENSIONING: &str = "geometrical dimensioning and tolerancing representation";
    let steel = ("EN 10025", "EN 10025-2");
    let read = |application: &str| {
        let more = documents(&[steel]).replace(DIMENSIONING, application);
        let shape = "PRODUCT_DEFINITION_SHAPE('','',$)";
        let got = inch_file(shape, "PRODUCT_DEFINITION_SHAPE('','',#80)", &more);
        got.parts[0].pmi.standard.clone()
    };
    let other = Standard::Other {
        product: steel.0.into(),
        edition: Some(steel.1.into()),
    };
    assert_eq!(read(DIMENSIONING), Some(other.clone()));
    assert_eq!(read("mechanical design"), None);

    let (bodies, side) = block_and_pin();
    let write_with = |pmi, options| write_by(&bodies, pmi, options);
    let mut pmi = of(vec![size(Size::Diameter, vec![side], 10.0)]);
    pmi.standard = Some(other.clone());
    let e = write_with(pmi.clone(), strict()).unwrap_err();
    assert_eq!(e.name(), "step_write_standard");
    assert!(matches!(e, WriteError::Standard { part: 0, standard } if standard == other));
    let w = write_with(pmi.clone(), WriteOptions::default()).unwrap();
    assert_eq!(w.omitted, vec![(0, Omitted::Standard(other))]);
    // With no record there is nothing it is the standard of.
    pmi.dimensions.clear();
    assert_eq!(write_with(pmi, strict()).unwrap().omitted, vec![]);
}

/// The entities `line` gives for each of `count` numbers from 1000 on.
fn many(count: usize, line: impl Fn(usize) -> String) -> String {
    (1000..1000 + count).map(line).collect()
}

/// Many sizes of one pattern of thousands of features: each asks for the list of them, though
/// the first has no item to read. The read stops within its room and says so.
#[test]
fn a_shared_pattern_is_not_gathered_for_each_size() {
    const SIZES: usize = 3000;
    const FEATURES: usize = 30_000;
    let mut more = String::from(
        "#90=COMPOSITE_GROUP_SHAPE_ASPECT('','pattern of features',#1,.T.);
#91=SHAPE_ASPECT('',$,#1,.T.);\n",
    );
    for k in 100_000..100_000 + FEATURES {
        more += &format!("#{k}=SHAPE_ASPECT_RELATIONSHIP('','',#90,#91);\n");
    }
    more += &many(SIZES, |k| {
        format!("#{k}=DIMENSIONAL_SIZE(#90,'diameter');\n")
    });
    let got = inch_file("", "", &more);
    assert_eq!(got.parts[0].pmi.dimensions.len(), 1);
    let count = |why: Skip| got.skipped.iter().filter(|s| s.why == why).count();
    let (looked, past) = (count(Skip::NoItems), count(Skip::TooManyItems));
    assert_eq!(looked + past, SIZES);
    // 64 for each entity and 1024 more, over the 30,000 of one look at the pattern: some 72.
    assert!((1..100).contains(&looked), "{looked}");
}

/// Many sizes of one value with 64 long modifiers: each would have them all as its own. Past the
/// room a size is skipped with its cause, and one without modifiers is read.
#[test]
fn shared_modifiers_are_held_within_the_room_of_the_read() {
    const SIZES: usize = 2000;
    let long = "n".repeat(190);
    let mut more: String = (100..164).map(|k| note(k, &format!("{long}{k}"))).collect();
    let ids: Vec<String> = (100..164).map(|k| format!("#{k}")).collect();
    more += &format!(
        "#61=COMPOUND_REPRESENTATION_ITEM('',LIST_REPRESENTATION_ITEM(({})));
#62=SHAPE_DIMENSION_REPRESENTATION('',(#51,#61),$);\n",
        ids.join(",")
    );
    more += &many(SIZES, |k| {
        format!(
            "#{k}=DIMENSIONAL_SIZE(#20,'diameter');
#{}=DIMENSIONAL_CHARACTERISTIC_REPRESENTATION(#{k},#62);\n",
            k + 10_000
        )
    });
    more += "#90000=DIMENSIONAL_SIZE(#20,'radius');
#90001=DIMENSIONAL_CHARACTERISTIC_REPRESENTATION(#90000,#52);\n";
    let got = inch_file("", "", &more);
    let dimensions = &got.parts[0].pmi.dimensions;
    let held: usize = dimensions.iter().map(|d| d.modifiers.len()).sum();
    let entities = 40 + 64 + 2 + 2 * SIZES + 2;
    assert!(held > 0 && held <= 4 * (entities + 1024), "{held}");
    assert_eq!(held % 64, 0);
    let past = got
        .skipped
        .iter()
        .filter(|s| s.why == Skip::TooManyItems)
        .count();
    assert_eq!(past, SIZES - held / 64);
    assert_eq!(dimensions.len(), held / 64 + 2);
}

/// Many sizes of one class with long texts: each would have them as its own.
#[test]
fn a_shared_class_is_held_within_the_room_of_the_read() {
    const SIZES: usize = 2000;
    let mut more = format!(
        "#90=LIMITS_AND_FITS('{}','hole','7','');\n",
        "H".repeat(20_000)
    );
    more += &many(SIZES, |k| {
        format!(
            "#{k}=DIMENSIONAL_SIZE(#20,'diameter');
#{}=PLUS_MINUS_TOLERANCE(#90,#{k});\n",
            k + 10_000
        )
    });
    let got = inch_file("", "", &more);
    let fits = |d: &&Dimension<FileItem>| matches!(d.limits, Some(Limits::Fit { .. }));
    let held = got.parts[0].pmi.dimensions.iter().filter(fits).count();
    let past = |s: &&Skipped| s.why == Skip::TooManyItems;
    assert_eq!(held + got.skipped.iter().filter(past).count(), SIZES);
    // A hundred notes each, of 4 for each entity and for 1024 more.
    assert!(
        (1..=4 * (40 + 2 * SIZES + 1024) / 100).contains(&held),
        "{held}"
    );
}
