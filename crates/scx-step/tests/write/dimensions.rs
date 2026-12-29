// Written for solidcorex (docs/research/100-step-pmi.md, slice 14). Apache-2.0.
//! What a dimension says beside its value and deviations (RP 4.1 §5.1.6 to §5.4), written and
//! read back, read from files written by hand, and counted in the NIST files. The numbers are
//! those of scx issue 424.

use super::*;
use scx_p21::protocol::Ap242Edition;
use scx_step::pmi::{
    AngleSide, Bound, DimensionModifier, Format, Formats, Limit, Loss, Principle, Range, Unit,
};
use scx_step::write::{Omitted, plan};

/// A block with a pin beside it, and the pin's side.
pub(super) fn block_and_pin() -> (Vec<Brep>, On) {
    let bodies = vec![block([0.0; 3], [40.0, 30.0, 10.0]), pin(60.0)];
    let side = on(1, Item::Face(cylinders(&bodies[1])[0].1));
    (bodies, side)
}

pub(super) fn size(size: Size, items: Vec<On>, value: f64) -> Dimension<On> {
    Dimension::new(Measured::Size { size, items }, value)
}

pub(super) fn of(dimensions: Vec<Dimension<On>>) -> Pmi<On> {
    Pmi {
        dimensions,
        ..Pmi::default()
    }
}

/// Writes `pmi`, reads the text back whole, and gives what was read with the file. Values may
/// differ by the rounding of a unit.
fn there_and_back(bodies: &[Brep], pmi: &Pmi<On>) -> (Exchange, Vec<Dimension<FileItem>>) {
    let w = export(bodies, pmi.clone()).unwrap();
    let want = on_file(&w, pmi);
    let (ex, _) = read_back(&w.into_parts().0.text);
    let got = read_pmi(&ex);
    assert_eq!((&got.skipped, &got.partial), (&vec![], &vec![]));
    let got = got.parts[0].pmi.dimensions.clone();
    assert_eq!(got, want.dimensions);
    (ex, got)
}

pub(super) fn inches(before: u8, after: u8) -> Format {
    Format {
        unit: Some(Unit::Inch),
        ..Format::new(before, after)
    }
}

pub(super) fn near(got: Option<f64>, want: f64) {
    let got = got.unwrap();
    assert!((got - want).abs() <= 1e-12 * want.abs(), "{got} {want}");
}

/// One dimension with each of Table 8's 24 modifiers, one with three of them, and one with words
/// the table does not have: each reads back equal, the three in their order and in one compound
/// item named `modifiers` (RP 4.1 §5.3).
#[test]
fn every_modifier_of_the_table_writes_and_reads_back() {
    let (bodies, side) = block_and_pin();
    let with = |modifiers: Vec<DimensionModifier>| Dimension {
        modifiers,
        ..size(Size::Diameter, vec![side.clone()], 10.0)
    };
    let mut dimensions: Vec<_> = DimensionModifier::all().map(|m| with(vec![m])).collect();
    assert_eq!(dimensions.len(), 24);
    let three = [
        DimensionModifier::Statistical,
        DimensionModifier::ControlledRadius,
        DimensionModifier::ContinuousFeature,
    ];
    dimensions.push(with(three.to_vec()));
    dimensions.push(with(vec![DimensionModifier::Other("per agreement".into())]));
    let (ex, got) = there_and_back(&bodies, &of(dimensions));
    assert_eq!(got[24].modifiers, three);
    let compounds = named(&ex, "COMPOUND_REPRESENTATION_ITEM");
    assert_eq!(compounds.len(), 26);
    for (_, c) in compounds {
        assert_eq!(c.params()[0].as_str(), Some("modifiers"));
        let Param::Typed { name, value } = &c.params()[1] else {
            panic!("{c:?}")
        };
        assert_eq!(name, "LIST_REPRESENTATION_ITEM");
        for note in value.as_list().unwrap() {
            let note = get(&ex, rid(note));
            assert_eq!(note.name(), "DESCRIPTIVE_REPRESENTATION_ITEM");
            assert_eq!(note.params()[0].as_str(), Some("dimensional note"));
        }
    }
}

/// ⌀10 with +0.1 and -0.05, shown with two decimals: 10, between 9.95 and 10.1. The deviations'
/// format is a `MEASURE_QUALIFICATION`, which no representation item may have (WR2).
#[test]
fn a_toleranced_diameter_keeps_its_two_decimals() {
    let (bodies, side) = block_and_pin();
    let two = Some(Format::new(2, 2));
    let d = Dimension {
        limits: Some(Limits::Deviations {
            upper: 0.1,
            lower: -0.05,
        }),
        formats: Formats {
            value: two,
            upper: two,
            lower: two,
        },
        ..size(Size::Diameter, vec![side.clone()], 10.0)
    };
    let (ex, got) = there_and_back(&bodies, &of(vec![d]));
    assert_eq!(got[0].value, Some(10.0));
    near(got[0].extremes().0, 9.95);
    near(got[0].extremes().1, 10.1);
    assert_eq!(got[0].formats.value.unwrap().after, 2);
    let formats = named(&ex, "VALUE_FORMAT_TYPE_QUALIFIER");
    assert_eq!(formats.len(), 1);
    assert_eq!(formats[0].1.params()[0].as_str(), Some("NR2 2.2"));
    let qualified = named(&ex, "MEASURE_QUALIFICATION");
    assert_eq!(qualified.len(), 2);
    for (_, q) in qualified {
        let measure = get(&ex, rid(&q.params()[2]));
        assert!(!measure.has("REPRESENTATION_ITEM"));
        assert_eq!(rid(&q.params()[3].as_list().unwrap()[0]), formats[0].0);
    }
}

/// A file in inches of two faces with a size (#50) of 10 in, +0.1 and -0.05, shown with two
/// decimals. #3 is the degree, #7 the inch, #9 a yard.
pub(super) const INCHES: &str = "ISO-10303-21;
HEADER;
FILE_DESCRIPTION((''),'2;1');
FILE_NAME('','',(''),(''),'','','');
FILE_SCHEMA(('AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF'));
ENDSEC;
DATA;
#1=PRODUCT_DEFINITION_SHAPE('','',$);
#2=(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.));
#3=(CONVERSION_BASED_UNIT('DEGREE',#4)NAMED_UNIT(*)PLANE_ANGLE_UNIT());
#4=PLANE_ANGLE_MEASURE_WITH_UNIT(PLANE_ANGLE_MEASURE(0.01745329252),#2);
#5=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));
#6=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#5);
#7=(CONVERSION_BASED_UNIT('INCH',#6)LENGTH_UNIT()NAMED_UNIT(*));
#8=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(914.4),#5);
#9=(CONVERSION_BASED_UNIT('YARD',#8)LENGTH_UNIT()NAMED_UNIT(*));
#10=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#11,#12),$);
#11=ADVANCED_FACE('',(),$,.T.);
#12=ADVANCED_FACE('',(),$,.T.);
#20=SHAPE_ASPECT('',$,#1,.T.);
#21=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#20,#10,#11);
#22=SHAPE_ASPECT('',$,#1,.T.);
#23=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#22,#10,#12);
#50=DIMENSIONAL_SIZE(#20,'diameter');
#51=(LENGTH_MEASURE_WITH_UNIT()MEASURE_REPRESENTATION_ITEM()MEASURE_WITH_UNIT(LENGTH_MEASURE(10.),#7)QUALIFIED_REPRESENTATION_ITEM((#60))REPRESENTATION_ITEM('nominal value'));
#52=SHAPE_DIMENSION_REPRESENTATION('',(#51),$);
#53=DIMENSIONAL_CHARACTERISTIC_REPRESENTATION(#50,#52);
#54=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(-0.05),#7);
#55=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(0.1),#7);
#56=TOLERANCE_VALUE(#54,#55);
#57=PLUS_MINUS_TOLERANCE(#56,#50);
#58=MEASURE_QUALIFICATION('','',#54,(#60));
#59=MEASURE_QUALIFICATION('','',#55,(#60));
#60=VALUE_FORMAT_TYPE_QUALIFIER('NR2 2.2');
";

/// What is read of [`INCHES`] with `old` made `new` and the instances `more`.
pub(super) fn inch_file(old: &str, new: &str, more: &str) -> Read {
    assert!(old.is_empty() || INCHES.contains(old), "{old}");
    let data = if old.is_empty() {
        INCHES.to_owned()
    } else {
        INCHES.replacen(old, new, 1)
    };
    read_pmi(
        &parse(&format!("{data}{more}\nENDSEC;\nEND-ISO-10303-21;\n"))
            .unwrap()
            .exchange,
    )
}

/// The one dimension of a file read whole.
fn only(got: &Read) -> &Dimension<FileItem> {
    assert_eq!((&got.skipped, &got.partial), (&vec![], &vec![]));
    let [d] = &got.parts[0].pmi.dimensions[..] else {
        panic!("{got:?}")
    };
    d
}

/// The same diameter in a file in inches: 254 mm, between 252.73 mm and 256.54 mm, still shown
/// with two decimals of an inch.
#[test]
fn a_file_in_inches_gives_millimetres_and_says_what_the_decimals_count() {
    let got = inch_file("", "", "");
    let d = only(&got);
    near(d.value, 254.0);
    near(d.extremes().0, 252.73);
    near(d.extremes().1, 256.54);
    let format = Some(inches(2, 2));
    assert_eq!(
        d.formats,
        Formats {
            value: format,
            upper: format,
            lower: format
        }
    );
}

/// 0.425 in with three decimals is 10.795 mm, and is 0.425 in with three decimals again in a
/// file scx writes: three decimals of a millimetre would be another number. The deviations go
/// with it, one of them without a format of its own (`tolerance_value` WR2: one unit).
#[test]
fn a_value_shown_in_inches_is_written_in_inches() {
    let (bodies, side) = block_and_pin();
    let d = Dimension {
        limits: Some(Limits::Deviations {
            upper: 0.0312 * 25.4,
            lower: -0.01 * 25.4,
        }),
        formats: Formats {
            value: Some(inches(0, 3)),
            upper: Some(inches(0, 4)),
            lower: None,
        },
        ..size(Size::Diameter, vec![side.clone()], 0.425 * 25.4)
    };
    near(d.value, 10.795);
    let (ex, _) = there_and_back(&bodies, &of(vec![d]));
    let inch = named(&ex, "CONVERSION_BASED_UNIT");
    assert_eq!(inch.len(), 1);
    let unit = inch[0].0;
    let value = |id: u64| {
        let e = get(&ex, id);
        let p = e.record("MEASURE_WITH_UNIT").unwrap_or_else(|| e.params());
        let Param::Typed { value, .. } = &p[0] else {
            panic!("{e:?}")
        };
        (value.as_f64().unwrap(), rid(&p[1]))
    };
    let nominal = named(&ex, "QUALIFIED_REPRESENTATION_ITEM")[0].0;
    assert_eq!(value(nominal), (0.425, unit));
    let range = named(&ex, "TOLERANCE_VALUE")[0].1;
    assert_eq!(value(rid(&range.params()[0])), (-0.01, unit));
    assert_eq!(value(rid(&range.params()[1])), (0.0312, unit));
}

/// Each part's one distance as the file itself has it, by the part's name: its nominal value and
/// its lower and upper deviation, each a number, the unit it is in and its number format.
fn shown(ex: &Exchange) -> std::collections::BTreeMap<String, [(f64, String, String); 3]> {
    let format = |qualifiers: &Param| {
        let f = get(ex, rid(&qualifiers.as_list().unwrap()[0]));
        assert_eq!(f.name(), "VALUE_FORMAT_TYPE_QUALIFIER");
        f.params()[0].as_str().unwrap().to_owned()
    };
    let number = |id: u64| {
        let e = get(ex, id);
        let p = e.record("MEASURE_WITH_UNIT").unwrap_or_else(|| e.params());
        let Param::Typed { value, .. } = &p[0] else {
            panic!("{e:?}")
        };
        let unit = get(ex, rid(&p[1]));
        let name = match (unit.record("CONVERSION_BASED_UNIT"), unit.record("SI_UNIT")) {
            (Some(c), None) => c[0].as_str().unwrap().to_owned(),
            (None, Some(si)) => si.iter().filter_map(Param::as_enum).collect(),
            _ => panic!("{unit:?}"),
        };
        let format = match e.record("QUALIFIED_REPRESENTATION_ITEM") {
            Some(q) => format(&q[0]),
            None => {
                let given = named(ex, "MEASURE_QUALIFICATION");
                let q = given.iter().find(|q| rid(&q.1.params()[2]) == id).unwrap();
                format(&q.1.params()[3])
            }
        };
        (value.as_f64().unwrap(), name, format)
    };
    named(ex, "DIMENSIONAL_LOCATION")
        .iter()
        .map(|(id, d)| {
            let shape = get(ex, rid(&get(ex, rid(&d.params()[2])).params()[2]));
            let formation = get(ex, rid(&get(ex, rid(&shape.params()[2])).params()[2]));
            let product = get(ex, rid(&formation.params()[2]));
            let of = |kind: &str, dimension: usize, other: usize| {
                let all = named(ex, kind);
                let x = all.iter().find(|x| rid(&x.1.params()[dimension]) == *id);
                get(ex, rid(&x.unwrap().1.params()[other]))
            };
            let value = of("DIMENSIONAL_CHARACTERISTIC_REPRESENTATION", 0, 1);
            let nominal = rid(&value.params()[1].as_list().unwrap()[0]);
            let range = of("PLUS_MINUS_TOLERANCE", 1, 0);
            let ends = [&range.params()[0], &range.params()[1]];
            (
                product.params()[1].as_str().unwrap().to_owned(),
                [number(nominal), number(rid(ends[0])), number(rid(ends[1]))],
            )
        })
        .collect()
}

/// One file with a part in inches and one in millimetres: each keeps its unit and decimals, in
/// the file, on the bodies that come in from it, and in the file those are written to.
#[test]
fn a_part_in_inches_and_one_in_millimetres_each_keep_their_unit_and_decimals() {
    let names = ["Inches", "Millimetres"];
    let assembly = |parts: &[(Brep, Pmi<On>)]| {
        let mut all = vec![Part {
            name: "Root",
            part_number: "",
            revision: "",
            bodies: vec![],
            children: (1..=parts.len())
                .map(|part| Child::new(part, at([50.0 * part as f64, 0.0, 0.0])))
                .collect(),
            pmi: Pmi::default(),
            ..Part::default()
        }];
        all.extend(parts.iter().zip(names).map(|((body, pmi), name)| Part {
            name,
            part_number: "",
            revision: "",
            bodies: vec![Body::new("Block", body)],
            children: vec![],
            pmi: pmi.clone(),
            ..Part::default()
        }));
        let opts = WriteOptions::default().without_validation();
        let w = run(|cx| write(&all, 0, &opts, cx)).unwrap();
        w.into_parts().0.text
    };
    // The width of a block, 0.425 in or 12.5 mm, with deviations in the same unit.
    let part = |width: f64, [lower, upper]: [f64; 2], value: Format, deviations: Format| {
        let body = block([0.0; 3], [width, 30.0, 10.0]);
        let face = |v| vec![on(0, Item::Face(plane(&body, 0, v)))];
        let measured = Measured::Distance {
            location: Location::Linear,
            from: face(0.0),
            to: face(width),
        };
        let d = Dimension {
            limits: Some(Limits::Deviations { upper, lower }),
            formats: Formats {
                value: Some(value),
                upper: Some(deviations),
                lower: Some(deviations),
            },
            ..Dimension::new(measured, width)
        };
        (body, of(vec![d]))
    };
    let inch = Unit::Inch.scale();
    let signed = |format| Format {
        signed: true,
        ..format
    };
    let given = [
        part(
            0.425 * inch,
            [-0.01 * inch, 0.0312 * inch],
            inches(0, 3),
            signed(inches(0, 4)),
        ),
        part(
            12.5,
            [-0.05, 0.1],
            Format::new(2, 1),
            signed(Format::new(1, 2)),
        ),
    ];
    let row = |numbers: [f64; 3], unit: &str, formats: [&str; 2]| {
        let [value, lower, upper] = numbers.map(|n| (n, unit.to_owned()));
        let [first, rest] = formats.map(str::to_owned);
        [
            (value.0, value.1, first),
            (lower.0, lower.1, rest.clone()),
            (upper.0, upper.1, rest),
        ]
    };
    let want = std::collections::BTreeMap::from([
        (
            "Inches".to_owned(),
            row([0.425, -0.01, 0.0312], "INCH", ["NR2 0.3", "NR2S 0.4"]),
        ),
        (
            "Millimetres".to_owned(),
            row([12.5, -0.05, 0.1], "MILLIMETRE", ["NR2 2.1", "NR2S 1.2"]),
        ),
    ]);
    let numbers = |d: &Dimension<On>| (d.value, d.limits.clone(), d.formats);

    let mut text = assembly(&given);
    // Written, read onto the bodies, and those written and read again.
    for round in 1..=2 {
        let (ex, imp) = read_back(&text);
        assert_eq!(shown(&ex), want, "round {round}");
        let got = read_pmi(&ex);
        assert_eq!((&got.skipped, &got.partial), (&vec![], &vec![]));
        let back = on_bodies(&got, &imp.built);
        assert_eq!(back.parts.len(), 2);
        let mut parts = Vec::new();
        for (back, (_, given)) in back.parts.into_iter().zip(&given) {
            assert_eq!(back.left, vec![]);
            let [d] = &back.pmi.dimensions[..] else {
                panic!("{back:?}")
            };
            assert_eq!(numbers(d), numbers(&given.dimensions[0]), "round {round}");
            // Its body is the only one of the part it goes back into.
            let Measured::Distance { from, .. } = &d.measured else {
                panic!("{d:?}")
            };
            let body = from[0].body;
            let (pmi, _) = back.pmi.map(|o: &On| -> Result<Vec<On>, ()> {
                assert_eq!(o.body, body);
                Ok(vec![on(0, o.item.clone())])
            });
            parts.push((imp.built[body].body.clone(), pmi));
        }
        text = assembly(&parts);
    }
}

/// Every unit a format may count in is written so that it reads back as itself.
#[test]
fn every_unit_reads_back_as_itself() {
    let (bodies, side) = block_and_pin();
    for unit in Unit::ALL {
        let measured = if unit.is_angle() {
            Size::Angle(AngleSide::Small)
        } else {
            Size::Diameter
        };
        let format = Format {
            unit: Some(unit),
            padded: false,
            signed: true,
            ..Format::new(3, 1)
        };
        let d = Dimension {
            formats: Formats {
                value: Some(format),
                ..Formats::default()
            },
            ..size(measured, vec![side.clone()], 1.0)
        };
        let w = export(&bodies, of(vec![d])).unwrap();
        let (ex, _) = read_back(&w.into_parts().0.text);
        let got = read_pmi(&ex);
        let d = only(&got);
        near(d.value, 1.0);
        assert_eq!(d.formats.value, Some(format));
    }
}

/// R5 with `maximum`: 5 is the largest radius and there is no smallest.
#[test]
fn a_maximum_radius_has_no_lower_limit() {
    let (bodies, side) = block_and_pin();
    let with = |bound| Dimension {
        bound: Some(bound),
        ..size(Size::Radius, vec![side.clone()], 5.0)
    };
    let bounds = [Bound::Maximum, Bound::Minimum, Bound::Average];
    let (_, got) = there_and_back(&bodies, &of(bounds.map(with).to_vec()));
    let extremes: Vec<_> = got.iter().map(Dimension::extremes).collect();
    assert_eq!(
        extremes,
        [(None, Some(5.0)), (Some(5.0), None), (None, None)]
    );
    assert_eq!(got[0].limits, None);
}

/// An angle of 350° on the large side stays 350° and is not taken for 10°, of one feature
/// (`ANGULAR_SIZE`) and between two; so does one a file has in degrees.
#[test]
fn a_reflex_angle_stays_what_it_is() {
    let (bodies, side) = block_and_pin();
    let angle = 350.0 * Unit::Degree.scale();
    let degrees = Formats {
        value: Some(Format {
            unit: Some(Unit::Degree),
            ..Format::new(3, 0)
        }),
        ..Formats::default()
    };
    let one = size(Size::Angle(AngleSide::Large), vec![side.clone()], angle);
    let face = |v| on(0, Item::Face(plane(&bodies[0], 0, v)));
    let two = Measured::Angle {
        from: vec![face(0.0)],
        to: vec![face(40.0)],
    };
    let shown = Dimension {
        formats: degrees,
        ..one.clone()
    };
    let pmi = of(vec![one, shown, Dimension::new(two, angle)]);
    let (ex, got) = there_and_back(&bodies, &pmi);
    for d in &got {
        assert!(d.is_angle());
        near(d.value, angle);
    }
    let sizes = named(&ex, "ANGULAR_SIZE");
    assert_eq!(sizes.len(), 2);
    for (_, e) in sizes {
        assert_eq!(e.params()[2].as_enum(), Some("LARGE"));
    }

    let got = inch_file(
        "#50=DIMENSIONAL_SIZE(#20,'diameter');",
        "#70=ANGULAR_SIZE(#20,'cone angle',.LARGE.);",
        "#71=(MEASURE_REPRESENTATION_ITEM()MEASURE_WITH_UNIT(PLANE_ANGLE_MEASURE(350.),#3)\
         PLANE_ANGLE_MEASURE_WITH_UNIT()REPRESENTATION_ITEM('nominal value'));
#72=SHAPE_DIMENSION_REPRESENTATION('',(#71),$);
#73=DIMENSIONAL_CHARACTERISTIC_REPRESENTATION(#70,#72);",
    );
    let d = only(&got);
    let items = vec![FileItem::Face(11)];
    let large = Size::Angle(AngleSide::Large);
    assert_eq!(d.measured, Measured::Size { size: large, items });
    assert!((d.value.unwrap().to_degrees() - 350.0).abs() < 1e-6);
}

/// A size and a distance along a path, limits written as values beside deviations and alone, a
/// principle of their own, an angle and a path of a size that establishes a datum, and the angle
/// of a pattern: all read back equal, on the file and on the imported bodies, and the paths' edge
/// is part of what the dimension affects.
#[test]
fn paths_ranges_principles_and_datum_angles_read_back() {
    let (bodies, side) = block_and_pin();
    let b = &bodies[0];
    let edge = |z: f64| {
        let e = edge(b, |p| (p[2] - z).abs() < 1e-9 && p[1].abs() < 1e-9);
        on(0, Item::Edge(e))
    };
    let face = |v| on(0, Item::Face(plane(b, 0, v)));
    let limit = |value| {
        Some(Limit {
            value,
            format: Some(Format::new(2, 2)),
        })
    };
    let range = Range {
        lower: limit(9.95),
        upper: limit(10.1),
    };
    let small = Size::Angle(AngleSide::Small);
    let dimensions = vec![
        Dimension {
            path: vec![edge(0.0)],
            principle: Some(Principle::Independency),
            ..size(Size::CurveLength, vec![edge(10.0)], 40.0)
        },
        Dimension {
            path: vec![edge(0.0)],
            principle: Some(Principle::Envelope),
            ..Dimension::new(
                Measured::Distance {
                    location: Location::Curved,
                    from: vec![face(0.0)],
                    to: vec![face(40.0)],
                },
                40.0,
            )
        },
        Dimension {
            range: Some(range),
            limits: Some(Limits::Deviations {
                upper: 0.1,
                lower: -0.05,
            }),
            ..size(Size::Diameter, vec![side.clone()], 10.0)
        },
        Dimension {
            range: Some(Range {
                upper: None,
                ..range
            }),
            ..size(Size::Diameter, vec![side.clone()], 10.0)
        },
        Dimension {
            datum: Some("A".into()),
            ..size(small, vec![side.clone()], 1.0)
        },
        Dimension {
            datum: Some("B".into()),
            path: vec![edge(0.0)],
            ..size(Size::CurveLength, vec![edge(10.0)], 40.0)
        },
        Dimension::new(
            Measured::Pattern {
                size: small,
                features: vec![vec![face(0.0)], vec![side.clone()]],
            },
            1.0,
        ),
    ];
    let pmi = of(dimensions);
    let w = export(&bodies, pmi.clone()).unwrap();
    // Every entity and word of these is in the first edition.
    assert_eq!((w.edition, &w.needing), (Ap242Edition::First, &vec![]));
    let want = on_file(&w, &pmi);
    let (ex, imp) = read_back(&w.into_parts().0.text);
    let got = read_pmi(&ex);
    assert_eq!((&got.skipped, &got.partial), (&vec![], &vec![]));
    assert_eq!(got.parts[0].pmi, want);
    assert_eq!(
        got.parts[0].pmi.dimensions[2].extremes(),
        (Some(9.95), Some(10.1))
    );
    let moved = on_bodies(&got, &imp.built);
    assert_eq!(moved.parts[0].left, vec![]);
    let path = &moved.parts[0].pmi.dimensions[0].path;
    assert!(matches!(
        path[..],
        [On {
            item: Item::Edge(_),
            ..
        }]
    ));
    for name in ["DIMENSIONAL_SIZE_WITH_PATH", "ANGULAR_SIZE"] {
        assert_eq!(named(&ex, name).len(), 2, "{name}");
    }
    assert_eq!(named(&ex, "DIMENSIONAL_LOCATION_WITH_PATH").len(), 1);
}

/// The lines of a plain dimension at 3e3dc893, without their own ids.
const BEFORE: &str = "\
DIMENSIONAL_SIZE(#164,'diameter');
(LENGTH_MEASURE_WITH_UNIT()MEASURE_REPRESENTATION_ITEM()MEASURE_WITH_UNIT(LENGTH_MEASURE(10.),#5)REPRESENTATION_ITEM('nominal value'));
DESCRIPTIVE_REPRESENTATION_ITEM('dimensional note','auxiliary');
SHAPE_DIMENSION_REPRESENTATION('',(#167,#168),#9);
DIMENSIONAL_CHARACTERISTIC_REPRESENTATION(#166,#169);
(LENGTH_MEASURE_WITH_UNIT()MEASURE_REPRESENTATION_ITEM()MEASURE_WITH_UNIT(LENGTH_MEASURE(-0.05),#5)REPRESENTATION_ITEM('lower limit'));
(LENGTH_MEASURE_WITH_UNIT()MEASURE_REPRESENTATION_ITEM()MEASURE_WITH_UNIT(LENGTH_MEASURE(0.1),#5)REPRESENTATION_ITEM('upper limit'));
TOLERANCE_VALUE(#171,#172);
PLUS_MINUS_TOLERANCE(#173,#166);";

/// A plain dimension is the same entities as before slice 14, in the same order: the lines are
/// those the writer gave at 3e3dc893.
#[test]
fn a_plain_dimension_is_written_as_before() {
    let (bodies, side) = block_and_pin();
    let d = Dimension {
        limits: Some(Limits::Deviations {
            upper: 0.1,
            lower: -0.05,
        }),
        qualifier: Some(Qualifier::Auxiliary),
        ..size(Size::Diameter, vec![side.clone()], 10.0)
    };
    let text = export(&bodies, of(vec![d])).unwrap().into_parts().0.text;
    let tail: String = text
        .lines()
        .skip_while(|l| !l.contains("DIMENSIONAL_SIZE("))
        // Without a standard no context follows, but the part's category (#2344).
        .take_while(|l| !l.contains("PRODUCT_RELATED_PRODUCT_CATEGORY("))
        .map(|l| l.split_once('=').unwrap().1.trim())
        .collect::<Vec<_>>()
        .join("\n");
    assert_eq!(tail, BEFORE, "{tail}");
}

/// What of a dimension does not write refuses the file, each with its cause.
#[test]
fn a_dimension_that_cannot_be_written_says_why() {
    let (bodies, side) = block_and_pin();
    let plain = size(Size::Diameter, vec![side.clone()], 10.0);
    let edge = on(0, Item::Edge(bodies[0].edges().next().unwrap().id()));
    let limit = |value| {
        Some(Limit {
            value,
            format: None,
        })
    };
    let two = Some(Format::new(1, 2));
    let degrees = Some(Format {
        unit: Some(Unit::Degree),
        ..Format::new(1, 2)
    });
    let deviations = Some(Limits::Deviations {
        upper: 0.1,
        lower: -0.1,
    });
    let formats = |value, upper, lower| Formats {
        value,
        upper,
        lower,
    };
    let modifier = |words: &str| PmiCause::DimensionModifier {
        words: words.into(),
    };
    let words = |list: &[&str]| -> Vec<DimensionModifier> {
        list.iter()
            .map(|w| DimensionModifier::Other((*w).into()))
            .collect()
    };
    let with = |change: &dyn Fn(&mut Dimension<On>)| {
        let mut d = plain.clone();
        change(&mut d);
        d
    };
    let range = |lower, upper| Some(Range { lower, upper });
    #[rustfmt::skip]
    let cases = [
        (with(&|d| d.value = None), PmiCause::NoValue),
        (with(&|d| d.range = range(limit(10.1), limit(9.9))),
            PmiCause::Range { lower: Some(10.1), upper: Some(9.9) }),
        (with(&|d| d.range = range(None, None)), PmiCause::Range { lower: None, upper: None }),
        (with(&|d| d.range = range(None, limit(f64::INFINITY))),
            PmiCause::Range { lower: None, upper: Some(f64::INFINITY) }),
        (with(&|d| {
            d.qualifier = Some(Qualifier::Theoretical);
            d.range = range(limit(9.9), limit(10.1));
        }), PmiCause::TheoreticalToleranced),
        (with(&|d| {
            d.measured = Measured::Size { size: Size::Angle(AngleSide::Small), items: vec![side.clone()] };
            d.value = Some(1.0);
            d.path = vec![edge.clone()];
        }), PmiCause::PathOfAnAngle),
        (with(&|d| d.formats = formats(None, two, None)), PmiCause::Format),
        (with(&|d| d.formats = formats(degrees, None, None)), PmiCause::Format),
        (with(&|d| {
            d.limits = deviations.clone();
            d.formats = formats(None, two, Some(inches(1, 2)));
        }), PmiCause::Format),
        (with(&|d| d.modifiers = words(&[""])), modifier("")),
        (with(&|d| d.modifiers = words(&["statistical"])), modifier("statistical")),
        (with(&|d| d.modifiers = words(&["theoretical"])), modifier("theoretical")),
        (with(&|d| d.modifiers = vec![DimensionModifier::Square; 2]), modifier("square")),
    ];
    for (d, want) in cases {
        let e = export(&bodies, of(vec![plain.clone(), d])).unwrap_err();
        let WriteError::Pmi { record, cause, .. } = &e else {
            panic!("{e:?}")
        };
        assert_eq!((record, cause), (&Record::Dimension(1), &want));
        assert!(cause.name().starts_with("step_pmi_"), "{e}");
    }
}

/// A dimension without a nominal value is read with its limits, whether it has no
/// representation at all or one of its limits alone, and its value says so; it does not write.
/// A nominal value that is no length is not taken for none.
#[test]
fn a_dimension_without_a_value_keeps_its_limits() {
    let none = "#53=DIMENSIONAL_CHARACTERISTIC_REPRESENTATION(#50,#52);";
    let got = inch_file(none, "", "");
    let d = only(&got);
    assert_eq!((d.value, d.extremes()), (None, (None, None)));
    assert!(matches!(d.limits, Some(Limits::Deviations { .. })));
    let got = inch_file(
        "REPRESENTATION_ITEM('nominal",
        "REPRESENTATION_ITEM('upper",
        "",
    );
    assert_eq!(got.parts[0].pmi.dimensions[0].value, None);
    let got = inch_file("'nominal value'", "'upper limit'", "");
    let d = only(&got);
    near(d.extremes().1, 254.0);
    assert_eq!(d.value, None);
    for (old, new) in [
        (
            "MEASURE_WITH_UNIT(LENGTH_MEASURE(10.),#7)",
            "MEASURE_WITH_UNIT(LENGTH_MEASURE(10.),#99)",
        ),
        ("(LENGTH_MEASURE(10.),#7)", "(PLANE_ANGLE_MEASURE(10.),#3)"),
    ] {
        let got = inch_file(old, new, "");
        assert_eq!(got.parts, vec![]);
        assert_eq!(got.skipped.len(), 1);
        assert_eq!(
            (got.skipped[0].entity, &got.skipped[0].why),
            (50, &Skip::NoValue)
        );
    }
}

/// An ISO 286 class whose grade a file has with its letters (`'G6','hole',''`) is the class.
#[test]
fn a_class_written_in_one_word_is_letters_and_grade() {
    let class = |deviation: &str, grade: &str| {
        Some(Limits::Fit {
            deviation: deviation.into(),
            grade: grade.into(),
        })
    };
    for (words, want) in [
        ("'G6','hole',''", class("G", "6")),
        ("'zc11','','',''", class("zc", "11")),
        ("'H','hole','7'", class("H", "7")),
        ("'H','hole',''", class("H", "")),
    ] {
        let got = inch_file(
            "TOLERANCE_VALUE(#54,#55)",
            &format!("LIMITS_AND_FITS({words},'')"),
            "",
        );
        assert_eq!(only(&got).limits, want, "{words}");
    }
}

/// What the fields do not hold is still said: a format in a unit scx has no name for or of
/// another form, a qualifier that is not of Table 6 or not of the nominal value, a limit that is
/// no length, and notes past the bound. The numbers are read all the same.
#[test]
fn what_a_dimension_says_past_its_fields_is_an_entry() {
    let said = |old: &str, new: &str, more: &str| {
        let got = inch_file(old, new, more);
        assert_eq!(got.skipped, vec![], "{new}");
        assert_eq!(got.parts[0].pmi.dimensions.len(), 1, "{new}");
        let losses: Vec<Loss> = got.partial.iter().map(|p| p.lost.clone()).collect();
        (got.parts[0].pmi.dimensions[0].clone(), losses)
    };
    let text = |w: &str| w.to_owned();
    let (d, lost) = said("LENGTH_MEASURE(10.),#7", "LENGTH_MEASURE(10.),#9", "");
    near(d.value, 9144.0);
    assert_eq!(d.formats.value, None);
    assert_eq!(lost, [Loss::NumberFormat(text("NR2 2.2"))]);
    let (d, lost) = said("'NR2 2.2'", "'NR3 2.2E1'", "");
    assert_eq!(d.formats, Formats::default());
    assert_eq!(lost, [Loss::NumberFormat(text("NR3 2.2E1"))]);
    let designed = "#61=TYPE_QUALIFIER('designed');\n#62=TYPE_QUALIFIER('minimum');";
    let (d, lost) = said("ITEM((#60))", "ITEM((#60,#61,#62))", designed);
    assert_eq!(d.bound, Some(Bound::Minimum));
    assert_eq!(lost, [Loss::ValueQualifier(text("designed"))]);
    let (d, lost) = said("#55,(#60)", "#55,(#60,#61)", designed);
    assert_eq!((d.bound, d.formats.upper), (None, Some(inches(2, 2))));
    assert_eq!(lost, [Loss::ValueQualifier(text("designed"))]);
    let angle = "#61=(MEASURE_REPRESENTATION_ITEM()MEASURE_WITH_UNIT(PLANE_ANGLE_MEASURE(1.),#2)\
                 PLANE_ANGLE_MEASURE_WITH_UNIT()REPRESENTATION_ITEM('upper limit'));";
    let (d, lost) = said("('',(#51),$)", "('',(#51,#61),$)", angle);
    assert_eq!(d.range, None);
    let angle = Loss::ValueRange {
        lower: None,
        upper: Some(1.0),
    };
    assert_eq!(lost, [angle]);

    let ids: Vec<String> = (100..400).map(|k| format!("#{k}")).collect();
    let notes: String = (100..400)
        .map(|k| format!("#{k}=DESCRIPTIVE_REPRESENTATION_ITEM('dimensional note','w{k}');\n"))
        .collect();
    let compound = format!(
        "#61=COMPOUND_REPRESENTATION_ITEM('modifiers',LIST_REPRESENTATION_ITEM(({})));\n{notes}",
        ids.join(",")
    );
    let (d, lost) = said("('',(#51),$)", "('',(#51,#61),$)", &compound);
    assert_eq!(d.modifiers.len(), 64);
    let mut past: Vec<Loss> = (164..228)
        .map(|k| Loss::DimensionNote(format!("w{k}")))
        .collect();
    past.push(Loss::More);
    assert_eq!(lost, past);
    let ids = vec!["#60"; 300].join(",");
    let (d, lost) = said("ITEM((#60))", &format!("ITEM(({ids}))"), "");
    assert_eq!(d.formats.value, Some(inches(2, 2)));
    assert_eq!(lost, []);
}

/// A note longer than a record keeps is not cut short in it: it is said, alone and in a compound,
/// and the notes beside it are held. The writer names one too. 200 bytes are kept, and in a
/// standard's text as well.
#[test]
fn a_note_too_long_to_keep_is_said_and_not_cut_short() {
    let (kept, long) = ("n".repeat(200), "n".repeat(201));
    for compound in ["#61,#62,#63", "#64"] {
        let more = format!(
            "#61=DESCRIPTIVE_REPRESENTATION_ITEM('dimensional note','{long}');
#62=DESCRIPTIVE_REPRESENTATION_ITEM('dimensional note','statistical');
#63=DESCRIPTIVE_REPRESENTATION_ITEM('dimensional note','{kept}');
#64=COMPOUND_REPRESENTATION_ITEM('',LIST_REPRESENTATION_ITEM((#61,#62,#63)));"
        );
        let got = inch_file("('',(#51),$)", &format!("('',(#51,{compound}),$)"), &more);
        assert_eq!(got.skipped, vec![]);
        let held = [
            DimensionModifier::Statistical,
            DimensionModifier::Other(kept.clone()),
        ];
        assert_eq!(got.parts[0].pmi.dimensions[0].modifiers, held);
        let said: Vec<_> = got.partial.iter().map(|p| p.lost.clone()).collect();
        assert_eq!(said, [Loss::DimensionNote(kept.clone())], "{compound}");
    }

    let (bodies, side) = block_and_pin();
    let with = |words: &str| {
        of(vec![Dimension {
            modifiers: vec![DimensionModifier::Other(words.into())],
            ..size(Size::Diameter, vec![side.clone()], 10.0)
        }])
    };
    let (_, back) = there_and_back(&bodies, &with(&kept));
    assert_eq!(back[0].modifiers, [DimensionModifier::Other(kept)]);
    let part = Part {
        name: "Part",
        bodies: vec![Body::new("Block", &bodies[0]), Body::new("Pin", &bodies[1])],
        pmi: with(&long),
        ..Part::default()
    };
    let w = run(|cx| write(&[part], 0, &WriteOptions::default(), cx)).unwrap();
    let cause = PmiCause::DimensionModifier { words: long };
    let record = Record::Dimension(0);
    assert!(w.omitted.contains(&(0, Omitted::Pmi { record, cause })));
}

/// Dimensions that share a compound of many items, each through a value of its own or all through
/// one, look at a few of them each: the record holds the notes among its first 64 items, and all
/// the items are gone through only as long as the work stays within the bound of the read. Items
/// that are no notes count as well.
#[test]
fn a_shared_compound_is_not_gone_through_for_each_dimension() {
    const DIMENSIONS: usize = 400;
    const ITEMS: usize = 20_000;
    let measure = "(LENGTH_MEASURE_WITH_UNIT()MEASURE_REPRESENTATION_ITEM()\
MEASURE_WITH_UNIT(LENGTH_MEASURE(1.),#7)REPRESENTATION_ITEM('nominal value'))";
    let mut items = vec!["#101"; ITEMS];
    items[63] = "#102";
    items[64] = "#103";
    let base = format!(
        "#101={measure};
#102=DESCRIPTIVE_REPRESENTATION_ITEM('','statistical');
#103=DESCRIPTIVE_REPRESENTATION_ITEM('','square');
#104=COMPOUND_REPRESENTATION_ITEM('',LIST_REPRESENTATION_ITEM(({})));\n",
        items.join(",")
    );
    let read = |own: bool| {
        let sizes: String = (0..DIMENSIONS)
            .map(|k| {
                let (id, link, rep) = (1000 + k, 3000 + k, if own { 5000 + k } else { 5000 });
                let value = if own || k == 0 {
                    format!("#{rep}=SHAPE_DIMENSION_REPRESENTATION('',(#101,#104),$);\n")
                } else {
                    String::new()
                };
                format!(
                    "#{id}=DIMENSIONAL_SIZE(#20,'diameter');
#{link}=DIMENSIONAL_CHARACTERISTIC_REPRESENTATION(#{id},#{rep});\n{value}"
                )
            })
            .collect();
        inch_file("", "", &(base.clone() + &sizes))
    };
    for own in [true, false] {
        let got = read(own);
        assert_eq!(got.skipped, vec![]);
        let dimensions = &got.parts[0].pmi.dimensions;
        assert_eq!(dimensions.len(), DIMENSIONS + 1);
        for d in &dimensions[1..] {
            assert_eq!(d.modifiers, [DimensionModifier::Statistical]);
        }
        assert!(got.partial.iter().any(|p| p.lost == Loss::More));
    }
}

/// A part (#80) with the documents `list`, each a product and its edition, applied to its context
/// of dimensioning.
pub(super) fn documents(list: &[(&str, &str)]) -> String {
    let mut s = String::from(
        "#80=PRODUCT_DEFINITION('','',$,$);
#81=APPLICATION_CONTEXT('geometrical dimensioning and tolerancing representation');
#82=PRODUCT_DEFINITION_CONTEXT('',#81,'design');
#83=PRODUCT_DEFINITION_CONTEXT_ASSOCIATION(#80,#82,$);\n",
    );
    for (k, (product, edition)) in list.iter().enumerate() {
        let id = 100 + 10 * k;
        s.push_str(&format!(
            "#{id}=PRODUCT('{product}','',$,());
#{}=PRODUCT_DEFINITION_FORMATION('{edition}',$,#{id});
#{}=DOCUMENT('','',$,$);
#{}=DOCUMENT_PRODUCT_EQUIVALENCE('equivalence',$,#{},#{});
#{}=APPLIED_DOCUMENT_REFERENCE(#{},'',(#82));\n",
            id + 1,
            id + 2,
            id + 3,
            id + 2,
            id + 1,
            id + 4,
            id + 2
        ));
    }
    s
}

/// A standard RP 4.1 §4 does not name reads as its text; the writer has no agreed text for it, so
/// the part is written without one and the write says so. Beside
/// one the practice names it is a conflict and none is taken, and a standard of presentation is
/// none.
#[test]
fn another_standard_is_text_and_is_not_written() {
    let read = |list: &[(&str, &str)]| {
        let shape = "PRODUCT_DEFINITION_SHAPE('','',$)";
        let got = inch_file(
            shape,
            "PRODUCT_DEFINITION_SHAPE('','',#80)",
            &documents(list),
        );
        got.parts[0].pmi.standard.clone()
    };
    let new = ("ASME Y14.5", "ASME Y14.5-2018");
    let other = Standard::Other {
        product: new.0.into(),
        edition: Some(new.1.into()),
    };
    assert_eq!(read(&[new]), Some(other.clone()));
    assert_eq!(read(&[("ASME Y14.41", "ASME Y14.41-2003")]), None);
    // A text longer than is kept is no standard's cut short.
    assert_eq!(read(&[("ASME Y14.5", &"n".repeat(201))]), None);
    let old = ("ASME Y14.5", "ASME Y14.5-2009");
    assert_eq!(read(&[new, old]), None);

    let (bodies, side) = block_and_pin();
    let mut pmi = of(vec![size(Size::Diameter, vec![side.clone()], 10.0)]);
    let part = |pmi| Part {
        name: "Part",
        bodies: vec![Body::new("Block", &bodies[0]), Body::new("Pin", &bodies[1])],
        pmi,
        ..Part::default()
    };
    let opts = WriteOptions::default().without_validation();
    let written = |pmi| run(|cx| write(&[part(pmi)], 0, &opts, cx)).unwrap();
    let without = written(pmi.clone());
    assert_eq!(without.omitted, vec![]);
    pmi.standard = Some(other.clone());
    let planned = run(|cx| plan(&[part(pmi.clone())], 0, &opts, cx)).unwrap();
    let w = written(pmi);
    assert_eq!(w.omitted, vec![(0, Omitted::Standard(other))]);
    assert_eq!(planned.omitted, w.omitted);
    assert_eq!(w.into_parts().0.text, without.into_parts().0.text);
}

/// The dimensions of one NIST file, or of all.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
struct Tally {
    read: usize,
    angles: usize,
    no_value: usize,
    basic: usize,
    reference: usize,
    fits: usize,
    bounds: usize,
    ranges: usize,
    independent: usize,
    /// Formats of nominal values, of deviations and of limits written as values.
    formats: [usize; 3],
}

/// The 17 AP242 files of the NIST PMI corpus have what issue 424 counts in them. Its 334 number
/// formats and 9 qualifiers are the files' `VALUE_FORMAT_TYPE_QUALIFIER`s and
/// `TYPE_QUALIFIER`s, wherever they hang: the rest of the formats is of tolerances, and six of
/// the qualifiers are ctc_05's `designed`, which is not of Table 6. Without `SCX_CORPUS_CACHE`
/// (or the files) the test says so and passes.
#[test]
fn the_nist_dimensions_have_their_modifiers_formats_and_limits() {
    let Some(dir) = nist_dir() else { return };
    let mut files: Vec<std::path::PathBuf> = std::fs::read_dir(dir)
        .unwrap()
        .filter_map(|e| e.ok().map(|e| e.path()))
        .filter(|p| p.extension().is_some_and(|x| x == "stp"))
        .filter(|p| p.to_string_lossy().contains("ap242"))
        .collect();
    files.sort();
    assert_eq!(files.len(), 17);
    let mut all = Tally::default();
    let (mut modifiers, mut entities, mut designed) = (Vec::new(), [0; 2], 0);
    for file in &files {
        let name = file.file_name().unwrap().to_string_lossy()[5..11].to_owned();
        let bytes = std::fs::read(file).unwrap();
        let ex = parse(&String::from_utf8_lossy(&bytes)).unwrap().exchange;
        entities[0] += named(&ex, "VALUE_FORMAT_TYPE_QUALIFIER").len();
        entities[1] += named(&ex, "TYPE_QUALIFIER").len();
        let got = read_pmi(&ex);
        let designs = Loss::ValueQualifier("designed".into());
        designed += got.losses().filter(|(_, l)| **l == designs).count();
        let mut t = Tally::default();
        for d in got.parts.iter().flat_map(|p| &p.pmi.dimensions) {
            t.read += 1;
            t.no_value += usize::from(d.value.is_none());
            t.basic += usize::from(d.qualifier == Some(Qualifier::Theoretical));
            t.reference += usize::from(d.qualifier == Some(Qualifier::Auxiliary));
            if let Some(Limits::Fit { deviation, grade }) = &d.limits {
                assert_eq!((deviation.as_str(), grade.as_str()), ("G", "6"));
                t.fits += 1;
            }
            t.bounds += usize::from(d.bound.is_some());
            t.independent += usize::from(d.principle == Some(Principle::Independency));
            t.formats[0] += usize::from(d.formats.value.is_some());
            t.formats[1] += [d.formats.upper, d.formats.lower].iter().flatten().count();
            if let Some(r) = d.range {
                t.ranges += 1;
                let (lower, upper) = (r.lower.unwrap(), r.upper.unwrap());
                assert!(lower.value < upper.value);
                t.formats[2] += [lower.format, upper.format].iter().flatten().count();
            }
            for m in &d.modifiers {
                modifiers.push((name.clone(), m.clone()));
            }
            if let Measured::Pattern {
                size: Size::Angle(side),
                features,
            } = &d.measured
            {
                // #19921: 90° ±1° of 30 like features.
                assert_eq!((name.as_str(), *side), ("ctc_04", AngleSide::Equal));
                assert_eq!(features.len(), 30);
                // The file has the degree as 0.0174532925199 rad.
                assert!((d.value.unwrap().to_degrees() - 90.0).abs() < 1e-9);
                let (lower, upper) = d.extremes();
                assert!((lower.unwrap().to_degrees() - 89.0).abs() < 1e-9);
                assert!((upper.unwrap().to_degrees() - 91.0).abs() < 1e-9);
                t.angles += 1;
            }
        }
        match name.as_str() {
            "ctc_01" => assert_eq!((t.read, t.no_value), (12, 4)),
            "ctc_03" => assert_eq!((t.read, t.no_value), (10, 1)),
            "ctc_04" => assert_eq!((t.read, t.basic), (10, 2)),
            "ctc_05" => assert_eq!((t.read, t.basic), (6, 4)),
            _ => assert_eq!((t.no_value, t.basic), (0, 0), "{name}"),
        }
        all.read += t.read;
        all.angles += t.angles;
        all.no_value += t.no_value;
        all.basic += t.basic;
        all.reference += t.reference;
        all.fits += t.fits;
        all.bounds += t.bounds;
        all.ranges += t.ranges;
        all.independent += t.independent;
        for (a, b) in all.formats.iter_mut().zip(t.formats) {
            *a += b;
        }
    }
    // 262 before slice 14, the five without a value and the one angle of one feature.
    let want = Tally {
        read: 268,
        angles: 1,
        no_value: 5,
        basic: 6,
        reference: 9,
        fits: 6,
        bounds: 3,
        ranges: 35,
        independent: 4,
        formats: [198, 150, 66],
    };
    assert_eq!(all, want);
    assert_eq!((entities, designed), ([334, 9], 2));
    let want = [
        ("ctc_05", DimensionModifier::Statistical),
        ("ftc_06", DimensionModifier::ControlledRadius),
        ("ftc_07", DimensionModifier::Statistical),
        ("stc_06", DimensionModifier::ControlledRadius),
        ("stc_07", DimensionModifier::ContinuousFeature),
        ("stc_07", DimensionModifier::ContinuousFeature),
        ("stc_07", DimensionModifier::Statistical),
    ];
    let want: Vec<_> = want.map(|(f, m)| (f.to_owned(), m)).to_vec();
    assert_eq!(modifiers, want);
}
