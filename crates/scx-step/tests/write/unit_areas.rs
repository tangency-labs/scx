// Written for solidcorex (docs/research/100-step-pmi.md). Apache-2.0.
//! The two sizes of a unit area belong to the tolerance, even after an edit (#423).
//!
//! AP242 `geometric_tolerance_with_defined_area_unit`, WG12 N11521, lines 19116–19144
//! in https://github.com/usnistgov/UUID/blob/aedcd2202684429c3330e29e53d964cc54f1186e/ap242_schema/mim_lf.exp
//! (schema prefixes and inherited attribute paths abbreviated):
//! - WR1: NOT (EXISTS(second_unit_size) XOR (area_type IN [rectangular,cylindrical,spherical])).
//! - WR2: NOT (area_type = cylindrical) OR LENGTH in TYPEOF(unit_size) AND
//!   PLANE_ANGLE in TYPEOF(second_unit_size).
//! - WR3: NOT (area_type = rectangular) OR LENGTH in TYPEOF(unit_size) AND
//!   LENGTH in TYPEOF(second_unit_size).
//! - WR4: NOT (area_type = spherical) OR PLANE_ANGLE in TYPEOF(unit_size) AND
//!   PLANE_ANGLE in TYPEOF(second_unit_size).
//! - WR5: NOT (area_type = spherical) OR SIZEOF(QUERY(tz <* USEDIN(SELF,
//!   'TOLERANCE_ZONE.DEFINING_TOLERANCE') | 'ORIENTED_TOLERANCE_ZONE' IN TYPEOF(tz))) <> 0.
//!
//! LENGTH and PLANE_ANGLE stand for the corresponding `*_MEASURE_WITH_UNIT` types.

use super::super::losses::TEXT;
use super::*;
use scx_p21::units::{angle_rad, length_mm};

const ORIENTED: &str = "ORIENTED_TOLERANCE_ZONE('',$,#1,.F.,(#43),#44,#42,.PARALLEL.,$)";
const UNIT: &str = "GEOMETRIC_TOLERANCE_WITH_DEFINED_UNIT";
const AREA: &str = "GEOMETRIC_TOLERANCE_WITH_DEFINED_AREA_UNIT";
const MEASURES: &str = "
#60=(CONVERSION_BASED_UNIT('INCH',#61)LENGTH_UNIT()NAMED_UNIT(#62));
#61=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#5);
#62=DIMENSIONAL_EXPONENTS(1.,0.,0.,0.,0.,0.,0.);
#63=(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.));
#64=PLANE_ANGLE_MEASURE_WITH_UNIT(PLANE_ANGLE_MEASURE(0.017453292519943295),#63);
#65=(CONVERSION_BASED_UNIT('DEGREE',#64)NAMED_UNIT(*)PLANE_ANGLE_UNIT());
#70=(LENGTH_MEASURE_WITH_UNIT()MEASURE_WITH_UNIT(LENGTH_MEASURE(1.),#60));
#71=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(12.7),#5);
#72=PLANE_ANGLE_MEASURE_WITH_UNIT(PLANE_ANGLE_MEASURE(90.),#65);
#73=PLANE_ANGLE_MEASURE_WITH_UNIT(PLANE_ANGLE_MEASURE(30.),#65);
#74=(MEASURE_WITH_UNIT(PLANE_ANGLE_MEASURE(60.),#65)PLANE_ANGLE_MEASURE_WITH_UNIT());
#75=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(90.),#5);
#76=LENGTH_MEASURE_WITH_UNIT(PLANE_ANGLE_MEASURE(90.),#65);
#77=PLANE_ANGLE_MEASURE_WITH_UNIT(LENGTH_MEASURE(90.),#5);
#78=PLANE_ANGLE_MEASURE_WITH_UNIT(PLANE_ANGLE_MEASURE(90.),#5);
#79=PLANE_ANGLE_MEASURE_WITH_UNIT(PLANE_ANGLE_MEASURE(0.),#65);
#81=MEASURE_WITH_UNIT(LENGTH_MEASURE(25.),#5);
#82=MEASURE_REPRESENTATION_ITEM('side',LENGTH_MEASURE(12.),#5);
#83=MEASURE_WITH_UNIT(LENGTH_MEASURE(25.),#63);
#84=(MEASURE_REPRESENTATION_ITEM()MEASURE_WITH_UNIT(LENGTH_MEASURE(25.),#5)REPRESENTATION_ITEM('side'));
#85=MEASURE_WITH_UNIT(PLANE_ANGLE_MEASURE(90.),#65);
#86=RATIO_MEASURE_WITH_UNIT(LENGTH_MEASURE(25.),#5);";

/// The position #43 and the unrelated flatness #46 from the reader tests.
/// An empty `b` omits the second parameter entirely.
fn input(area: &str, a: &str, b: &str, zone: &str) -> Read {
    let comma = if b.is_empty() { "" } else { "," };
    let extra = format!("{AREA}(.{area}.{comma}{b}){UNIT}({a})");
    let text = TEXT
        .replace("LENGTH_MEASURE(0.1)", "LENGTH_MEASURE(0.05)")
        .replace(
            "POSITION_TOLERANCE()",
            &format!("{extra}POSITION_TOLERANCE()"),
        )
        .replace(PLAIN_ZONE, zone)
        .replace("#40=", &format!("{MEASURES}\n#40="));
    read_pmi(&parse(&text).unwrap().exchange)
}

fn measure(ex: &Exchange, p: &Param, angle: bool, expected: f64) {
    let e = get(ex, rid(p));
    let kind = if angle { "PLANE_ANGLE" } else { "LENGTH" };
    assert_eq!(e.name(), format!("{kind}_MEASURE_WITH_UNIT"));
    let [Param::Typed { name, value }, unit] = e.params() else {
        panic!("{e:?}");
    };
    assert_eq!(name, &format!("{kind}_MEASURE"));
    assert!((value.as_f64().unwrap() - expected).abs() < 1e-12);
    let factor = if angle { angle_rad } else { length_mm };
    assert_eq!(factor(ex, rid(unit)), Some(1.0));
}

#[test]
fn edit_only_the_magnitude_and_check_the_written_measures_and_zone_before_reading() {
    for (kind, a, b, first, second) in [
        ("RECTANGULAR", "#70", "#71", 25.4, 12.7),
        ("CYLINDRICAL", "#70", "#72", 25.4, PI / 2.0),
        ("SPHERICAL", "#73", "#74", PI / 6.0, PI / 3.0),
    ] {
        let spherical = kind == "SPHERICAL";
        let zone = if spherical { ORIENTED } else { PLAIN_ZONE };
        let got = input(kind, a, b, zone);
        assert!(got.skipped.is_empty(), "{kind}: {:?}", got.skipped);
        assert!(got.partial.is_empty(), "{kind}: {:?}", got.partial);
        let mut pmi = got.parts[0].pmi.clone();
        pmi.dimensions.clear();
        pmi.tolerances.truncate(1);
        let t = &mut pmi.tolerances[0];
        let unit = t.per_unit.unwrap();
        assert_eq!(unit.area(), Some(kind));
        let (x, y) = unit.sizes();
        assert!((x - first).abs() < 1e-12 && (y.unwrap() - second).abs() < 1e-12);
        assert_eq!(t.value_mm, 0.05);
        t.value_mm = 0.06;
        let (body, top) = plain();
        let bottom = on(0, Item::Face(plane(&body, 2, 0.)));
        let (pmi, left) = pmi.map(|item| match item {
            FileItem::Face(11) => Ok(vec![top.clone()]),
            FileItem::Face(13) => Ok(vec![bottom.clone()]),
            other => Err(other.clone()),
        });
        assert!(left.is_empty());
        let w = export(&[body], pmi.clone()).unwrap();
        assert!(w.omitted.is_empty());
        let want = on_file(&w, &pmi);
        let ex = parse(&w.into_parts().0.text).unwrap().exchange;
        let [(id, frame)] = named(&ex, "POSITION_TOLERANCE")[..] else {
            panic!("expected one position");
        };
        let second_size = frame.record(AREA).unwrap();
        assert_eq!(second_size[0].as_enum(), Some(kind));
        measure(
            &ex,
            &frame.record("GEOMETRIC_TOLERANCE").unwrap()[2],
            false,
            0.06,
        );
        measure(&ex, &frame.record(UNIT).unwrap()[0], spherical, first);
        measure(&ex, &second_size[1], kind != "RECTANGULAR", second);
        if spherical {
            let [(_, oriented)] = named(&ex, "ORIENTED_TOLERANCE_ZONE")[..] else {
                panic!("expected one oriented zone");
            };
            let params = oriented.params();
            assert_eq!(params[4].as_list().unwrap(), [Param::Ref(id)]);
            assert_eq!(get(&ex, rid(&params[6])).name(), "DATUM_SYSTEM");
            assert_eq!(params[7].as_enum(), Some("PARALLEL"));
            assert_eq!(params[8], Param::Unset);
        }
        let read = read_pmi(&ex);
        assert!(read.partial.is_empty() && read.skipped.is_empty());
        assert_eq!(read.parts[0].pmi, want);
        if spherical {
            let ids = &read.parts[0].ids;
            assert_eq!(ids.tolerances[0].datums, [ids.datums[0], ids.datums[0]]);
        }
    }
}

/// Nothing of #43 may survive as a tolerance of the whole feature. The flatness stays.
fn skipped(got: &Read, why: Skip, kind: &str) {
    let [s] = &got.skipped[..] else {
        panic!("{:?}", got.skipped);
    };
    assert_eq!((s.entity, &s.why), (43, &why));
    assert!(
        s.lost
            .iter()
            .any(|l| { matches!(l, Loss::UnitBasis { area: Some(a), .. } if a == kind) })
    );
    let part = &got.parts[0];
    assert_eq!(part.pmi.tolerances.len(), 1);
    assert_eq!(part.ids.tolerances[0].entity, 46);
    assert_eq!(part.pmi.tolerances[0].kind, ToleranceKind::Flatness);
}

fn kept(got: &Read, expected: PerUnit) {
    assert!(got.skipped.is_empty(), "{:?}", got.skipped);
    assert!(got.partial.is_empty(), "{:?}", got.partial);
    let part = &got.parts[0];
    assert_eq!(part.ids.tolerances[0].entity, 43);
    let t = &part.pmi.tolerances[0];
    assert_eq!(t.value_mm, 0.05);
    assert_eq!(t.per_unit, Some(expected));
    assert_eq!(part.ids.tolerances[1].entity, 46);
    assert_eq!(part.pmi.tolerances[1].kind, ToleranceKind::Flatness);
}

#[test]
fn plain_measures_keep_lengths_when_value_and_unit_agree() {
    for (a, mm) in [("#81", 25.), ("#82", 12.)] {
        kept(&input("CIRCULAR", a, "$", PLAIN_ZONE), PerUnit::Circle(mm));
        kept(&input("SQUARE", a, "$", PLAIN_ZONE), PerUnit::Square(mm));
    }
    kept(
        &input("RECTANGULAR", "#81", "#82", PLAIN_ZONE),
        PerUnit::Rectangle(25., 12.),
    );
    // An angle entity around a length, or a length value in radians.
    for a in ["#77", "#83"] {
        skipped(
            &input("CIRCULAR", a, "$", PLAIN_ZONE),
            Skip::UnitArea,
            "CIRCULAR",
        );
    }
}

/// Only a name that says something else than the value and its unit is a contradiction. An entity of
/// several records that names no kind has none, nor has a plain angle.
#[test]
fn a_measure_without_a_kind_of_its_own_is_what_its_value_and_unit_say() {
    kept(
        &input("CIRCULAR", "#84", "$", PLAIN_ZONE),
        PerUnit::Circle(25.),
    );
    let got = input("CYLINDRICAL", "#84", "#85", PLAIN_ZONE);
    assert!(got.skipped.is_empty(), "{:?}", got.skipped);
    let unit = got.parts[0].pmi.tolerances[0].per_unit.unwrap();
    let PerUnit::Cylindrical {
        length_mm,
        angle_rad,
    } = unit
    else {
        panic!("{unit:?}");
    };
    assert!(length_mm == 25. && (angle_rad - PI / 2.).abs() < 1e-12);
    // A length by its value and unit, in an entity that says it is a ratio.
    let got = input("CIRCULAR", "#86", "$", PLAIN_ZONE);
    skipped(&got, Skip::UnitArea, "CIRCULAR");
}

#[test]
fn only_a_circle_or_square_can_omit_the_second_size() {
    for b in ["$", "*", ""] {
        kept(
            &input("CIRCULAR", "#6", b, PLAIN_ZONE),
            PerUnit::Circle(25.),
        );
        kept(&input("SQUARE", "#6", b, PLAIN_ZONE), PerUnit::Square(25.));
        let got = input("RECTANGULAR", "#6", b, PLAIN_ZONE);
        skipped(&got, Skip::UnitArea, "RECTANGULAR");
        assert!(got.skipped[0].lost.contains(&Loss::UnitBasis {
            size_mm: Some(25.),
            area: Some("RECTANGULAR".to_owned()),
            second_mm: None,
        }));
    }
}

#[test]
fn broken_size_pairs_skip_the_tolerance_and_report_its_unit_basis() {
    for (area, a, b) in [
        ("CYLINDRICAL", "#70", "#75"), // WR2
        ("RECTANGULAR", "#70", "#72"), // WR3
        ("SPHERICAL", "#70", "#74"),   // WR4
        ("CYLINDRICAL", "#72", "#70"),
        ("SPHERICAL", "#73", "#71"),
        ("CYLINDRICAL", "#70", "$"), // WR1
        ("SPHERICAL", "#73", "$"),
        ("CYLINDRICAL", "$", "#72"),
        ("CYLINDRICAL", "#70", "#76"), // wrong outer entity
        ("CYLINDRICAL", "#70", "#77"), // wrong value type
        ("CYLINDRICAL", "#70", "#78"), // angle in millimetres
        ("SPHERICAL", "#79", "#74"),   // defined unit WR1
    ] {
        skipped(&input(area, a, b, ORIENTED), Skip::UnitArea, area);
    }
    // A second size on a circle is a contradiction. Report both lengths.
    let got = input("CIRCULAR", "#6", "#7", PLAIN_ZONE);
    skipped(&got, Skip::UnitArea, "CIRCULAR");
    assert!(got.skipped[0].lost.contains(&Loss::UnitBasis {
        size_mm: Some(25.),
        area: Some("CIRCULAR".to_owned()),
        second_mm: Some(12.),
    }));
}

#[test]
fn only_an_oriented_zone_on_the_spherical_requirement_satisfies_wr5() {
    let read = |zone: &str| input("SPHERICAL", "#73", "#74", zone);
    for zone in [
        PLAIN_ZONE.to_owned(),
        ORIENTED.replace("(#43)", "(#46)"),
        ORIENTED.replace("#42", "$"),
        "DIRECTED_TOLERANCE_ZONE('',$,#1,.F.,(#43),#44,#42,.PARALLEL.)".to_owned(),
    ] {
        skipped(&read(&zone), Skip::SphericalZone, "SPHERICAL");
    }
    let got = read(&format!("{ORIENTED};\n#80={PLAIN_ZONE}"));
    assert!(got.skipped.is_empty());
    let t = &got.parts[0].pmi.tolerances[0];
    assert_eq!(
        t.zone_with_datum.as_ref().unwrap().direction,
        ZoneDirection::OrientedParallel
    );
}

/// The line of an affected plane belongs to the zone that is read, also where a plain zone of the
/// same tolerance follows it: the import does not call the line unused.
#[test]
fn a_line_of_the_oriented_zone_is_read_whatever_zone_follows() {
    let (b, top) = plain();
    let area = Tolerance {
        per_unit: Some(PerUnit::Spherical {
            first_rad: 1.,
            second_rad: 2.,
        }),
        affected_planes: vec![AffectedPlane::Line {
            from: [0., 0., 10.],
            to: [40., 0., 10.],
        }],
        ..directed(ZoneDirection::OrientedParallel)
    };
    let pmi = Pmi {
        datums: vec![Datum {
            letters: "A".into(),
            items: vec![top],
        }],
        ..pmi_of(vec![area])
    };
    let file = export(&[b], pmi).unwrap().into_parts().0;
    let (tolerance, _) = named(&file.exchange, "POSITION_TOLERANCE")[0];
    let (_, zone) = named(&file.exchange, "ORIENTED_TOLERANCE_ZONE")[0];
    let [shape, form] = [2, 5].map(|i| rid(&zone.params()[i]));
    // In a representation that is neither construction geometry nor tied to the part, only the zone
    // has a use for the line.
    let tie = "=CONSTRUCTIVE_GEOMETRY_REPRESENTATION_RELATIONSHIP(";
    let old = "=CONSTRUCTIVE_GEOMETRY_REPRESENTATION(";
    for one in [tie, old] {
        assert_eq!(file.text.matches(one).count(), 1, "{one}");
    }
    let lines = file.text.split_inclusive('\n');
    let one: String = lines.filter(|l| !l.contains(tie)).collect();
    let one = one.replace(old, "=SHAPE_REPRESENTATION(");
    let (data, end) = one.rsplit_once("ENDSEC;").unwrap();
    let more =
        format!("#900000=TOLERANCE_ZONE('',$,#{shape},.F.,(#{tolerance}),#{form});\nENDSEC;{end}");
    for text in [one.clone(), format!("{data}{more}")] {
        let ex = parse(&text).unwrap().exchange;
        let read = read_pmi(&ex);
        let planes = &read.parts[0].pmi.tolerances[0].affected_planes;
        assert!(matches!(planes[..], [AffectedPlane::Line { .. }]));
        let imp = run(|cx| import(&ex, &ReadOptions::default(), cx)).unwrap();
        let warnings = &imp.read.report.warnings;
        let unused = |w: &ImportWarning| matches!(w, ImportWarning::Unused { .. });
        assert!(!warnings.iter().any(unused), "{warnings:?}");
    }
}

#[test]
fn a_spherical_area_requires_orientation_on_export_and_sizes_are_positive() {
    let sphere = PerUnit::Spherical {
        first_rad: 1.,
        second_rad: 2.,
    };
    for mut t in [position(), directed(ZoneDirection::DirectedParallel)] {
        t.per_unit = Some(sphere);
        assert_eq!(
            refused(t),
            PmiCause::Contradiction(Contradiction::SphericalZone)
        );
    }
    for angle_rad in [0., -1., f64::NAN, f64::INFINITY] {
        let t = Tolerance {
            per_unit: Some(PerUnit::Cylindrical {
                length_mm: 10.,
                angle_rad,
            }),
            ..position()
        };
        assert_eq!(
            refused(t),
            PmiCause::Contradiction(Contradiction::PerUnitSize)
        );
    }
}

#[test]
fn either_curved_area_needs_edition_two_and_is_never_stripped_from_the_frame() {
    use Ap242Edition::{First, Fourth, Second, Third};
    let (b, top) = plain();
    let cylinder = Tolerance {
        per_unit: Some(PerUnit::Cylindrical {
            length_mm: 10.,
            angle_rad: 1.,
        }),
        ..position()
    };
    let sphere = Tolerance {
        per_unit: Some(PerUnit::Spherical {
            first_rad: 1.,
            second_rad: 2.,
        }),
        ..directed(ZoneDirection::OrientedParallel)
    };
    assert_eq!(edition(&back(vec![cylinder.clone()])), Second);
    assert_eq!(edition(&back(vec![sphere.clone()])), Second);
    let pmi = Pmi {
        datums: vec![Datum {
            letters: "A".into(),
            items: vec![top],
        }],
        ..pmi_of(vec![cylinder, sphere])
    };
    let bodies = &[b];
    let opts = WriteOptions::default().in_edition(First);
    let strict = opts.clone().refusing_unwritable();
    assert!(matches!(
        export_by(bodies, pmi.clone(), strict),
        Err(WriteError::Pmi {
            cause: PmiCause::Edition { first: Second },
            ..
        })
    ));
    let w = export_by(bodies, pmi.clone(), opts).unwrap();
    let omitted = [0, 1].map(|i| {
        (
            0,
            Omitted::Pmi {
                record: Record::Tolerance(i),
                cause: PmiCause::Edition { first: Second },
            },
        )
    });
    assert_eq!(w.omitted, omitted);
    let ex = w.into_parts().0.exchange;
    assert_eq!(edition(&ex), First);
    for name in ["POSITION_TOLERANCE", AREA, UNIT] {
        assert!(named(&ex, name).is_empty());
    }
    for wanted in [Second, Third, Fourth] {
        let opts = WriteOptions::default().in_edition(wanted);
        let w = export_by(bodies, pmi.clone(), opts).unwrap();
        assert!(w.omitted.is_empty());
        let ex = w.into_parts().0.exchange;
        assert_eq!(edition(&ex), wanted);
        assert_eq!(named(&ex, AREA).len(), 2);
        assert_eq!(read_pmi(&ex).parts[0].pmi.tolerances.len(), 2);
    }
}
