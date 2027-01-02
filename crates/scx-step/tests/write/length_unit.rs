// Written for solidcorex. Apache-2.0.
//! Files in centimetres, metres, inches and feet (`WriteOptions::length_unit`, #4470).

use scx_brep::op::Proofs;
use scx_step::pmi::{
    Allowed, Applies, Cell, Dimension, Format, Formats, General, Limit, Limits, Pmi, Range, Size,
    read as read_pmi,
};
use scx_step::write::{FileNames, LengthUnit, PmiCause, Scan, write_files};

use super::pmi::dimensions::{block_and_pin, inches, of as dimensioned, size};
use super::pmi::drawn;
use super::same_file::differences;
use super::unit_lengths::{lines, powers};
use super::*;

/// One unit in millimetres, its symbol and how its `LENGTH_UNIT` is written but for the numbers
/// of what it refers to: by hand, and not from the type.
const UNITS: [(LengthUnit, f64, &str, &str); 5] = [
    (
        LengthUnit::Millimetre,
        1.0,
        "mm",
        "SI_UNIT(.MILLI.,.METRE.)",
    ),
    (
        LengthUnit::Centimetre,
        10.0,
        "cm",
        "SI_UNIT(.CENTI.,.METRE.)",
    ),
    (LengthUnit::Metre, 1000.0, "m", "SI_UNIT($,.METRE.)"),
    (
        LengthUnit::Inch,
        25.4,
        "in",
        "CONVERSION_BASED_UNIT('INCH',",
    ),
    (
        LengthUnit::Foot,
        304.8,
        "ft",
        "CONVERSION_BASED_UNIT('FOOT',",
    ),
];

fn in_mode<R>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let (doc, stop) = (Document::default(), Stop::new());
    let mut settings = Settings::new();
    settings.proofs = proofs;
    let mut scratch = Scratch::default();
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The bodies, each as `name` with its volume in closed form, as one part in `unit`.
fn text(bodies: &[(&str, Brep, f64)], unit: LengthUnit) -> String {
    let bodies: Vec<Body<'_>> = bodies.iter().map(|(n, b, _)| Body::new(n, b)).collect();
    let opts = WriteOptions::default().in_unit(unit);
    let w = run(|cx| write_bodies("part", &bodies, &opts, cx)).unwrap();
    assert_eq!(w.omitted, []);
    // What is said of the write stays in millimetres.
    assert_eq!(w.uncertainty, 1e-5);
    w.into_parts().0.text
}

/// A cube of 10 mm, as the issue gives it: the unit, the side and the uncertainty by hand.
#[test]
fn a_cube_of_ten_millimetres_in_each_unit() {
    let cube = [("cube", block([0.0; 3], [10.0; 3]), 1000.0)];
    let sides = [10.0, 1.0, 0.01, 0.393_700_787, 0.032_808_399];
    for ((unit, size, symbol, record), side) in UNITS.into_iter().zip(sides) {
        assert_eq!((unit.mm(), unit.symbol()), (size, symbol));
        assert_eq!(LengthUnit::from_symbol(symbol), Some(unit));
        let text = text(&cube, unit);
        assert!(text.contains(record), "{text}");
        let (ex, imp) = read_back(&text);
        let of = |kind: &str| -> Vec<Instance> {
            let all = ex.instances().filter(|(_, e)| e.has(kind));
            all.map(|(_, e)| e.clone()).collect()
        };
        let context = &of("GLOBAL_UNIT_ASSIGNED_CONTEXT")[0];
        let units = context.record("GLOBAL_UNIT_ASSIGNED_CONTEXT").unwrap()[0].clone();
        let length = rid(&units.as_list().unwrap()[0]);
        assert!(get(&ex, length).has("LENGTH_UNIT"));
        if let Some(of) = get(&ex, length).record("CONVERSION_BASED_UNIT") {
            // The size is a simple instance over the millimetre, as every reader takes it.
            let factor = get(&ex, rid(&of[1]));
            assert_eq!(factor.name(), "LENGTH_MEASURE_WITH_UNIT");
            let p = factor.params();
            assert_eq!(p[0], Param::typed("LENGTH_MEASURE", Param::Real(size)));
            let milli = vec![Param::Enum("MILLI".into()), Param::Enum("METRE".into())];
            assert_eq!(get(&ex, rid(&p[1])).record("SI_UNIT"), Some(&milli[..]));
            let powers = get(&ex, rid(&get(&ex, length).record("NAMED_UNIT").unwrap()[0]));
            let one = [1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0].map(Param::Real);
            assert_eq!(powers.params(), one);
        }
        let corner = of("CARTESIAN_POINT")
            .iter()
            .map(|p| reals(&p.params()[1])[0])
            .fold(0.0, f64::max);
        assert!((corner - side).abs() < 6e-10, "{symbol}: {corner}");
        let [stated] = &of("UNCERTAINTY_MEASURE_WITH_UNIT")[..] else {
            panic!("{text}");
        };
        let Param::Typed { value, .. } = &stated.params()[0] else {
            panic!("{stated:?}");
        };
        close(value.as_f64().unwrap() * size / 1e-5, 1.0, 1e-14);
        let Uncertainty::Stated(read) = imp.read.bodies[0].context.uncertainty else {
            panic!("{:?}", imp.read.bodies[0].context);
        };
        close(read / 1e-5, 1.0, 1e-14);
        let (volume, area, _) = measure(&imp.built[0].body);
        close(volume, 1000.0, 1e-12);
        close(area, 600.0, 1e-12);
    }
}

/// A plane, a cylinder, a cone, a ball, a ring and a wall swept along a spline, and each again as
/// splines: read from each unit they have their volumes in closed form, as many faces, and nothing
/// for the full check to find, proved and sampled.
#[test]
fn every_kind_of_face_reads_back_from_each_unit() {
    let at = frame([7.0, -3.0, 2.0], [0.6, 0.0, 0.8], [0.8, 0.0, -0.6]);
    let slab = block([-20.0, -20.0, 0.0], [40.0, 40.0, 10.0]);
    let bar = run(|cx| scx_make::cylinder(&super::at([0.0, 0.0, -5.0]), mm(6.0), mm(20.0), cx));
    let drilled = run(|cx| boolean(&slab, &bar.unwrap().body, BooleanOp::Subtract, cx));
    let cone = run(|cx| scx_make::cone(&at, [mm(10.0), mm(4.0)], mm(15.0), cx));
    let ball = run(|cx| scx_make::sphere(&at, mm(12.5), cx));
    let ring = run(|cx| scx_make::torus(&at, mm(20.0), mm(5.0), cx));
    // Under the parabola with its poles at 0, 8 and 0, from 0 to 30: the back is at 20, and its
    // mean height is a third of the sum of the poles.
    let knots = [0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
    let net = [[0.0, 0.0], [15.0, 8.0], [30.0, 0.0]];
    let wall = scx_testkit::bodies::spline_block((2, &knots), &net, 20.0, [0.0, 10.0], &doc());
    let wall = wall.unwrap().draft.finish(&doc()).unwrap().0;
    let mut bodies = vec![
        ("drilled", drilled.unwrap().body, 16_000.0 - 360.0 * PI),
        ("cone", cone.unwrap().body, PI * 5.0 * (100.0 + 40.0 + 16.0)),
        ("ball", ball.unwrap().body, 4.0 / 3.0 * PI * 1953.125),
        ("ring", ring.unwrap().body, 2.0 * PI * PI * 500.0),
        ("wall", wall, 300.0 * (20.0 - 8.0 / 3.0)),
    ];
    let twins: Vec<_> = bodies
        .iter()
        .map(|(name, body, volume)| {
            let twin = scx_bodyq::nurbs_twin(body, &[]).unwrap();
            (*name, twin.body, *volume)
        })
        .collect();
    bodies.extend(twins);
    for (unit, ..) in UNITS {
        let ex = parse(&text(&bodies, unit)).unwrap().exchange;
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let imp = in_mode(proofs, |cx| import(&ex, &ReadOptions::default(), cx)).unwrap();
            assert_eq!(imp.read.report.warnings, [], "{unit:?}");
            assert!(imp.unbuilt.is_empty(), "{unit:?}: {:?}", imp.unbuilt);
            assert_eq!(imp.built.len(), bodies.len());
            for (built, (name, body, volume)) in imp.built.iter().zip(&bodies) {
                let what = format!("{name} {unit:?} {proofs:?}");
                assert_eq!(built.name, *name);
                let (v, a, _) = measure(&built.body);
                assert!((v - volume).abs() < 1e-9 * volume, "{what}: {v} {volume}");
                let area = measure(body).1;
                assert!((a - area).abs() < 1e-9 * area, "{what}: {a} {area}");
                assert_eq!(built.body.faces().count(), body.faces().count(), "{what}");
                let full =
                    |b| in_mode(proofs, |cx| scx_check::check(b, cx, scx_check::Scope::Full));
                let found = full(&built.body).unwrap();
                assert!(found.list.is_empty(), "{what}: {found:?}");
                let own = full(body).unwrap().undecided.len();
                assert!(found.undecided.len() <= own, "{what}: {found:?}");
            }
        }
    }
}

/// An assembly with placed parts, PMI of every kind, attributes, materials and validation
/// properties: read from each unit and written again in millimetres it is the file in millimetres,
/// and the option not given is the millimetre, byte for byte.
#[test]
fn an_assembly_with_every_record_says_the_same_in_each_unit() {
    let parts = everything::machine();
    let millimetres = everything::write_all(&parts);
    let first = parse(&millimetres).unwrap().exchange;
    for (unit, size, ..) in UNITS {
        let text = everything::write_in(&parts, Default::default(), unit);
        let ex = parse(&text).unwrap().exchange;
        if unit == LengthUnit::Millimetre {
            assert_eq!(text, millimetres);
        }
        let (back, _) = everything::read_all(&text);
        let again = parse(&everything::write_all(&back)).unwrap().exchange;
        assert_eq!(
            differences(&first, &again),
            Vec::<String>::new(),
            "{unit:?}"
        );
        // The figures a reader checks what it has built against.
        let stated = |ex: &Exchange| -> Vec<(&str, Vec<f64>)> {
            let all = validation::read(ex).into_iter().map(|s| s.quantity);
            all.map(|q| match q {
                Quantity::Volume(x) | Quantity::Area(x) | Quantity::WettedArea(x) => {
                    (q.name(), vec![x])
                }
                Quantity::SheetArea(x) => (q.name(), vec![x]),
                Quantity::Centre(c) | Quantity::SheetCentre(c) => (q.name(), c.to_vec()),
            })
            .collect()
        };
        let (a, b) = (stated(&first), stated(&ex));
        assert!(!a.is_empty() && a.len() == b.len());
        for ((name, a), (other, b)) in a.iter().zip(&b) {
            assert_eq!(name, other);
            for (a, b) in a.iter().zip(b) {
                close(*b, *a, 1e-12);
            }
        }
        // Every number of the file followed the unit, or is none of a length.
        let found = powers(&first, &ex, size);
        if unit == LengthUnit::Inch {
            assert_eq!(
                lines(&found),
                [
                    "CARTESIAN_POINT 1: 1",
                    "CIRCLE 2: 1",
                    "COLOUR_RGB 1: 0",
                    "COLOUR_RGB 2: 0",
                    "CYLINDRICAL_SURFACE 2: 1",
                    "DIRECTION 1: 0",
                    "INTEGER_REPRESENTATION_ITEM 1: 0",
                    "LENGTH_MEASURE_WITH_UNIT 0 LENGTH_MEASURE: 1",
                    "MEASURE_REPRESENTATION_ITEM 1 AREA_MEASURE: 2",
                    "MEASURE_REPRESENTATION_ITEM 1 LENGTH_MEASURE: 1",
                    "MEASURE_REPRESENTATION_ITEM 1 POSITIVE_RATIO_MEASURE: 0",
                    "MEASURE_REPRESENTATION_ITEM 1 VOLUME_MEASURE: 3",
                    "MEASURE_WITH_UNIT 0 LENGTH_MEASURE: 1",
                    "MEASURE_WITH_UNIT 0 PLANE_ANGLE_MEASURE: 0",
                    "SURFACE_STYLE_TRANSPARENT 0: 0",
                    "UNCERTAINTY_MEASURE_WITH_UNIT 0 LENGTH_MEASURE: 1",
                    "VECTOR 2: 1",
                ]
            );
        }
    }
}

/// An assembly split over several files has each of them in the unit: a block 25.4 wide placed
/// 50.8 along `x` has an inch of width in its own file and two inches of way in the other.
#[test]
fn every_file_of_a_split_assembly_is_in_the_unit() {
    let b = block([0.0; 3], [25.4; 3]);
    let parts = [
        Part {
            name: "assembly",
            children: vec![Child::new(1, at([50.8, 0.0, 0.0]))],
            ..Part::default()
        },
        Part {
            name: "block",
            bodies: vec![Body::new("block", &b)],
            ..Part::default()
        },
    ];
    let names = FileNames::of_parts("assembly.stp", &parts);
    // The validation figures of a placement are of points of their own.
    let opts = WriteOptions::default()
        .in_unit(LengthUnit::Inch)
        .without_validation();
    let files = run(|cx| write_files(&parts, 0, &names, &opts, cx)).unwrap();
    let whole = files.structure.into_parts().0.text;
    let own = files
        .parts
        .into_iter()
        .map(|f| f.written.into_parts().0.text);
    for (text, far) in core::iter::once((whole, 2.0)).chain(own.map(|t| (t, 1.0))) {
        let ex = parse(&text).unwrap().exchange;
        let corners = ex.instances().filter(|(_, e)| e.has("CARTESIAN_POINT"));
        let most = corners
            .map(|(_, p)| reals(&p.params()[1])[0])
            .fold(0.0, f64::max);
        close(most, far, 1e-14);
        assert!(text.contains("CONVERSION_BASED_UNIT('INCH',"));
    }
}

/// Drawn PMI, a mesh and a scan: their numbers follow too, and the readers give the same pieces.
#[test]
fn drawings_meshes_and_scans_follow_the_unit() {
    let (body, pmi, drawn) = drawn::everything();
    let part = || Part {
        name: "Plate",
        bodies: vec![Body::new("Plate", &body)],
        pmi: pmi.clone(),
        ..Part::default()
    };
    let mut scan = Scan::new("skin", 0, scans::points());
    scan.scanner = Some(scans::scanner());
    let opts = WriteOptions::default()
        .drawing(drawn.clone())
        .with_meshes(vec![mesh::mesh_of(&body, 0.1, 0)])
        .with_scans([scan], 3);
    let file = |unit| {
        let opts = opts.clone().in_unit(unit);
        let w = run(|cx| write(&[part()], 0, &opts, cx)).unwrap();
        assert_eq!(w.omitted, []);
        parse(&w.into_parts().0.text).unwrap().exchange
    };
    let first = file(LengthUnit::Millimetre);
    for (unit, size, ..) in UNITS {
        let ex = file(unit);
        let found = powers(&first, &ex, size);
        if unit == LengthUnit::Inch {
            assert_eq!(
                lines(&found),
                [
                    "ANNOTATION_PLACEHOLDER_OCCURRENCE_WITH_LEADER_LINE 4: 1",
                    "APLL_POINT 1: 1",
                    "APLL_POINT_WITH_SURFACE 1: 1",
                    "CARTESIAN_POINT 1: 1",
                    "CIRCLE 2: 1",
                    "COLOUR_RGB 1: 0",
                    "COLOUR_RGB 2: 0",
                    "COLOUR_RGB 3: 0",
                    "COORDINATES_LIST 2: 1",
                    "CURVE_STYLE 2 POSITIVE_LENGTH_MEASURE: 1",
                    "CYLINDRICAL_SURFACE 2: 1",
                    "DIRECTION 1: 0",
                    "INTEGER_REPRESENTATION_ITEM 1: 0",
                    "LENGTH_MEASURE_WITH_UNIT 0 LENGTH_MEASURE: 1",
                    "MEASURE_REPRESENTATION_ITEM 1 AREA_MEASURE: 2",
                    "MEASURE_REPRESENTATION_ITEM 1 VOLUME_MEASURE: 3",
                    "MEASURE_WITH_UNIT 0 LENGTH_MEASURE: 1",
                    "PLANAR_BOX 1: 1",
                    "PLANAR_BOX 2: 1",
                    "POINT_CLOUD_DATASET 1: 1",
                    "REAL_REPRESENTATION_ITEM 1: 0",
                    "SCANNER_BASIC_PROPERTIES 3: 1",
                    "TRIANGULATED_FACE 3: 0",
                    "TRIMMED_CURVE 2 PARAMETER_VALUE: 0",
                    "TRIMMED_CURVE 3 PARAMETER_VALUE: 0",
                    "UNCERTAINTY_MEASURE_WITH_UNIT 0 LENGTH_MEASURE: 1",
                    "VECTOR 2: 1",
                    "VIEW_VOLUME 2: 1",
                ]
            );
        }
        let imp = run(|cx| import(&ex, &ReadOptions::default(), cx)).unwrap();
        close(measure(&imp.built[0].body).0, measure(&body).0, 1e-9);
        let far = |points: &mut dyn Iterator<Item = Point3>| points.fold(0.0, |m, p| p.x.max(m));
        let read = imp.meshes.iter().map(|m| m.mesh.as_ref().unwrap());
        let mut read: Vec<f64> = read
            .map(|m| far(&mut m.positions.iter().copied()))
            .collect();
        let mut own = vec![
            far(&mut scans::points().into_iter()),
            far(&mut body.vertices().map(|v| v.point())),
        ];
        read.sort_by(f64::total_cmp);
        own.sort_by(f64::total_cmp);
        assert_eq!(read.len(), own.len());
        read.iter()
            .zip(&own)
            .for_each(|(a, b)| close(*a, *b, 1e-12));
        let (read, views) = drawn::back(&ex);
        let (_, want) = drawn::back(&first);
        assert_eq!(read.callouts.len(), drawn.callouts.len());
        assert_eq!(views.views.len(), want.views.len());
        for (got, want) in views.views.iter().zip(&want.views) {
            close(got.at.distance, want.at.distance, 1e-12);
            close(got.at.window.size[0], want.at.window.size[0], 1e-12);
        }
    }
}

/// A dimension without a number format is in the file's unit. One with a format stays in the unit
/// it is shown in: two decimals of a millimetre are no two decimals of an inch. Both read back as
/// they were, in every unit.
#[test]
fn a_dimension_shown_in_decimals_keeps_its_unit() {
    let (bodies, side) = block_and_pin();
    let decimals = Formats {
        value: Some(Format::new(2, 2)),
        ..Formats::default()
    };
    let pmi = dimensioned(vec![
        size(Size::Diameter, vec![side.clone()], 12.7),
        Dimension {
            formats: decimals,
            limits: Some(Limits::Deviations {
                upper: 0.0254,
                lower: -0.0127,
            }),
            ..size(Size::Radius, vec![side.clone()], 12.7)
        },
        Dimension {
            formats: Formats {
                value: Some(inches(1, 3)),
                ..Formats::default()
            },
            ..size(Size::Diameter, vec![side], 12.7)
        },
    ]);
    for (unit, ..) in UNITS {
        let bodies: Vec<Body<'_>> = bodies.iter().map(|b| Body::new("b", b)).collect();
        let part = Part {
            bodies,
            pmi: pmi.clone(),
            ..Part::default()
        };
        let opts = WriteOptions::default().in_unit(unit);
        let w = run(|cx| write(&[part], 0, &opts, cx)).unwrap();
        assert_eq!(w.omitted, []);
        let (ex, _) = read_back(&w.into_parts().0.text);
        let values: Vec<f64> = ex
            .instances()
            .filter(|(_, e)| {
                let name = e.record("REPRESENTATION_ITEM").and_then(|p| p[0].as_str());
                name == Some("nominal value")
            })
            .map(|(_, e)| match &e.record("MEASURE_WITH_UNIT").unwrap()[0] {
                Param::Typed { value, .. } => value.as_f64().unwrap(),
                p => panic!("{p:?}"),
            })
            .collect();
        let first = match unit {
            LengthUnit::Millimetre => 12.7,
            LengthUnit::Centimetre => 1.27,
            LengthUnit::Metre => 0.0127,
            LengthUnit::Inch => 0.5,
            LengthUnit::Foot => 0.5 / 12.0,
        };
        close(values[0] / first, 1.0, 1e-14);
        assert_eq!(values[1..], [12.7, 0.5]);
        let got = read_pmi(&ex);
        assert_eq!((&got.skipped, &got.partial), (&vec![], &vec![]));
        let got = &got.parts[0].pmi.dimensions;
        for (got, given) in got.iter().zip(&pmi.dimensions) {
            close(got.value.unwrap(), 12.7, 1e-14);
            assert_eq!(got.formats, given.formats, "{unit:?}");
        }
        let Some(Limits::Deviations { upper, lower }) = got[1].limits else {
            panic!("{:?}", got[1].limits);
        };
        close(upper / 0.0254, 1.0, 1e-14);
        close(lower / -0.0127, 1.0, 1e-14);
    }
}

/// Two limits one last place apart are one number in feet: the dimension is not written so, and
/// named. In millimetres it is.
#[test]
fn limits_that_would_become_one_are_named() {
    let (bodies, side) = block_and_pin();
    let low = 10.0_f64;
    let limit = |value| Limit {
        value,
        format: None,
    };
    let written = |upper: f64, unit| {
        let d = Dimension {
            range: Some(Range {
                lower: Some(limit(low)),
                upper: Some(limit(upper)),
            }),
            ..size(Size::Diameter, vec![side.clone()], 10.0)
        };
        let part = Part {
            bodies: bodies.iter().map(|b| Body::new("b", b)).collect(),
            pmi: dimensioned(vec![d]),
            ..Part::default()
        };
        let opts = WriteOptions::default().in_unit(unit);
        run(|cx| write(&[part], 0, &opts, cx)).unwrap().omitted
    };
    assert_eq!(written(low.next_up(), LengthUnit::Millimetre), []);
    assert_eq!(written(10.1, LengthUnit::Foot), []);
    let lost = |unit: LengthUnit| {
        // 12 figures first, as what a design in the unit had: one last place is not among them.
        let omitted = written(low.next_up(), unit);
        omitted.iter().any(|(_, o)| {
            matches!(
                o,
                Omitted::Pmi {
                    cause: PmiCause::ValueInUnit { .. },
                    ..
                }
            )
        })
    };
    let read_as_one = |size: f64| low / size * size >= low.next_up() / size * size;
    assert_eq!(lost(LengthUnit::Foot), read_as_one(304.8));
    assert_eq!(lost(LengthUnit::Inch), read_as_one(25.4));
}

/// A whole part's general tolerance: its sizes and limits follow, its angles and counts do not.
#[test]
fn general_tolerances_follow_the_unit() {
    let (bodies, _) = block_and_pin();
    let pmi = Pmi {
        general: vec![General {
            cells: vec![Cell {
                class: "m".into(),
                of: Applies::Sizes {
                    from: 6.0,
                    to: 30.0,
                },
                limits: Some(Allowed::Length {
                    lower: -0.2,
                    upper: 0.2,
                }),
                text: String::new(),
            }],
            ..General::new("ISO 2768-1", "m")
        }],
        ..Pmi::default()
    };
    for (unit, ..) in UNITS {
        let part = Part {
            bodies: bodies.iter().map(|b| Body::new("b", b)).collect(),
            pmi: pmi.clone(),
            ..Part::default()
        };
        let opts = WriteOptions::default().in_unit(unit);
        let w = run(|cx| write(&[part], 0, &opts, cx)).unwrap();
        let (ex, _) = read_back(&w.into_parts().0.text);
        let cell = &read_pmi(&ex).parts[0].pmi.general[0].cells[0];
        let Applies::Sizes { from, to } = cell.of else {
            panic!("{cell:?}");
        };
        let Some(Allowed::Length { lower, upper }) = cell.limits else {
            panic!("{cell:?}");
        };
        for (got, want) in [(from, 6.0), (to, 30.0), (lower, -0.2), (upper, 0.2)] {
            close(got / want, 1.0, 1e-14);
        }
        assert_eq!(lower, -upper);
    }
}

/// A length, an area and a volume a caller states follow the unit and read back in millimetres. A
/// plain number of millimetres is one still: its unit is a name.
#[test]
fn attributes_follow_the_unit_and_plain_numbers_keep_theirs() {
    use scx_step::attributes::{self, Limits, Measure, Quantity, Unit, Value};
    use scx_step::write::Attribute;
    let measure = |quantity: Quantity, value, unit| {
        Value::Measure(Measure {
            quantity,
            value,
            unit,
        })
    };
    let given = [
        ("length", measure(Quantity::Length, 127.0, Unit::Millimetre)),
        (
            "area",
            measure(Quantity::Area, 645.16, Unit::SquareMillimetre),
        ),
        (
            "volume",
            measure(Quantity::Volume, 1000.0, Unit::CubicMillimetre),
        ),
        ("angle", measure(Quantity::Angle, 0.5, Unit::Radian)),
        ("mass", measure(Quantity::Mass, 12.0, Unit::Gram)),
        ("number", measure(Quantity::Number, 3.0, Unit::Millimetre)),
    ];
    let b = block([0.0; 3], [1.0; 3]);
    let first = |unit| {
        let part = Part {
            bodies: vec![Body::new("b", &b)],
            attributes: given
                .iter()
                .map(|(name, value)| Attribute::new(name, value.clone()))
                .collect(),
            ..Part::default()
        };
        let opts = WriteOptions::default().in_unit(unit);
        let w = run(|cx| write(&[part], 0, &opts, cx)).unwrap();
        assert_eq!(w.omitted, []);
        let (ex, _) = read_back(&w.into_parts().0.text);
        let read = attributes::read(&ex, &Limits::default());
        assert_eq!(read.left_out, []);
        read.attributes
    };
    let want = first(LengthUnit::Millimetre);
    assert_eq!(want.len(), given.len());
    for (unit, ..) in UNITS {
        for (got, want) in first(unit).iter().zip(&want) {
            let (Value::Measure(a), Value::Measure(b)) = (&got.value, &want.value) else {
                panic!("{got:?}");
            };
            assert_eq!((&a.quantity, &a.unit), (&b.quantity, &b.unit), "{unit:?}");
            close(a.value, b.value, 1e-14);
        }
    }
}
