// Written for solidcorex.
//! The skeleton on small synthetic AP203, AP214 and AP242 files: units, uncertainty, the
//! result, the errors, and the entity plan of solids and sheets. No external files.

#![allow(
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_num::error::ErrorKind;
use scx_p21::protocol::{Ap242Edition, Doubt, Protocol};
use scx_p21::units::{UndefinedPrefix, UnitKind, Units};
use scx_p21::{Exchange, parse};
use scx_step::{
    ImportWarning, MissingUnits, ReadOptions, ShellRole, SkipReason, SolidOrSheet, StepError,
    Uncertainty, read,
};

const AP203: &str = "'CONFIG_CONTROL_DESIGN'";
const AP214: &str = "'AUTOMOTIVE_DESIGN { 1 0 10303 214 1 1 1 1 }'";
const AP242: &str = "'AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF { 1 0 10303 442 3 1 4 }'";

const MM: &str = "#1=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));";
const METRE: &str = "#1=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT($,.METRE.));";
const INCH: &str = "#1=(CONVERSION_BASED_UNIT('INCH',#6)LENGTH_UNIT()NAMED_UNIT(#7));\
#6=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#8);\
#7=DIMENSIONAL_EXPONENTS(1.,0.,0.,0.,0.,0.,0.);\
#8=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));";
const RAD: &str = "#2=(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.));";
const DEG: &str = "#2=(CONVERSION_BASED_UNIT('DEGREE',#91)NAMED_UNIT(#92)PLANE_ANGLE_UNIT());\
#91=PLANE_ANGLE_MEASURE_WITH_UNIT(PLANE_ANGLE_MEASURE(0.017453292519943295),#93);\
#92=DIMENSIONAL_EXPONENTS(0.,0.,0.,0.,0.,0.,0.);\
#93=(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.));";

fn exchange(schema: &str, data: &str) -> Exchange {
    let t = format!(
        "ISO-10303-21;\nHEADER;FILE_DESCRIPTION(('t'),'2;1');FILE_NAME('t','',(''),(''),'','','');\
         FILE_SCHEMA(({schema}));ENDSEC;\nDATA;\n{data}\nENDSEC;\nEND-ISO-10303-21;\n"
    );
    match parse(&t) {
        Ok(p) => p.exchange,
        Err(e) => panic!("{}\n{t}", e.one_line()),
    }
}

/// A context #100 over the unit entities `units` (ids), and `unc` (an uncertainty entity list).
fn context(units: &str, unc: &str) -> String {
    format!(
        "#100=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT(({unc}))\
         GLOBAL_UNIT_ASSIGNED_CONTEXT(({units}))REPRESENTATION_CONTEXT('',''));"
    )
}

fn uncertainty(id: u32, v: &str, unit: &str) -> String {
    format!(
        "#{id}=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE({v}),{unit},'distance_accuracy_value','');"
    )
}

/// A face on a plane.
fn faces(first: u32, n: u32) -> String {
    (0..n)
        .map(|i| format!("#{}=ADVANCED_FACE('',(),#30,.T.);", first + i))
        .collect()
}

fn ids(first: u32, n: u32) -> String {
    (0..n)
        .map(|i| format!("#{}", first + i))
        .collect::<Vec<_>>()
        .join(",")
}

/// Common entities: the plane #30 and a solid #40 'Cube' of a closed shell #10 of six faces.
const GEOMETRY: &str = "#30=PLANE('',#31);#31=AXIS2_PLACEMENT_3D('',#32,$,$);\
#32=CARTESIAN_POINT('',(0.,0.,0.));";

fn cube() -> String {
    format!(
        "{GEOMETRY}{}#10=CLOSED_SHELL('',({}));#40=MANIFOLD_SOLID_BREP('Cube',#10);\
         #50=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#40),#100);",
        faces(11, 6),
        ids(11, 6)
    )
}

fn mm_file(schema: &str) -> Exchange {
    exchange(
        schema,
        &format!(
            "{MM}{RAD}{}{}{}",
            uncertainty(3, "1.E-07", "#1"),
            context("#1,#2", "#3"),
            cube()
        ),
    )
}

#[test]
fn reads_a_solid_under_each_protocol() {
    for (schema, protocol) in [
        (AP203, Protocol::Ap203),
        (AP214, Protocol::Ap214),
        (AP242, Protocol::Ap242(Some(Ap242Edition::Second))),
    ] {
        let got = read(&mm_file(schema), &ReadOptions::default()).unwrap();
        assert_eq!(got.report.declared.protocol, protocol, "{schema}");
        assert!(got.report.warnings.is_empty(), "{schema}");
        assert!(got.skipped.is_empty());
        assert_eq!(got.bodies.len(), 1);
        let b = &got.bodies[0];
        assert_eq!(
            (b.entity, b.name.as_str(), b.kind),
            (40, "Cube", SolidOrSheet::Solid)
        );
        assert_eq!(b.representation, Some(50));
        assert_eq!(b.shells.len(), 1);
        let s = &b.shells[0];
        assert_eq!(
            (s.entity, s.role, s.closed, s.reversed),
            (10, ShellRole::Outer, true, false)
        );
        assert_eq!(s.faces.len(), 6);
        assert_eq!(s.faces[0].surface_kind, "PLANE");
        assert!(s.faces[0].same_sense);
        assert!(got.report.assumed.is_empty() && got.report.raised.is_empty());
    }
}

#[test]
fn units_and_uncertainty_come_from_the_context() {
    let got = read(&mm_file(AP214), &ReadOptions::default()).unwrap();
    let c = got.bodies[0].context;
    assert_eq!(c.units, Units { len: 1.0, ang: 1.0 });
    // 1e-7 times MILLI times METRE, as the file writes it.
    assert_eq!(c.uncertainty, Uncertainty::Stated(1e-7 * (1e-3 * 1000.0)));
    assert!(!c.assumed.any());
}

#[test]
fn inches_degrees_and_metres_are_converted_by_the_files_own_numbers() {
    let data = format!(
        "{INCH}{DEG}{}{}{}",
        uncertainty(3, "1.E-05", "#1"),
        context("#1,#2", "#3"),
        cube()
    );
    let c = read(&exchange(AP203, &data), &ReadOptions::default())
        .unwrap()
        .bodies[0]
        .context;
    assert_eq!(c.units.len, 25.4);
    assert_eq!(c.units.ang, 0.017453292519943295);
    assert_eq!(c.uncertainty, Uncertainty::Stated(1e-5 * 25.4));

    let data = format!("{METRE}{RAD}{}{}", context("#1,#2", ""), cube());
    let c = read(&exchange(AP242, &data), &ReadOptions::default())
        .unwrap()
        .bodies[0]
        .context;
    assert_eq!(c.units.len, 1000.0);
    assert_eq!(c.uncertainty, Uncertainty::Absent);
}

#[test]
fn an_uncertainty_without_a_unit_is_in_the_contexts_length_unit() {
    let data = format!(
        "{INCH}{RAD}#3=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(0.001),$,'','');{}{}",
        context("#1,#2", "#3"),
        cube()
    );
    let c = read(&exchange(AP203, &data), &ReadOptions::default())
        .unwrap()
        .bodies[0]
        .context;
    assert_eq!(c.uncertainty, Uncertainty::Stated(0.001 * 25.4));
}

#[test]
fn several_uncertainties_take_the_largest_and_say_so() {
    let data = format!(
        "{MM}{RAD}{}{}{}{}",
        uncertainty(3, "1.E-07", "#1"),
        uncertainty(4, "1.E-03", "#1"),
        context("#1,#2", "#3,#4"),
        cube()
    );
    let got = read(&exchange(AP214, &data), &ReadOptions::default()).unwrap();
    assert_eq!(
        got.bodies[0].context.uncertainty,
        Uncertainty::Stated(1e-3 * (1e-3 * 1000.0))
    );
    assert_eq!(
        got.report.warnings,
        vec![ImportWarning::SeveralUncertainties {
            representation: Some(50)
        }]
    );
}

/// Pin #34933 (`a_length_unit_the_file_leaves_unreadable_is_noted`, SolidCraft
/// `a_length_unit_the_file_cannot_state_is_named_in_the_warnings`): a length unit whose SI prefix
/// STEP does not define is read as no prefix (a metre, 1000 mm) and the import says so, naming
/// the unit and the prefix; a defined prefix or none says nothing.
#[test]
fn a_length_unit_with_a_prefix_step_does_not_define_is_named_in_the_warnings() {
    let read_with = |unit: &str| {
        let data = format!("#1={unit};{RAD}{}{}", context("#1,#2", ""), cube());
        read(&exchange(AP214, &data), &ReadOptions::default()).unwrap()
    };
    for unit in [
        "(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.))",
        "(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT($,.METRE.))",
    ] {
        assert_eq!(read_with(unit).report.warnings, vec![], "{unit}");
    }
    let got = read_with("(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.WIBBLE.,.METRE.))");
    assert_eq!(got.bodies[0].context.units.len, 1000.0);
    assert_eq!(
        got.report.warnings,
        vec![ImportWarning::UnknownPrefix {
            representation: Some(50),
            undefined: UndefinedPrefix {
                unit: 1,
                kind: UnitKind::Length,
                si: 1,
                prefix: Some("WIBBLE".to_owned()),
                size: 1000.0,
            },
        }]
    );
    let said = got.report.warnings[0].to_string();
    assert!(
        said.contains("#50") && said.contains(".WIBBLE.") && said.contains("1000 mm per unit"),
        "{said}"
    );
}

#[test]
fn missing_units_are_refused() {
    // No context entity at all, a context listing no units, and one listing only a length.
    let none = exchange(AP203, &format!("{MM}{RAD}{}", cube()));
    let empty = exchange(AP203, &format!("{MM}{RAD}{}{}", context("", ""), cube()));
    let length_only = exchange(AP203, &format!("{MM}{RAD}{}{}", context("#1", ""), cube()));
    for (ex, missing) in [
        (
            none,
            MissingUnits {
                length: true,
                angle: true,
            },
        ),
        (
            empty,
            MissingUnits {
                length: true,
                angle: true,
            },
        ),
        (
            length_only,
            MissingUnits {
                length: false,
                angle: true,
            },
        ),
    ] {
        let e = read(&ex, &ReadOptions::default()).unwrap_err();
        assert_eq!(
            e,
            StepError::NoUnits {
                representation: 50,
                missing
            }
        );
        assert_eq!((e.kind(), e.name()), (ErrorKind::Refused, "no_units"));
        assert!(e.to_string().contains("assume units explicitly"));
    }
}

#[test]
fn missing_units_are_read_only_when_assumed_and_the_assumption_is_recorded() {
    let inch = Units {
        len: 25.4,
        ang: 1.0,
    };
    let opts = ReadOptions::default().assuming_units(inch);
    // A length-only context: the angle is assumed, the length is the file's.
    let ex = exchange(
        AP203,
        &format!("{INCH}{RAD}{}{}", context("#1", "#3"), cube()).replace(
            "#100=(",
            "#3=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(0.5),$,'','');#100=(",
        ),
    );
    let got = read(&ex, &opts).unwrap();
    let c = got.bodies[0].context;
    assert_eq!(
        c.units,
        Units {
            len: 25.4,
            ang: 1.0
        }
    );
    assert_eq!(
        c.assumed,
        MissingUnits {
            length: false,
            angle: true
        }
    );
    // The uncertainty has no unit: it is in the (file's) length unit.
    assert_eq!(c.uncertainty, Uncertainty::Stated(0.5 * 25.4));
    assert_eq!(got.report.assumed.len(), 1);
    assert_eq!(got.report.assumed[0].representation, Some(50));
    assert_eq!(got.report.assumed[0].which, c.assumed);

    // No context: both assumed, and an unitless uncertainty cannot exist.
    let got = read(&exchange(AP203, &cube()), &opts).unwrap();
    assert_eq!(got.bodies[0].context.units, inch);
    assert_eq!(
        got.bodies[0].context.assumed,
        MissingUnits {
            length: true,
            angle: true
        }
    );
    assert_eq!(got.bodies[0].context.uncertainty, Uncertainty::Absent);

    // The file's units win over the assumption, which is then not recorded.
    let got = read(&mm_file(AP203), &opts).unwrap();
    assert_eq!(got.bodies[0].context.units, Units { len: 1.0, ang: 1.0 });
    assert!(got.report.assumed.is_empty());
}

#[test]
fn unusable_assumed_units_are_refused() {
    for bad in [
        Units { len: 0.0, ang: 1.0 },
        Units {
            len: 1.0,
            ang: f64::NAN,
        },
        Units {
            len: -1.0,
            ang: 1.0,
        },
    ] {
        let e = read(&mm_file(AP203), &ReadOptions::default().assuming_units(bad)).unwrap_err();
        assert_eq!(e, StepError::BadAssumedUnits);
    }
}

#[test]
fn two_different_length_units_are_refused() {
    let data = format!(
        "{MM}{RAD}#12=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT($,.METRE.));{}{}",
        context("#1,#2,#12", ""),
        cube()
    );
    let e = read(&exchange(AP203, &data), &ReadOptions::default()).unwrap_err();
    assert_eq!(
        e,
        StepError::ConflictingUnits {
            context: 100,
            which: MissingUnits {
                length: true,
                angle: false
            }
        }
    );
    // The same unit listed twice is not a conflict.
    let data = format!("{MM}{RAD}{}{}", context("#1,#2,#1", ""), cube());
    assert!(read(&exchange(AP203, &data), &ReadOptions::default()).is_ok());
}

#[test]
fn each_representation_has_its_own_units() {
    // An inch part and a millimetre part in one file: the uncertainty of neither leaks.
    let data = format!(
        "{MM}{RAD}{}{}{GEOMETRY}{}#10=CLOSED_SHELL('',({}));#40=MANIFOLD_SOLID_BREP('A',#10);\
         #50=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#40),#100);\
         #20=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT($,.METRE.));\
         #101=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNIT_ASSIGNED_CONTEXT((#20,#2))REPRESENTATION_CONTEXT('',''));\
         {}#13=CLOSED_SHELL('',({}));#41=MANIFOLD_SOLID_BREP('B',#13);\
         #51=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#41),#101);",
        uncertainty(3, "1.E-07", "#1"),
        context("#1,#2", "#3"),
        faces(11, 2),
        ids(11, 2),
        faces(14, 2),
        ids(14, 2),
    );
    let got = read(&exchange(AP214, &data), &ReadOptions::default()).unwrap();
    assert_eq!(got.bodies.len(), 2);
    assert_eq!(got.bodies[0].context.units.len, 1.0);
    assert_eq!(
        got.bodies[0].context.uncertainty,
        Uncertainty::Stated(1e-7 * (1e-3 * 1000.0))
    );
    assert_eq!(got.bodies[1].context.units.len, 1000.0);
    assert_eq!(got.bodies[1].context.uncertainty, Uncertainty::Absent);
}

#[test]
fn solids_with_voids_and_sheets() {
    let data = format!(
        "{MM}{RAD}{}{GEOMETRY}{}{}{}\
         #10=CLOSED_SHELL('',({}));#13=CLOSED_SHELL('',({}));\
         #14=ORIENTED_CLOSED_SHELL('',*,#13,.F.);\
         #40=BREP_WITH_VOIDS('Hollow',#10,(#14));\
         #20=OPEN_SHELL('',({}));\
         #41=SHELL_BASED_SURFACE_MODEL('Sheet',(#20));\
         #50=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#40),#100);\
         #51=SHAPE_REPRESENTATION('',(#41),#100);",
        context("#1,#2", ""),
        faces(11, 2),
        faces(15, 2),
        faces(21, 3),
        ids(11, 2),
        ids(15, 2),
        ids(21, 3)
    );
    let got = read(&exchange(AP242, &data), &ReadOptions::default()).unwrap();
    assert!(got.skipped.is_empty(), "{:?}", got.skipped);
    let (hollow, sheet) = (&got.bodies[0], &got.bodies[1]);
    assert_eq!((hollow.kind, hollow.shells.len()), (SolidOrSheet::Solid, 2));
    assert_eq!(hollow.shells[0].role, ShellRole::Outer);
    let void = &hollow.shells[1];
    assert_eq!(
        (void.entity, void.role, void.reversed, void.faces.len()),
        (13, ShellRole::Void, true, 2)
    );
    assert_eq!((sheet.kind, sheet.shells.len()), (SolidOrSheet::Sheet, 1));
    let s = &sheet.shells[0];
    assert_eq!(
        (s.role, s.closed, s.faces.len()),
        (ShellRole::Model, false, 3)
    );
}

#[test]
fn bodies_that_cannot_be_read_are_skipped_with_a_reason_and_the_rest_are_read() {
    let data = format!(
        "{MM}{RAD}{}{GEOMETRY}{}\
         #10=CLOSED_SHELL('',({}));#40=MANIFOLD_SOLID_BREP('Good',#10);\
         #20=OPEN_SHELL('',({}));#41=MANIFOLD_SOLID_BREP('Open',#20);\
         #42=FACETED_BREP('Facets',#10);\
         #43=MANIFOLD_SOLID_BREP('Missing',#999);\
         #44=SHELL_BASED_SURFACE_MODEL('NoSurface',(#21));\
         #21=OPEN_SHELL('',(#22));#22=ADVANCED_FACE('',(),#999,.T.);\
         #45=SHELL_BASED_SURFACE_MODEL('NoFace',(#23));#23=OPEN_SHELL('',(#998));\
         #50=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#40,#41,#42,#43,#44,#45),#100);",
        context("#1,#2", ""),
        faces(11, 2),
        ids(11, 2),
        ids(11, 2),
    );
    let got = read(&exchange(AP214, &data), &ReadOptions::default()).unwrap();
    // A FACETED_BREP is a solid read as a MANIFOLD_SOLID_BREP is (the pin's `item_shells`).
    let names: Vec<&str> = got.bodies.iter().map(|b| b.name.as_str()).collect();
    // A solid on an OPEN_SHELL is read: whether its shell closes is the build's to say, from
    // its edges' uses (the pin's `Assembly::finish`, row PF3605).
    assert_eq!(names, ["Good", "Open", "Facets", "NoSurface", "NoFace"]);
    // A surface that is not in the file is the fault of its face, for the build to name: the
    // body's other faces do not need it (row PF12146).
    let face = &got.bodies[3].shells[0].faces[0];
    assert_eq!((face.entity, face.surface), (22, 999));
    assert_eq!(face.surface_kind, "");
    assert!(face.reads);
    // So is a face that is not in the file (row PF12200).
    let face = &got.bodies[4].shells[0].faces[0];
    assert_eq!((face.entity, face.reads), (998, false));
    assert_eq!(got.bodies[1].kind, SolidOrSheet::Solid);
    assert_eq!(got.bodies[2].kind, SolidOrSheet::Solid);
    let why: Vec<(u64, &SkipReason)> = got.skipped.iter().map(|s| (s.entity, &s.why)).collect();
    assert_eq!(why.len(), 1);
    assert_eq!(why[0].0, 43);
    assert!(matches!(why[0].1, SkipReason::Malformed(e) if e.name() == "missing"));
}

#[test]
fn an_oriented_shell_cycle_is_a_skip_not_a_loop() {
    let data = format!(
        "{MM}{RAD}{}#14=ORIENTED_CLOSED_SHELL('',*,#14,.T.);\
         #40=MANIFOLD_SOLID_BREP('Loop',#14);\
         #50=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#40),#100);",
        context("#1,#2", ""),
    );
    let got = read(&exchange(AP203, &data), &ReadOptions::default()).unwrap();
    assert!(got.bodies.is_empty());
    assert_eq!(got.skipped.len(), 1);
}

#[test]
fn doubtful_protocols_and_empty_files_warn() {
    let got = read(
        &exchange(
            "'SOME_OTHER_SCHEMA'",
            &format!("{MM}{RAD}{}", context("#1,#2", "")),
        ),
        &ReadOptions::default(),
    )
    .unwrap();
    assert_eq!(
        got.report.warnings,
        vec![
            ImportWarning::Protocol(Doubt::UnknownSchema("SOME_OTHER_SCHEMA".to_owned())),
            ImportWarning::NoBodies
        ]
    );
    assert_eq!(got.report.declared.protocol, Protocol::Unknown);
    assert!(got.bodies.is_empty() && got.skipped.is_empty());
}

#[test]
fn closing_gaps_is_an_option_of_the_build_not_of_the_read() {
    // The read plans bodies and decides nothing about gaps: the same file reads the same
    // with the option on (the build's SP4 tests are in analytic.rs).
    let ex = mm_file(AP203);
    let off = read(&ex, &ReadOptions::default()).unwrap();
    let on = read(&ex, &ReadOptions::default().closing_gaps()).unwrap();
    assert_eq!(on, off);
}

#[test]
fn a_definition_without_its_product_is_named_and_the_solids_are_read() {
    let ex = exchange(
        AP203,
        &format!(
            "{MM}{RAD}{}{}#60=PRODUCT_DEFINITION('d','',#999,#998);",
            context("#1,#2", ""),
            cube()
        ),
    );
    let got = read(&ex, &ReadOptions::default()).unwrap();
    assert_eq!(got.bodies.len(), 1);
    assert_eq!(got.products.parts.len(), 1);
    assert_eq!(got.products.parts[0].name, "");
    let said: Vec<String> = got
        .report
        .warnings
        .iter()
        .map(ToString::to_string)
        .collect();
    assert!(
        said.iter()
            .any(|w| w.starts_with("left out: ") && w.contains("#60") && w.contains("#999")),
        "{said:?}"
    );
}

#[test]
fn reading_twice_gives_the_same_result() {
    let ex = mm_file(AP242);
    let a = read(&ex, &ReadOptions::default()).unwrap();
    let b = read(&ex, &ReadOptions::default()).unwrap();
    assert_eq!(a, b);
}

/// One 10 x 10 face at `z = 0` (`#45`) in the shell `#46` of kind `shell`, then `rest`, a
/// millimetre context `#60` and the file's end: SolidCraft's surface-model file.
fn square_sheet(shell: &str, rest: &str) -> String {
    let mut t = String::from(
        "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\nFILE_NAME('t','',(''),(''),'','hand','');\n\
         FILE_SCHEMA(('AUTOMOTIVE_DESIGN { 1 0 10303 214 1 1 1 1 }'));\nENDSEC;\nDATA;\n",
    );
    let corners = [(0, 0), (10, 0), (10, 10), (0, 10)];
    for (i, (x, y)) in corners.iter().enumerate() {
        t += &format!(
            "#{}=CARTESIAN_POINT('',({x}.,{y}.,0.));\n#{}=VERTEX_POINT('',#{});\n",
            1 + i,
            5 + i,
            1 + i
        );
    }
    let mut oes = Vec::new();
    for i in 0..4 {
        let (a, b) = (corners[i], corners[(i + 1) % 4]);
        t += &format!(
            "#{}=DIRECTION('',({}.,{}.,0.));\n#{}=VECTOR('',#{},1.);\n",
            10 + 2 * i,
            (b.0 - a.0) / 10,
            (b.1 - a.1) / 10,
            11 + 2 * i,
            10 + 2 * i
        );
        t += &format!("#{}=LINE('',#{},#{});\n", 20 + i, 1 + i, 11 + 2 * i);
        t += &format!(
            "#{}=EDGE_CURVE('',#{},#{},#{},.T.);\n",
            25 + i,
            5 + i,
            5 + (i + 1) % 4,
            20 + i
        );
        t += &format!("#{}=ORIENTED_EDGE('',*,*,#{},.T.);\n", 30 + i, 25 + i);
        oes.push(format!("#{}", 30 + i));
    }
    t += &format!(
        "#35=EDGE_LOOP('',({}));\n#36=FACE_OUTER_BOUND('',#35,.T.);\n",
        oes.join(",")
    );
    t +=
        "#40=DIRECTION('',(0.,0.,1.));\n#41=AXIS2_PLACEMENT_3D('',#1,#40,$);\n#42=PLANE('',#41);\n";
    t += &format!("#45=ADVANCED_FACE('',(#36),#42,.T.);\n#46={shell}('',(#45));\n{rest}");
    t += "#60=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#61))\
          GLOBAL_UNIT_ASSIGNED_CONTEXT((#62,#63))REPRESENTATION_CONTEXT('',''));\n\
          #61=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-6),#62,'','');\n\
          #62=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));\n\
          #63=(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.));\n";
    t += "ENDSEC;\nEND-ISO-10303-21;\n";
    t
}

/// The silkscreen model of [`square_sheet`]: a surface model listing the shell.
const SILK: &str = "#47=SHELL_BASED_SURFACE_MODEL('Silk',(#46));\n\
                    #50=MANIFOLD_SURFACE_SHAPE_REPRESENTATION('',(#47),#60);\n";

/// The one body `text` imports, a sheet of one face of area 100: whether the import has no
/// warnings and the body's check no findings.
fn one_square(text: &str, what: &str) -> (bool, bool) {
    let ex = parse(text).unwrap().exchange;
    let doc = scx_brep::Document::default();
    let mut plain = scx_brep::op::PlainCx::new();
    let got = scx_step::import(&ex, &ReadOptions::default(), &mut plain.cx(&doc))
        .unwrap_or_else(|e| panic!("{what}: {e:?}"));
    assert!(got.unbuilt.is_empty(), "{what}: {:?}", got.unbuilt);
    assert_eq!(got.built.len(), 1, "{what}: {:?}", got.read.report);
    let b = &got.built[0];
    assert_eq!(b.body.faces().count(), 1, "{what}");
    let a = scx_mass::area(
        &b.body,
        scx_mass::RelAccuracy::new(1e-12).unwrap(),
        &mut scx_brep::op::Scratch::new(),
        &mut scx_num::budget::Budget::unlimited(),
        &scx_num::budget::Stop::new(),
    )
    .unwrap()
    .value;
    assert!((a - 100.0).abs() < 1e-9, "{what}: area {a}");
    assert_eq!(b.kind, SolidOrSheet::Sheet, "{what}");
    (
        got.read.report.warnings.is_empty(),
        b.findings.list.is_empty() && b.notes.is_empty(),
    )
}

/// SolidCraft's `a_declared_surface_model_is_no_open_body_defect` (`crates/kernel-solidcore/
/// src/step_in/tests.rs`, PF3018 batch B1): a part the file declares a surface (a surface model
/// of one open shell of one planar face, as PCB exports write silkscreen) is open by
/// definition: it comes in as a sheet with nothing noted.
#[test]
fn a_declared_surface_model_is_no_open_body_defect() {
    let (warned, clean) = one_square(&square_sheet("OPEN_SHELL", SILK), "listed open shell");
    assert!(warned && clean);
}

/// The case of SolidCraft's `a_declared_surface_model_is_no_open_body_defect` whose one face
/// is in a CLOSED_SHELL: a shell the file calls closed that does not close is read (a sheet
/// of the one face) and noted, as the pin notes it (`OpenBody`).
#[test]
fn a_closed_shell_that_does_not_close_is_noted() {
    let (warned, clean) = one_square(&square_sheet("CLOSED_SHELL", SILK), "closed shell");
    assert!(!(warned && clean), "nothing noted");
    let ex = parse(&square_sheet("CLOSED_SHELL", SILK)).unwrap().exchange;
    let doc = scx_brep::Document::default();
    let got = scx_step::import(
        &ex,
        &ReadOptions::default(),
        &mut scx_brep::op::PlainCx::new().cx(&doc),
    )
    .unwrap();
    assert_eq!(
        got.built[0].notes,
        [scx_step::Note::ClosedShellOpen { shell: 46 }],
        "the shell the file calls closed is noted, once"
    );
}

/// The case of SolidCraft's `a_declared_surface_model_is_no_open_body_defect` whose shell no
/// representation lists: a surface on its own, read as one (the pin reads topology roots no
/// representation lists in the file's one context).
#[test]
#[ignore = "PF3017: an OPEN_SHELL no representation lists is read as no bodies"]
fn an_unlisted_open_shell_is_a_surface_of_its_own() {
    let (warned, clean) = one_square(&square_sheet("OPEN_SHELL", ""), "unlisted open shell");
    assert!(warned && clean);
}
