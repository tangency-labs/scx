// Written for solidcorex.
//! What an import says it did not use (`ImportWarning::Unused`): each kind of content once,
//! with its number and first record, and nothing of what was read or only serves it. The
//! truths are the records each test writes, and for the NIST file a count of its entity names
//! by hand.

#![allow(
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_num::budget::Stop;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_p21::product::MAX_ASSEMBLY_DEPTH;
use scx_p21::{Exchange, Param, parse};
use scx_step::write::{Body, WriteOptions, write_bodies};
use scx_step::{ImportReport, ImportWarning, MAX_UNUSED, ReadOptions, SolidOrSheet, import, read};

/// Runs `f` with a context in the default document.
fn run<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// A block's file as the crate writes it.
fn block() -> String {
    let at = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    run(|cx| {
        let block: Brep = scx_make::block(&at, [40.0, 24.0, 10.0].map(Length::from_mm), cx)
            .unwrap()
            .body;
        let bodies = [Body::new("part", &block)];
        write_bodies("part", &bodies, &WriteOptions::default(), cx)
    })
    .unwrap()
    .into_parts()
    .0
    .text
}

/// `text` with `records` at the end of its DATA section.
fn with(text: &str, records: &str) -> String {
    let (data, end) = text.rsplit_once("ENDSEC;").unwrap();
    format!("{data}{records}\nENDSEC;{end}")
}

/// A part with no body: `items` in its shape representation #20, in millimetres, and
/// `records` beside it.
fn part(items: &str, records: &str) -> String {
    format!(
        "ISO-10303-21;
HEADER;
FILE_DESCRIPTION((''),'2;1');
FILE_NAME('part','2026-01-01T00:00:00',(''),(''),'','','');
FILE_SCHEMA(('AUTOMOTIVE_DESIGN {{ 1 0 10303 214 1 1 1 1 }}'));
ENDSEC;
DATA;
#1=APPLICATION_CONTEXT('automotive design');
#2=APPLICATION_PROTOCOL_DEFINITION('is','automotive_design',2000,#1);
#3=PRODUCT_CONTEXT('',#1,'mechanical');
#4=PRODUCT_DEFINITION_CONTEXT('part definition',#1,'design');
#5=PRODUCT('part','part','',(#3));
#6=PRODUCT_DEFINITION_FORMATION('','',#5);
#7=PRODUCT_DEFINITION('design','',#6,#4);
#8=PRODUCT_DEFINITION_SHAPE('','',#7);
#9=SHAPE_DEFINITION_REPRESENTATION(#8,#20);
#10=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));
#11=(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.));
#12=(NAMED_UNIT(*)SI_UNIT($,.STERADIAN.)SOLID_ANGLE_UNIT());
#13=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-6),#10,'distance_accuracy_value','');
#14=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#13))GLOBAL_UNIT_ASSIGNED_CONTEXT((#10,#11,#12))REPRESENTATION_CONTEXT('',''));
#15=CARTESIAN_POINT('',(0.,0.,0.));
#16=CARTESIAN_POINT('',(9.,0.,0.));
#17=CARTESIAN_POINT('',(9.,9.,0.));
#18=AXIS2_PLACEMENT_3D('',#15,$,$);
#20=SHAPE_REPRESENTATION('',({items}),#14);
{records}
ENDSEC;
END-ISO-10303-21;
"
    )
}

/// [`part`], with `items` in a shape representation #60 of no part, which is not read.
fn beside(items: &str, records: &str) -> String {
    let records = format!("{records}\n#60=SHAPE_REPRESENTATION('',({items}),#14);");
    part("#18", &records)
}

/// The groups of a report: name, number, first record.
fn groups(report: &ImportReport) -> Vec<(&str, usize, u64)> {
    report
        .warnings
        .iter()
        .filter_map(|w| match w {
            ImportWarning::Unused { what, count, first } => Some((what.as_str(), *count, *first)),
            _ => None,
        })
        .collect()
}

fn exchange(text: &str) -> Exchange {
    parse(text).unwrap().exchange
}

/// The report of reading `text`, whose units it must name.
fn report(text: &str) -> ImportReport {
    read(&exchange(text), &ReadOptions::default())
        .unwrap()
        .report
}

/// The UUIDs `scx_step::ids` reads are not unused, written simple or complex; an `ID_ATTRIBUTE`,
/// which no reader takes, is.
#[test]
fn persistent_identifiers_are_no_unused_records() {
    let uuid = "8cab1aa3-0080-55a7-8181-6fbf4d831ca7";
    let text = with(
        &block(),
        &format!(
            "#900001=V5_UUID_ATTRIBUTE('{uuid}',UUID_SET_ITEM((#1)));
#900002=(UUID_ATTRIBUTE('{uuid}',UUID_SET_ITEM((#1)))V4_UUID_ATTRIBUTE());
#900003=UUID_RELATIONSHIP('{uuid}','{uuid}','{uuid}',.SAME_AS.);
#900004=ID_ATTRIBUTE('x',#1);"
        ),
    );
    assert_eq!(
        groups(&report(&text)),
        [("names and identifiers", 1, 900_004)]
    );
}

/// The one record of a simple kind.
fn the(ex: &Exchange, name: &str) -> u64 {
    let mut of = ex.instances().filter(|(_, e)| e.name() == name);
    let (id, _) = of.next().unwrap();
    assert!(of.next().is_none(), "several {name}");
    id
}

/// Three free curves beside a solid, one curve set: read, so no group, and the solid as ever
/// (`curves.rs` has the curves). A set that no part's shape leads to is not read, and is one
/// group of one. The file without them, as the crate wrote it, gives no group (every other file the writer's
/// tests write is checked where it is read back: `write.rs`).
#[test]
fn free_curves_beside_a_solid_are_read_where_a_part_has_them() {
    let plain = block();
    assert_eq!(groups(&report(&plain)), []);
    let ex = exchange(&plain);
    let shape = the(&ex, "ADVANCED_BREP_SHAPE_REPRESENTATION");
    let context = ex.get(shape).unwrap().params()[2].as_ref_id().unwrap();
    let set = "#9001=CARTESIAN_POINT('',(0.,0.,20.));
#9002=CARTESIAN_POINT('',(9.,0.,20.));
#9003=CARTESIAN_POINT('',(9.,9.,20.));
#9004=POLYLINE('',(#9001,#9002));
#9005=POLYLINE('',(#9002,#9003));
#9006=POLYLINE('',(#9003,#9001));
#9007=GEOMETRIC_CURVE_SET('',(#9004,#9005,#9006));";
    let set = format!(
        "{set}
#9008=GEOMETRICALLY_BOUNDED_WIREFRAME_SHAPE_REPRESENTATION('',(#9007),#{context});"
    );
    let link = format!("#9009=SHAPE_REPRESENTATION_RELATIONSHIP('','',#{shape},#9008);");
    let read = with(&plain, &format!("{set}\n{link}"));
    assert_eq!(report(&read).warnings, []);
    let beside = with(&plain, &set);
    let got = run(|cx| import(&exchange(&beside), &ReadOptions::default(), cx)).unwrap();
    assert_eq!(groups(&got.read.report), [("curves", 1, 9007)]);
    assert_eq!(got.built.len(), 1);
    assert_eq!(got.built[0].kind, SolidOrSheet::Solid);
    assert_eq!(got.built[0].body.faces().len(), 6);
    assert_eq!(
        got.read.report.warnings.last().unwrap().to_string(),
        "not used: curves, 1 record(s), first #9007"
    );
}

/// A file with nothing but curves no part has, or a constructed solid, says why it gives no body.
#[test]
fn a_file_without_a_body_says_what_it_holds() {
    let set = "#30=POLYLINE('',(#15,#16));\n#31=GEOMETRIC_CURVE_SET('',(#30));
#32=GEOMETRICALLY_BOUNDED_WIREFRAME_SHAPE_REPRESENTATION('',(#31),#14);";
    let csg = "#30=SPHERE('',5.,#15);\n#31=SPHERE('',4.,#15);
#32=BOOLEAN_RESULT('',.DIFFERENCE.,#30,#31);\n#33=CSG_SOLID('',#32);";
    for (items, records, group) in [
        ("#18", set, ("curves", 1, 31)),
        ("#33", csg, ("constructed solids", 1, 33)),
    ] {
        let got = report(&part(items, records));
        assert!(got.warnings.contains(&ImportWarning::NoBodies));
        assert_eq!(groups(&got), [group]);
    }
}

/// A curve its representation lists by itself is a free curve, and counts once where a set
/// holds it too; where the representation is a part's, both are read.
#[test]
fn a_curve_listed_by_itself_counts_once() {
    let curves = "#30=POLYLINE('',(#15,#16));\n#31=POLYLINE('',(#16,#17));";
    assert_eq!(
        groups(&report(&beside("#30,#31", curves))),
        [("curves", 2, 30)]
    );
    assert_eq!(groups(&report(&part("#18,#30,#31", curves))), []);
    let set = format!("{curves}\n#32=GEOMETRIC_CURVE_SET('',(#30));");
    assert_eq!(
        groups(&report(&beside("#30,#31,#32", &set))),
        [("curves", 2, 31)]
    );
    assert_eq!(groups(&report(&part("#30,#31,#32", &set))), []);
}

/// A curve of any kind is a free curve where a shape representation lists it, and none where it
/// only serves one that is: a basis, a parent, a surface curve's own. A part's is read.
#[test]
fn a_listed_curve_of_any_kind_is_a_free_curve() {
    let bspline = "3,(#15,#16,#17,#15),.UNSPECIFIED.,.F.,.F.";
    for curve in [
        "OFFSET_CURVE_3D('',#30,1.,.F.,#31)".to_owned(),
        "TRIMMED_CURVE('',#30,(#15),(#16),.T.,.CARTESIAN.)".to_owned(),
        "CURVE_REPLICA('',#30,#32)".to_owned(),
        "SURFACE_CURVE('',#30,(#33),.CURVE_3D.)".to_owned(),
        "INTERSECTION_CURVE('',#30,(#33,#33),.CURVE_3D.)".to_owned(),
        format!("BEZIER_CURVE('',{bspline})"),
        format!("UNIFORM_CURVE('',{bspline})"),
        format!("QUASI_UNIFORM_CURVE('',{bspline})"),
        "(BEZIER_CURVE()BOUNDED_CURVE()B_SPLINE_CURVE(3,(#15,#16,#17,#15),.UNSPECIFIED.,.F.,.F.)\
         CURVE()GEOMETRIC_REPRESENTATION_ITEM()RATIONAL_B_SPLINE_CURVE((1.,1.,1.,1.))\
         REPRESENTATION_ITEM(''))"
            .to_owned(),
    ] {
        let records = format!(
            "#30=POLYLINE('',(#15,#16));
#31=DIRECTION('',(0.,0.,1.));
#32=CARTESIAN_TRANSFORMATION_OPERATOR_3D('',$,$,#15,1.,$);
#33=PLANE('',#18);
#40={curve};"
        );
        let got = report(&beside("#40", &records));
        assert_eq!(groups(&got), [("curves", 1, 40)], "{curve}");
        for items in ["#18", "#18,#40"] {
            assert_eq!(groups(&report(&part(items, &records))), [], "{curve}");
        }
    }
}

/// A surface a shape representation lists by itself, or a face or shell, is reported, and not
/// where it only serves one that is, or a body that was read.
#[test]
fn a_listed_surface_is_reported() {
    let square = "3,3,((#15,#16,#17,#15),(#15,#16,#17,#15),(#15,#16,#17,#15),(#15,#16,#17,#15)),\
                  .UNSPECIFIED.,.F.,.F.,.F.";
    for surface in [
        "PLANE('',#18)".to_owned(),
        "CYLINDRICAL_SURFACE('',#18,5.)".to_owned(),
        "RECTANGULAR_TRIMMED_SURFACE('',#30,0.,1.,0.,1.,.T.,.T.)".to_owned(),
        "OFFSET_SURFACE('',#30,1.,.F.)".to_owned(),
        "SURFACE_OF_LINEAR_EXTRUSION('',#31,#32)".to_owned(),
        format!(
            "B_SPLINE_SURFACE_WITH_KNOTS('',{square},(4,4),(4,4),(0.,1.),(0.,1.),.UNSPECIFIED.)"
        ),
        format!("BEZIER_SURFACE('',{square})"),
        "FACE_SURFACE('',(),#30,.T.)".to_owned(),
        "OPEN_SHELL('',(#41));\n#41=FACE_SURFACE('',(),#30,.T.)".to_owned(),
    ] {
        let records = format!(
            "#30=PLANE('',#18);
#31=POLYLINE('',(#15,#16));
#32=VECTOR('',#33,1.);
#33=DIRECTION('',(0.,0.,1.));
#40={surface};"
        );
        let got = report(&part("#18,#40", &records));
        assert!(got.warnings.contains(&ImportWarning::NoBodies));
        assert_eq!(groups(&got), [("surfaces", 1, 40)], "{surface}");
    }
    // Listed beside a body that is made of it, it is used.
    let held = "#30=PLANE('',#18);
#31=FACE_SURFACE('',(),#30,.T.);
#32=CONNECTED_FACE_SET('',(#31));
#33=FACE_BASED_SURFACE_MODEL('',(#32));";
    assert_eq!(groups(&report(&part("#30,#33", held))), []);
}

/// The surface, the curve and the face of a body that was read are used, also where the file
/// lists them by themselves beside it or as construction geometry. Those of a body that was not
/// read count with it.
#[test]
fn what_a_read_body_carries_is_used() {
    let plain = block();
    let ex = exchange(&plain);
    let first = |name: &str| ex.instances().find(|(_, e)| e.name() == name).unwrap().0;
    let face = first("ADVANCED_FACE");
    let plane = ex.get(face).unwrap().params()[2].as_ref_id().unwrap();
    // An edge's curve of that face.
    let part_of = |id: u64, at: usize| match &ex.get(id).unwrap().params()[at] {
        Param::List(items) => items[0].as_ref_id().unwrap(),
        one => one.as_ref_id().unwrap(),
    };
    let edge = part_of(part_of(part_of(part_of(face, 1), 1), 1), 3);
    let curve = part_of(edge, 3);
    let shape = the(&ex, "ADVANCED_BREP_SHAPE_REPRESENTATION");
    let context = ex.get(shape).unwrap().params()[2].as_ref_id().unwrap();
    let list = |kind: &str, items: &[u64]| {
        let items: Vec<String> = items.iter().map(|i| format!("#{i}")).collect();
        let record = format!("#9001={kind}('',({}),#{context});", items.join(","));
        exchange(&with(&plain, &record))
    };
    let listed = list("SHAPE_REPRESENTATION", &[plane, curve, face]);
    let got = read(&listed, &ReadOptions::default()).unwrap();
    assert_eq!(got.bodies.len(), 1);
    assert_eq!(groups(&got.report), []);

    // As construction geometry they are read as that, the body's own or not.
    let sketch = "CONSTRUCTIVE_GEOMETRY_REPRESENTATION";
    for items in [&[plane, curve][..], &[plane, curve, face]] {
        let got = read(&list(sketch, items), &ReadOptions::default()).unwrap();
        assert_eq!(groups(&got.report), []);
        let listed = got.products.construction.iter().map(|i| i.entity);
        assert_eq!(listed.collect::<Vec<_>>(), items);
    }

    // Also beside a representation that lists a face on the same plane.
    let both = format!(
        "#9001=CONSTRUCTIVE_GEOMETRY_REPRESENTATION('',(#{plane}),#{context});
#9002=SHAPE_REPRESENTATION('',(#{face}),#{context});"
    );
    assert_eq!(groups(&report(&with(&plain, &both))), []);

    // A second body, which no representation lists, is not read: its surface, listed by itself,
    // counts with it.
    let loose = format!(
        "#9001=CARTESIAN_POINT('',(0.,0.,50.));
#9002=AXIS2_PLACEMENT_3D('',#9001,$,$);
#9003=PLANE('',#9002);
#9004=FACE_SURFACE('',(),#9003,.T.);
#9005=CLOSED_SHELL('',(#9004));
#9006=MANIFOLD_SOLID_BREP('second',#9005);
#9007=SHAPE_REPRESENTATION('',(#9003),#{context});"
    );
    assert_eq!(
        groups(&report(&with(&plain, &loose))),
        [("bodies", 1, 9006)]
    );
}

/// `text` with its records numbered from the last to the first.
fn renumbered(text: &str) -> String {
    let mut parts = text.split('#');
    let mut out = parts.next().unwrap().to_owned();
    for part in parts {
        let digits = part.find(|c: char| !c.is_ascii_digit()).unwrap();
        let id: u64 = part[..digits].parse().unwrap();
        out.push_str(&format!("#{}{}", 10_000 - id, &part[digits..]));
    }
    out
}

/// The plane of a body's face, listed as construction geometry, is reported also where the face
/// is listed by itself or stands in a set: the face is used and hides nothing. Whichever record
/// has the lower id, of the two lists and of the plane and its face. The list is the part's own
/// shape here: a sketch beside that is read, with its plane.
#[test]
fn a_used_face_does_not_hide_its_plane_among_construction_geometry() {
    let plain = block();
    for text in [renumbered(&plain), plain] {
        let ex = exchange(&text);
        let mut faces = ex.instances().filter(|(_, e)| e.name() == "ADVANCED_FACE");
        let (face, e) = faces.next().unwrap();
        let plane = e.params()[2].as_ref_id().unwrap();
        let shape = the(&ex, "ADVANCED_BREP_SHAPE_REPRESENTATION");
        let context = ex.get(shape).unwrap().params()[2].as_ref_id().unwrap();
        let part = the(&ex, "PRODUCT_DEFINITION_SHAPE");
        for (sketch, other) in [(10_001, 10_002), (10_002, 10_001)] {
            // One that is the part's own shape is not read as construction geometry.
            let sketch = format!(
                "#{sketch}=CONSTRUCTIVE_GEOMETRY_REPRESENTATION('',(#{plane}),#{context});
#10003=SHAPE_DEFINITION_REPRESENTATION(#{part},#{sketch});"
            );
            let alone = ("construction geometry", 1, plane);
            for (record, expected) in [
                (String::new(), vec![alone]),
                (
                    format!("#{other}=SHAPE_REPRESENTATION('',(#{face}),#{context});"),
                    vec![alone],
                ),
                (
                    format!("#{other}=GEOMETRIC_SET('',(#{face}));"),
                    vec![alone, ("geometric sets", 1, other)],
                ),
            ] {
                let got = report(&with(&text, &format!("{sketch}\n{record}")));
                assert_eq!(groups(&got), expected, "{sketch} {record}");
            }
        }
    }
}

/// The two-dimensional wireframe representation is a shape representation, though its name
/// does not end as the others' do: the curves it lists are free curves.
#[test]
fn a_curve_of_a_2d_wireframe_is_a_free_curve() {
    let records = "#30=CARTESIAN_POINT('',(0.,0.));
#31=CARTESIAN_POINT('',(9.,0.));
#32=POLYLINE('',(#30,#31));
#33=(GEOMETRIC_REPRESENTATION_CONTEXT(2)GLOBAL_UNIT_ASSIGNED_CONTEXT((#10,#11,#12))REPRESENTATION_CONTEXT('',''));
#34=GEOMETRICALLY_BOUNDED_2D_WIREFRAME_REPRESENTATION('',(#32),#33);";
    assert_eq!(groups(&report(&part("#18", records))), [("curves", 1, 32)]);
}

/// Each kind of occurrence the product read takes is used: the part it places is there.
#[test]
fn an_occurrence_that_places_a_part_is_used() {
    for kind in ["ASSEMBLY_COMPONENT_USAGE", "NEXT_ASSEMBLY_USAGE_OCCURRENCE"] {
        let records = format!(
            "#30=PRODUCT('child','child','',(#3));
#31=PRODUCT_DEFINITION_FORMATION('','',#30);
#32=PRODUCT_DEFINITION('design','',#31,#4);
#33={kind}('1','child','',#7,#32,$);"
        );
        let got = read(&exchange(&part("#18", &records)), &ReadOptions::default()).unwrap();
        assert_eq!(groups(&got.report), [], "{kind}");
        let children = got.products.instances.iter().filter(|i| i.parent.is_some());
        assert_eq!(children.count(), 1, "{kind}");
    }
}

/// Kinds without a group are given by name, in the order of their first record, at most
/// [`MAX_UNUSED`] of them, and past that the totals; the named groups come first.
#[test]
fn a_hundred_groups_are_named_and_then_a_total() {
    assert_eq!(MAX_UNUSED, 100);
    // Two records of each kind, the later kinds first by name.
    let of = |kinds: u64| -> String {
        let line = |i| format!("#{}=ODD_THING_{}('');\n", 1000 + i, 900 - i % kinds);
        (0..2 * kinds).map(line).collect()
    };
    let named = |i: u64| (format!("ODD_THING_{}", 900 - i), 2, 1000 + i);
    let same = |got: &[(&str, usize, u64)], want: Vec<(String, usize, u64)>| {
        let want: Vec<_> = want.iter().map(|(n, c, f)| (n.as_str(), *c, *f)).collect();
        assert_eq!(got, want);
    };
    let in_all = |r: &ImportReport| -> Vec<ImportWarning> {
        let total = |w: &&ImportWarning| matches!(w, ImportWarning::UnusedInAll { .. });
        r.warnings.iter().filter(total).cloned().collect()
    };
    let at_the_cap = report(&part("#18", &of(100)));
    same(&groups(&at_the_cap), (0..100).map(named).collect());
    assert_eq!(in_all(&at_the_cap), []);

    let past = report(&part("#18", &of(101)));
    same(&groups(&past), (0..100).map(named).collect());
    let total = ImportWarning::UnusedInAll {
        groups: 101,
        records: 202,
    };
    assert_eq!(in_all(&past), core::slice::from_ref(&total));
    assert_eq!(past.warnings.last(), Some(&total));
    assert_eq!(
        total.to_string(),
        "not used in all: 101 kinds of content, 202 record(s)"
    );

    let callout = format!("{}#5000=DRAUGHTING_CALLOUT('',());", of(100));
    let with_a_group = report(&part("#18", &callout));
    let mut want: Vec<_> = (0..99).map(named).collect();
    want.insert(0, ("drawn annotations".to_owned(), 1, 5000));
    same(&groups(&with_a_group), want);
    assert_eq!(in_all(&with_a_group).len(), 1);
}

/// A callout, its annotations, their curves and tessellated sets, and an unknown kind among
/// them, are one drawn annotation, whichever stands first in the file, with the symbol it
/// places; a second one beside it is counted, as is a loose curve set.
#[test]
fn a_record_counts_as_the_outermost_thing_it_belongs_to() {
    let records = "#30=POLYLINE('',(#15,#16));
#31=GEOMETRIC_CURVE_SET('',(#30));
#32=ANNOTATION_CURVE_OCCURRENCE('',(#33),#31);
#33=PRESENTATION_STYLE_ASSIGNMENT((#34));
#34=CURVE_STYLE('',#35,POSITIVE_LENGTH_MEASURE(0.1),#36);
#35=DRAUGHTING_PRE_DEFINED_CURVE_FONT('continuous');
#36=COLOUR_RGB('',0.,0.,0.);
#40=DRAUGHTING_CALLOUT('',(#32,#41,#44,#45));
#41=(GEOMETRIC_REPRESENTATION_ITEM()REPOSITIONED_TESSELLATED_ITEM(#18)REPRESENTATION_ITEM('')TESSELLATED_GEOMETRIC_SET((#42))TESSELLATED_ITEM());
#42=TESSELLATED_CURVE_SET('',#43,((1,2)));
#43=COORDINATES_LIST('',2,((0.,0.,0.),(1.,0.,0.)));
#44=ODD_MARK('',#30);
#45=ANNOTATION_SYMBOL_OCCURRENCE('',(#33),#46);
#46=ANNOTATION_SYMBOL('',#47,#18);
#47=SYMBOL_REPRESENTATION_MAP(#18,#48);
#48=DRAUGHTING_SYMBOL_REPRESENTATION('',(#49),#14);
#49=ANNOTATION_TEXT_OCCURRENCE('',(#33),#50);
#50=TEXT_LITERAL('A',#18,'left',.RIGHT.,#51);
#51=DRAUGHTING_PRE_DEFINED_TEXT_FONT('ISO 3098');
#60=DRAUGHTING_CALLOUT('',(#61));
#61=TESSELLATED_ANNOTATION_OCCURRENCE('',(#33),#62);
#62=(GEOMETRIC_REPRESENTATION_ITEM()REPRESENTATION_ITEM('')TESSELLATED_GEOMETRIC_SET(())TESSELLATED_ITEM());
#63=ANNOTATION_PLANE('',(#33),#18,(#40,#60));
#64=DRAUGHTING_MODEL('',(#40,#60,#63),#14);
#65=GEOMETRIC_CURVE_SET('',(#30));";
    assert_eq!(
        groups(&report(&part("#18", records))),
        [("drawn annotations", 2, 40), ("curves", 1, 65)]
    );
}

/// What a representation lists by itself counts with the outermost record that holds it, of
/// whatever group, through the geometry between them, wherever the holder stands in the file.
#[test]
fn a_listed_curve_counts_with_what_holds_it() {
    let line = "#30=POLYLINE('',(#15,#16));";
    let trimmed = "#31=TRIMMED_CURVE('',#30,(#15),(#16),.T.,.CARTESIAN.);";
    let chain = format!(
        "{line}\n{trimmed}
#32=COMPOSITE_CURVE_SEGMENT(.CONTINUOUS.,.T.,#31);
#33=COMPOSITE_CURVE('',(#32),.F.);"
    );
    let set = |id: u64, of: u64| format!("#{id}=GEOMETRIC_CURVE_SET('',(#{of}));");
    let drawn = |id: u64, of: u64| format!("#{id}=ANNOTATION_CURVE_OCCURRENCE('',(),#{of});");
    let callout = "#41=DRAUGHTING_CALLOUT('',(#40));";
    for (items, records, group) in [
        // The callout, its annotation, the curve set, the curve; then without the set.
        (
            "#18,#30",
            format!("{line}\n{}\n{}\n{callout}", set(31, 30), drawn(40, 31)),
            ("drawn annotations", 1, 41),
        ),
        (
            "#18,#30",
            format!("{line}\n{}\n{}\n{callout}", set(42, 30), drawn(40, 42)),
            ("drawn annotations", 1, 41),
        ),
        (
            "#18,#30",
            format!("{line}\n{}", drawn(29, 30)),
            ("drawn annotations", 1, 29),
        ),
        // The set and its curve, both listed.
        (
            "#18,#30,#31",
            format!("{line}\n{}\n{}", set(31, 30), drawn(40, 31)),
            ("drawn annotations", 1, 40),
        ),
        // A curve made of the listed one, listed itself or in a set.
        ("#30,#33", chain.clone(), ("curves", 1, 33)),
        ("#30,#31,#33", chain.clone(), ("curves", 1, 33)),
        (
            "#18,#30",
            format!("{chain}\n{}", set(34, 33)),
            ("curves", 1, 34),
        ),
        // The curve a curve on a surface is in the surface's parameters.
        (
            "#30,#33",
            format!(
                "{line}\n#31=PLANE('',#18);
#32=DEFINITIONAL_REPRESENTATION('',(#30),#14);
#33=PCURVE('',#31,#32);"
            ),
            ("curves", 1, 33),
        ),
    ] {
        assert_eq!(
            groups(&report(&beside(items, &records))),
            [group],
            "{records}"
        );
    }
}

/// A curve listed by itself that a construction sketch holds is read with the sketch.
#[test]
fn a_listed_curve_of_a_construction_sketch_is_read() {
    let records = "#30=POLYLINE('',(#15,#16));
#31=GEOMETRIC_CURVE_SET('',(#30));
#32=CONSTRUCTIVE_GEOMETRY_REPRESENTATION('',(#31),#14);";
    assert_eq!(groups(&report(&part("#18,#30", records))), []);
}

/// The construction geometry `items`, in a sketch #50 that is not read: the part maps it by its
/// item #101, through more representations than are followed.
fn too_deep(items: &str) -> String {
    let maps: String = (0..=MAX_ASSEMBLY_DEPTH)
        .map(|k| {
            let [item, map, rep] = [101, 102, 103].map(|id| id + 3 * k);
            let next = rep + 1;
            let source = if k < MAX_ASSEMBLY_DEPTH { rep } else { 50 };
            format!(
                "#{item}=MAPPED_ITEM('',#{map},#18);
#{map}=REPRESENTATION_MAP(#18,#{source});
#{rep}=SHAPE_REPRESENTATION('',(#{next}),#14);\n"
            )
        })
        .collect();
    format!(
        "#50=CONSTRUCTIVE_GEOMETRY_REPRESENTATION('',({items}),#14);
{maps}"
    )
}

/// Geometry and topology hold whatever they refer to (ISO 10303-42), link by link: each item
/// #40 reaches the others its construction geometry lists beside it only through the records
/// written with it, and all of them are one. Where the construction geometry is read, it takes
/// what the part lists by itself with it.
#[test]
fn a_listed_item_holds_all_it_is_made_of() {
    // A point, a direction, a curve and a surface to be held, a vertex and an edge to hold by.
    const PARTS: &str = "#19=CARTESIAN_POINT('',(4.,5.,6.));
#30=CARTESIAN_POINT('',(1.,2.,3.));
#31=DIRECTION('',(0.,0.,1.));
#32=POLYLINE('',(#15,#16));
#33=PLANE('',#18);
#34=VERTEX_POINT('',#30);
#35=EDGE_CURVE('',#34,#34,#32,.T.);";
    for (listed, records) in [
        // Edges, their vertices and the points these stand on.
        ("#30,#32", "#40=EDGE_CURVE('',#34,#34,#32,.T.);"),
        ("#30", "#40=EDGE('',#34,#34);"),
        ("#30,#32", "#40=ORIENTED_EDGE('',*,*,#35,.F.);"),
        ("#30,#32", "#40=SEAM_EDGE('',*,*,#35,.F.,$);"),
        ("#30,#32", "#40=SUBEDGE('',#34,#34,#35);"),
        (
            "#32",
            "#40=EDGE('',#41,#41);
#41=VERTEX_POINT('',#42);
#42=POINT_ON_CURVE('',#32,0.);",
        ),
        (
            "#33",
            "#40=EDGE('',#41,#41);
#41=VERTEX_POINT('',#42);
#42=POINT_ON_SURFACE('',#33,0.,0.);",
        ),
        (
            "#17,#30,#31",
            "#40=EDGE('',#41,#41);
#41=VERTEX_POINT('',#42);
#42=POINT_REPLICA('',#17,#43);
#43=CARTESIAN_TRANSFORMATION_OPERATOR_3D('','',#31,$,#30,1.,$);",
        ),
        (
            "#32,#33",
            "#40=EDGE('',#41,#41);
#41=VERTEX_POINT('',#42);
#42=DEGENERATE_PCURVE('',#33,#43);
#43=DEFINITIONAL_REPRESENTATION('',(#32),#14);",
        ),
        (
            "#30,#32,#33",
            "#40=EDGE('',#41,#41);
#41=VERTEX_POINT('',#42);
#42=EVALUATED_DEGENERATE_PCURVE('',#33,#43,#30);
#43=DEFINITIONAL_REPRESENTATION('',(#32),#14);",
        ),
        // Paths, loops and sets of edges.
        ("#30,#32", "#40=PATH('',(#35));"),
        ("#30,#32", "#40=OPEN_PATH('',(#35));"),
        (
            "#30,#32",
            "#40=ORIENTED_PATH('',*,#41,.T.);\n#41=PATH('',(#35));",
        ),
        ("#30,#32", "#40=EDGE_LOOP('',(#35));"),
        ("#30,#32", "#40=CONNECTED_EDGE_SET('',(#35));"),
        ("#30", "#40=VERTEX_LOOP('',#34);"),
        ("#30", "#40=POLY_LOOP('',(#30,#15,#16));"),
        // Faces, their bounds and shells.
        (
            "#30,#32,#33",
            "#40=ADVANCED_FACE('',(#41),#33,.T.);
#41=FACE_OUTER_BOUND('',#42,.T.);
#42=EDGE_LOOP('',(#35));",
        ),
        (
            "#30,#33",
            "#40=FACE_SURFACE('',(#41),#33,.T.);
#41=FACE_BOUND('',#42,.T.);
#42=VERTEX_LOOP('',#34);",
        ),
        (
            "#30",
            "#40=FACE('',(#41));
#41=FACE_BOUND('',#42,.T.);
#42=POLY_LOOP('',(#30,#15,#16));",
        ),
        (
            "#33",
            "#40=ORIENTED_FACE('',*,#41,.T.);\n#41=FACE_SURFACE('',(),#33,.T.);",
        ),
        (
            "#33",
            "#40=OPEN_SHELL('',(#41));\n#41=FACE_SURFACE('',(),#33,.T.);",
        ),
        (
            "#33",
            "#40=CLOSED_SHELL('',(#41));\n#41=FACE_SURFACE('',(),#33,.T.);",
        ),
        (
            "#33",
            "#40=CONNECTED_FACE_SET('',(#41));\n#41=FACE_SURFACE('',(),#33,.T.);",
        ),
        (
            "#33",
            "#40=ORIENTED_OPEN_SHELL('',*,#41,.T.);
#41=OPEN_SHELL('',(#42));
#42=FACE_SURFACE('',(),#33,.T.);",
        ),
        (
            "#33",
            "#40=ORIENTED_CLOSED_SHELL('',*,#41,.T.);
#41=CLOSED_SHELL('',(#42));
#42=FACE_SURFACE('',(),#33,.T.);",
        ),
        // Curves, their directions, placements, segments and trims.
        ("#30,#31", "#40=LINE('',#30,#41);\n#41=VECTOR('',#31,1.);"),
        (
            "#30,#31",
            "#40=CIRCLE('',#41,1.);\n#41=AXIS2_PLACEMENT_2D('',#30,#31);",
        ),
        (
            "#30,#31",
            "#40=ELLIPSE('',#41,2.,1.);\n#41=AXIS2_PLACEMENT_3D('',#30,#31,$);",
        ),
        (
            "#30",
            "#40=B_SPLINE_CURVE_WITH_KNOTS('',1,(#30,#15),.UNSPECIFIED.,.F.,.F.,(2,2),(0.,1.),.UNSPECIFIED.);",
        ),
        (
            "#30,#32",
            "#40=TRIMMED_CURVE('',#32,(#30,PARAMETER_VALUE(0.)),(#16),.T.,.CARTESIAN.);",
        ),
        (
            "#32",
            "#40=COMPOSITE_CURVE('',(#41),.F.);
#41=COMPOSITE_CURVE_SEGMENT(.CONTINUOUS.,.T.,#32);",
        ),
        (
            "#32",
            "#40=COMPOSITE_CURVE('',(#41),.F.);
#41=REPARAMETRISED_COMPOSITE_CURVE_SEGMENT(.CONTINUOUS.,.T.,#32,1.);",
        ),
        ("#31,#32", "#40=OFFSET_CURVE_3D('',#32,1.,.F.,#31);"),
        (
            "#30,#32",
            "#40=CURVE_REPLICA('',#32,#41);
#41=CARTESIAN_TRANSFORMATION_OPERATOR_2D('','',$,$,#30,1.);",
        ),
        (
            "#30,#31,#32,#33",
            "#40=SURFACE_CURVE('',#41,(#42),.CURVE_3D.);
#41=LINE('',#30,#43);
#42=PCURVE('',#33,#44);
#43=VECTOR('',#31,1.);
#44=DEFINITIONAL_REPRESENTATION('',(#32),#14);",
        ),
        // Surfaces, their placements, axes, boundaries and patches.
        (
            "#30,#31",
            "#40=PLANE('',#41);\n#41=AXIS2_PLACEMENT_3D('',#30,#31,$);",
        ),
        (
            "#30,#31",
            "#40=CYLINDRICAL_SURFACE('',#41,1.);\n#41=AXIS2_PLACEMENT_3D('',#30,$,#31);",
        ),
        (
            "#31,#32",
            "#40=SURFACE_OF_LINEAR_EXTRUSION('',#32,#41);\n#41=VECTOR('',#31,1.);",
        ),
        (
            "#30,#31,#32",
            "#40=SURFACE_OF_REVOLUTION('',#32,#41);\n#41=AXIS1_PLACEMENT('',#30,#31);",
        ),
        ("#33", "#40=OFFSET_SURFACE('',#33,1.,.F.);"),
        (
            "#33",
            "#40=RECTANGULAR_TRIMMED_SURFACE('',#33,0.,1.,0.,1.,.T.,.T.);",
        ),
        (
            "#33",
            "#40=RECTANGULAR_COMPOSITE_SURFACE('',((#41)));
#41=SURFACE_PATCH(#33,.CONTINUOUS.,.CONTINUOUS.,.T.,.T.);",
        ),
        (
            "#32,#33",
            "#40=CURVE_BOUNDED_SURFACE('',#33,(#41),.F.);
#41=OUTER_BOUNDARY_CURVE('',(#42),.F.);
#42=COMPOSITE_CURVE_SEGMENT(.CONTINUOUS.,.T.,#32);",
        ),
        (
            "#30,#31,#33",
            "#40=SURFACE_REPLICA('',#33,#41);
#41=CARTESIAN_TRANSFORMATION_OPERATOR_3D_NON_UNIFORM('','',$,$,#30,1.,#31,2.,3.);",
        ),
        // A mapped item, its origin and its target.
        (
            "#30,#31,#32",
            "#40=MAPPED_ITEM('',#41,#44);
#41=REPRESENTATION_MAP(#42,#43);
#42=PLACEMENT('',#30);
#43=SHAPE_REPRESENTATION('',(#32),#14);
#44=CARTESIAN_TRANSFORMATION_OPERATOR('','',#31,$,#15,1.);",
        ),
    ] {
        let group = |listed: &str| {
            let records = format!("{PARTS}\n{records}\n{}", too_deep(listed));
            let got = report(&part("#18,#101", &records));
            let [(what, count, first)] = groups(&got)[..] else {
                panic!("{records}");
            };
            assert_eq!(what, "construction geometry", "{records}");
            (count, first)
        };
        assert_eq!(
            group(&format!("#40,{listed}")),
            (1, 40),
            "{listed} of {records}"
        );
        // A point that is not its own is one beside it.
        assert_eq!(group(&format!("#40,#19,{listed}")), (2, 19), "{records}");
        // Nothing says where a bare `PLACEMENT` places, so that mapped item is left out.
        if records.contains("MAPPED_ITEM") {
            continue;
        }
        let sketch =
            format!("{PARTS}\n{records}\n#50=CONSTRUCTIVE_GEOMETRY_REPRESENTATION('',(#40),#14);");
        let got = report(&part(&format!("#18,{listed}"), &sketch));
        assert_eq!(groups(&got), [], "{listed} of {records}");
    }
}

/// The frame of a view and of a symbol are theirs, down to the points.
#[test]
fn a_view_and_a_symbol_hold_their_frames() {
    for (group, records) in [
        (
            "saved views",
            "#40=CAMERA_MODEL_D3('',#18,#41);
#41=VIEW_VOLUME(.PARALLEL.,#30,1.,1.,.F.,2.,.F.,.F.,#42);
#42=PLANAR_BOX('',1.,1.,#43);
#43=AXIS2_PLACEMENT_3D('',#31,$,$);",
        ),
        (
            "drawn annotations",
            "#40=DEFINED_SYMBOL('',#41,#42);
#41=PRE_DEFINED_SYMBOL('arrow');
#42=SYMBOL_TARGET('',#43,1.,1.);
#43=AXIS2_PLACEMENT_3D('',#30,#31,$);",
        ),
    ] {
        let records = format!(
            "#30=CARTESIAN_POINT('',(1.,2.,3.));
#31=CARTESIAN_POINT('',(4.,5.,6.));
{records}
{}",
            too_deep("#30,#31")
        );
        let got = report(&part("#18,#101", &records));
        assert_eq!(groups(&got), [(group, 1, 40)]);
    }
}

/// A tessellated face does not hold the exact one it stands for, only its own kind and its
/// coordinates, and one placed anew its placement.
#[test]
fn a_tessellated_item_does_not_hide_the_exact_one() {
    let records = "#30=PLANE('',#18);
#40=TESSELLATED_SHELL('',(#41),$);
#41=TRIANGULATED_FACE('',#42,3,((0.,0.,1.)),#30,(),((1,2,3)));
#42=COORDINATES_LIST('',3,((0.,0.,0.),(1.,0.,0.),(0.,1.,0.)));";
    assert_eq!(
        groups(&report(&part("#18,#30", records))),
        [("surfaces", 1, 30), ("tessellated shapes", 1, 40)]
    );
    // The coordinates, listed by themselves too, are the face's.
    let listed = format!("{records}\n#50=CONSTRUCTIVE_GEOMETRY_REPRESENTATION('',(#42),#14);");
    assert_eq!(
        groups(&report(&part("#18,#30", &listed))),
        [("surfaces", 1, 30), ("tessellated shapes", 1, 40)]
    );
    let placed = "#30=CARTESIAN_POINT('',(1.,2.,3.));
#40=(GEOMETRIC_REPRESENTATION_ITEM()REPOSITIONED_TESSELLATED_ITEM(#41)REPRESENTATION_ITEM('')TESSELLATED_GEOMETRIC_SET(())TESSELLATED_ITEM());
#41=AXIS2_PLACEMENT_3D('',#30,$,$);";
    // The set holds the point of its placement, also where a sketch lists it: one record.
    let placed = format!("{placed}\n{}", too_deep("#30"));
    assert_eq!(
        groups(&report(&part("#18,#101", &placed))),
        [("tessellated shapes", 1, 40)]
    );
    // One that the part's shape lists is read (row PF8841), and is no unused record that the point
    // could count with: what is listed as construction geometry is reported, used or not.
    assert_eq!(
        groups(&report(&part("#18,#40,#101", &placed))),
        [("construction geometry", 1, 30)]
    );
}

/// What stands in a representation that is only there to be placed counts with the item that
/// places it. One a product or another representation has as well is a shape of its own, and
/// what it lists counts for itself. What a construction sketch places is read with the sketch.
#[test]
fn what_a_mapped_item_places_counts_with_it() {
    let mapped = |source: &str, holder: &str| {
        format!(
            "#30=POLYLINE('',(#15,#16));
#31={source}('',(#18,#30),#14);
#32=REPRESENTATION_MAP(#18,#31);
#33=MAPPED_ITEM('',#32,#18);
#34={holder};"
        )
    };
    let [listed, sketched] = [
        "SHAPE_REPRESENTATION",
        "CONSTRUCTIVE_GEOMETRY_REPRESENTATION",
    ];
    let callout = "DRAUGHTING_CALLOUT('',(#33))";
    let (shape, sketch) = (mapped(listed, callout), mapped(sketched, callout));
    let one = ("drawn annotations", 1, 34);
    // Mapped again: the polyline by the map #32, that by #36.
    let twice = shape.replace("(#33)", "(#37)")
        + "\n#35=SHAPE_REPRESENTATION('',(#33),#14);
#36=REPRESENTATION_MAP(#18,#35);
#37=MAPPED_ITEM('',#36,#18);";
    // A representation that places itself.
    let ring = shape.replace("(#18,#30)", "(#18,#30,#33)");
    for (records, group) in [(&shape, one), (&sketch, one), (&twice, one), (&ring, one)] {
        let got = report(&part("#18", records));
        assert_eq!(groups(&got), [group], "{records}");
    }

    for source in [listed, sketched] {
        let records = mapped(source, "CONSTRUCTIVE_GEOMETRY_REPRESENTATION('',(#33),#14)");
        assert_eq!(groups(&report(&part("#18", &records))), [], "{records}");
    }

    // Placed by the part itself: the polyline is read, and no unused item holds a surface.
    let polyline = "POLYLINE('',(#15,#16))";
    let surface = shape.replace(polyline, "PLANE('',#18)");
    for (shape, groups_of) in [(&shape, vec![]), (&surface, vec![("surfaces", 1, 30)])] {
        let (records, _) = shape.rsplit_once('\n').unwrap();
        let placed = report(&part("#18,#33", records));
        assert_eq!(groups(&placed), groups_of);
    }

    for link in [
        "#35=SHAPE_REPRESENTATION_RELATIONSHIP('','',#20,#31);",
        "#35=(REPRESENTATION_RELATIONSHIP('','',#31,#20)SHAPE_REPRESENTATION_RELATIONSHIP());",
        "#35=SHAPE_DEFINITION_REPRESENTATION(#8,#31);",
    ] {
        let own = report(&part("#18", &format!("{surface}\n{link}")));
        assert_eq!(groups(&own), [("surfaces", 1, 30), one], "{link}");
        let own = report(&part("#18", &format!("{shape}\n{link}")));
        assert_eq!(groups(&own), [one], "{link}");
    }
    let own = format!("{sketch}\n#35=SHAPE_DEFINITION_REPRESENTATION(#8,#31);");
    let own = report(&part("#18", &own));
    assert_eq!(groups(&own), [one]);
    let own = format!("{sketch}\n#35=SHAPE_DEFINITION_REPRESENTATION(#8,#31);");
    let own = report(&part("#18", &own.replace(polyline, "PLANE('',#18)")));
    assert_eq!(groups(&own), [("construction geometry", 1, 30), one]);
}

/// A sketch reads the point it maps, and the mesh beside the point is read as a mesh: neither is
/// reported.
#[test]
fn a_mesh_a_sketch_maps_beside_a_point_is_read() {
    let records = "#30=CARTESIAN_POINT('',(1.,2.,3.));
#31=SHAPE_REPRESENTATION('',(#30,#40),#14);
#32=REPRESENTATION_MAP(#18,#31);
#33=MAPPED_ITEM('',#32,#18);
#34=CONSTRUCTIVE_GEOMETRY_REPRESENTATION('',(#33),#14);
#35=CONSTRUCTIVE_GEOMETRY_REPRESENTATION_RELATIONSHIP('','',#20,#34);
#40=COMPLEX_TRIANGULATED_SURFACE_SET('',#41,3,(),(),((1,2,3)),());
#41=COORDINATES_LIST('',3,((0.,0.,0.),(1.,0.,0.),(0.,1.,0.)));";
    let got = read(&exchange(&part("#18", records)), &ReadOptions::default()).unwrap();
    let listed = got.products.construction.iter().map(|i| i.entity);
    assert_eq!(listed.collect::<Vec<_>>(), [30, 40]);
    let meshes = got.meshes.iter().map(|m| m.entity);
    assert_eq!(meshes.collect::<Vec<_>>(), [40]);
    assert_eq!(groups(&got.report), []);
}

/// Records that name or point at others do not hide them: an identifier its callout, an
/// unknown kind the view it refers to.
#[test]
fn what_only_points_at_a_record_does_not_hide_it() {
    let records = "#30=ID_ATTRIBUTE('a',#31);
#31=DRAUGHTING_CALLOUT('',());
#32=ODD_LINK(#33);
#33=CAMERA_MODEL_D3('view',#18,#34);
#34=VIEW_VOLUME(.PARALLEL.,#15,1.,1.,.F.,1.,.F.,.F.,#35);
#35=PLANAR_BOX('',1.,1.,#18);";
    assert_eq!(
        groups(&report(&part("#18", records))),
        [
            ("drawn annotations", 1, 31),
            ("saved views", 1, 33),
            ("names and identifiers", 1, 30),
            ("ODD_LINK", 1, 32),
        ]
    );
}

/// Content a user has a word for is given under it, one record of each: the areas scx#427 lists,
/// and the links that say something of their own, which are no longer silent for their ending.
#[test]
fn what_a_user_has_a_word_for_is_given_under_it() {
    for (record, group) in [
        (
            "POINT_CLOUD_DATASET('',((0.,0.,0.)))",
            "point clouds and scans",
        ),
        (
            "DATA_QUALITY_INSPECTION_RESULT('','',#8,#8)",
            "shape quality reports",
        ),
        (
            "COAXIAL_ASSEMBLY_CONSTRAINT('',$,#7,#7,#18,#18)",
            "assembly constraints",
        ),
        (
            "MATED_PART_RELATIONSHIP('','','',#7,#7)",
            "assembly constraints",
        ),
        ("ASSEMBLY_JOINT('','',#8,.T.)", "joints and bonds"),
        (
            "PROMISSORY_USAGE_OCCURRENCE('','','',#7,#7,$)",
            "other uses of parts",
        ),
        (
            "NEUTRAL_SKETCH_REPRESENTATION('',(#15),#14)",
            "sketches, parameters and construction steps",
        ),
        ("HARNESS_SEGMENT('','',#8,.T.)", "wiring harness"),
        (
            "ADDITIVE_MANUFACTURING_SETUP('','',#6,#4)",
            "additive manufacturing setup",
        ),
        ("PROCESS_PLAN('','','',$)", "process plans and tasks"),
        ("REQUIREMENT_ASSIGNMENT(#8,$)", "requirements and evidence"),
        (
            "PRODUCT_AS_PLANNED('','',#5)",
            "as-built parts, states and observations",
        ),
        (
            "INTERFACE_CONNECTOR_OCCURRENCE('','',#6,#4)",
            "breakdowns and interfaces",
        ),
        (
            "EXTERNALLY_DEFINED_CLASS('','',$,#8)",
            "classes and collections",
        ),
        (
            "INFORMATION_USAGE_RIGHT('','','',$)",
            "usage rights, retention and rules",
        ),
        (
            "RISK_LEVEL('','','',$)",
            "risks, experience and qualifications",
        ),
        (
            "NO_SPLICE_AREA('','',#8,.T.)",
            "ply areas with a rule of their own",
        ),
        (
            "PRODUCT_MATERIAL_COMPOSITION_RELATIONSHIP('','','',#7,#7,'',(),'')",
            "material properties",
        ),
        (
            "HARDNESS_REPRESENTATION('',(#15),#14)",
            "surface texture and hardness",
        ),
        (
            "MOMENTS_OF_INERTIA_REPRESENTATION('',(#15),#14)",
            "stated moments of inertia",
        ),
        (
            "DESIGN_MAKE_FROM_RELATIONSHIP('','','',#7,#7)",
            "product configurations",
        ),
    ] {
        assert_eq!(
            groups(&report(&part("#18", &format!("#30={record};")))),
            [(group, 1, 30)],
            "{record}"
        );
    }
}

/// The number a customer has for a part and a date a part has are its own content: both links say
/// it themselves. The version of a document goes with the document, which is one entry.
#[test]
fn an_identifier_or_a_date_of_a_part_is_reported() {
    let role = "#30=IDENTIFICATION_ROLE('alias',$);";
    for (records, group) in [
        (
            "#31=APPLIED_IDENTIFICATION_ASSIGNMENT('4711',#30,(#5));",
            "names and identifiers",
        ),
        (
            "#31=APPLIED_EXTERNAL_IDENTIFICATION_ASSIGNMENT('4711',#30,#32,(#5,#33));
#32=EXTERNAL_SOURCE(IDENTIFIER('a customer'));
#33=DOCUMENT_FILE('a.pdf','','',#34,'',$);
#34=DOCUMENT_TYPE('');",
            "names and identifiers",
        ),
        (
            "#31=APPLIED_DATE_ASSIGNMENT(#32,#33,(#5));
#32=CALENDAR_DATE(2026,1,2);
#33=DATE_ROLE('release');",
            "administrative data",
        ),
    ] {
        let report = report(&part("#18", &format!("{role}{records}")));
        assert!(groups(&report).contains(&(group, 1, 31)), "{records}");
    }
    let records = "#31=APPLIED_IDENTIFICATION_ASSIGNMENT('2',#30,(#33));
#33=DOCUMENT_FILE('a.pdf','','',#34,'',$);
#34=DOCUMENT_TYPE('');";
    assert_eq!(
        groups(&report(&part("#18", &format!("{role}{records}")))),
        [("documents", 1, 33)]
    );
}

/// The other surfaces a boundary representation of mixed exact and tessellated faces names for
/// them have no reader: the representation is one entry, with all its assignments.
#[test]
fn a_hybrid_shape_is_one_surface_model() {
    let records = "#30=HYBRID_BREP_SHAPE_REPRESENTATION('',(#31,#32),#14,$,#20);
#31=HYBRID_BREP_VERTEX_ASSIGNMENT('',#33,(#15));
#32=HYBRID_BREP_VERTEX_ASSIGNMENT('',#33,(#16));
#33=VERTEX_POINT('',#15);";
    assert_eq!(
        groups(&report(&part("#18", records))),
        [("surface models", 1, 30)]
    );
}

/// A link of a group that holds its content holds only that group: what an effectivity, a change
/// or a supply is about is reported beside it, as a curve that no part has.
#[test]
fn an_assignment_does_not_hide_what_it_is_about() {
    let records = "#30=POLYLINE('',(#15,#16));
#31=EFFECTIVITY('from 10');
#32=APPLIED_EFFECTIVITY_ASSIGNMENT(#31,(#30,#33));
#33=REQUIREMENT_ASSIGNMENT(#8,$);
#34=CHANGE_GROUP('','');
#35=CURRENT_CHANGE_ELEMENT_ASSIGNMENT(#34,(#30));";
    assert_eq!(
        groups(&report(&beside("#30", records))),
        [
            ("curves", 1, 30),
            ("product configurations", 1, 32),
            ("administrative data", 1, 35),
            ("requirements and evidence", 1, 33),
        ]
    );
}

/// A link between what is read or reported by itself is silent; one of a kind AP242 does not have
/// is given by its name, whatever its name ends with.
#[test]
fn a_link_is_silent_by_its_name_and_not_by_its_ending() {
    let records = "#30=PRODUCT_DEFINITION_RELATIONSHIP('','','',#7,#7);
#31=PROPERTY_DEFINITION_RELATIONSHIP('','',#8,#8);
#32=ODD_ASSIGNMENT(#8);
#33=ODD_RELATIONSHIP('','',#7,#7);
#34=ODD_ROLE('');";
    assert_eq!(
        groups(&report(&part("#18", records))),
        [
            ("ODD_ASSIGNMENT", 1, 32),
            ("ODD_RELATIONSHIP", 1, 33),
            ("ODD_ROLE", 1, 34),
        ]
    );
}

/// What a quality report, a sketch's constraint or a group is about is reported beside it, and the
/// records of one formula or one report count once.
#[test]
fn a_record_about_others_holds_only_its_own_kind() {
    let records = "#30=POLYLINE('',(#15,#16));
#31=SHAPE_DATA_QUALITY_INSPECTION_INSTANCE_REPORT((#32),#30);
#32=SHAPE_DATA_QUALITY_INSPECTION_INSTANCE_REPORT_ITEM('',(#30),$,());
#33=PARALLEL_GEOMETRIC_CONSTRAINT('','',(#30),(#30));
#34=GROUP('screws','');
#35=APPLIED_GROUP_ASSIGNMENT(#34,(#30,#40));
#36=PLUS_EXPRESSION((#37,#39));
#37=MULT_EXPRESSION((#38,#39));
#38=REAL_NUMERIC_VARIABLE();
#39=REAL_LITERAL(2.);
#40=DRAUGHTING_CALLOUT('',());
#41=NAME_ASSIGNMENT('left');
#42=APPLIED_NAME_ASSIGNMENT('left',(#40));";
    assert_eq!(
        groups(&report(&beside("#30", records))),
        [
            ("drawn annotations", 1, 40),
            ("curves", 1, 30),
            ("names and identifiers", 2, 41),
            ("sketches, parameters and construction steps", 1, 33),
            ("shape quality reports", 1, 31),
            ("classes and collections", 1, 35),
            ("formulas", 1, 36),
        ]
    );
}

/// The colour and the visibility a file gives one placement of a part alone, which the read does
/// not give back, are reported; the ones of a part are read.
#[test]
fn the_look_of_one_placement_is_reported() {
    let records = "#30=COLOUR_RGB('',1.,0.,0.);
#31=FILL_AREA_STYLE_COLOUR('',#30);
#32=FILL_AREA_STYLE('',(#31));
#33=SURFACE_STYLE_FILL_AREA(#32);
#34=SURFACE_SIDE_STYLE('',(#33));
#35=SURFACE_STYLE_USAGE(.BOTH.,#34);
#36=PRESENTATION_STYLE_ASSIGNMENT((#35));
#37=STYLED_ITEM('',(#36),#18);
#38=OVER_RIDING_STYLED_ITEM('',(#36),#18,#37);
#39=INVISIBILITY((#37));
#40=CONTEXT_DEPENDENT_OVER_RIDING_STYLED_ITEM('',(#36),#18,#37,(#20));
#41=CONTEXT_DEPENDENT_INVISIBILITY((#37),#20);";
    assert_eq!(
        groups(&report(&part("#18", records))),
        [("colours and visibility of single placements", 2, 40)]
    );
}

/// A style for one context alone: its colour is read as the item's, for every context, so the
/// context is said to be left out. The same style without one is read whole.
#[test]
fn a_style_for_one_context_is_reported() {
    let style = |assignment: &str| {
        format!(
            "#30=COLOUR_RGB('',1.,0.,0.);
#31=FILL_AREA_STYLE_COLOUR('',#30);
#32=FILL_AREA_STYLE('',(#31));
#33=SURFACE_STYLE_FILL_AREA(#32);
#34=SURFACE_SIDE_STYLE('',(#33));
#35=SURFACE_STYLE_USAGE(.BOTH.,#34);
#36={assignment};
#37=STYLED_ITEM('',(#36),#18);"
        )
    };
    let by_context = style("PRESENTATION_STYLE_BY_CONTEXT((#35),#20)");
    assert_eq!(
        groups(&report(&part("#18", &by_context))),
        [("textures and other styles", 1, 36)]
    );
    let plain = style("PRESENTATION_STYLE_ASSIGNMENT((#35))");
    assert_eq!(groups(&report(&part("#18", &plain))), []);
}

/// A very long entity name is shortened in the text, with its length and first record, and stays
/// whole in the report: two of one beginning are two entries, of two texts.
#[test]
fn a_very_long_name_is_shortened_in_the_text_alone() {
    let [a, b] = ["A", "B"].map(|end| format!("ODD_{}{end}", "X".repeat(5000)));
    let records = format!("#30={a}('');\n#31={b}('');\n#32={b}('');");
    let report = report(&part("#18", &records));
    assert_eq!(groups(&report), [(&*a, 1, 30), (&*b, 2, 31)]);
    let said = |id: &str| {
        let texts = report.warnings.iter().map(ToString::to_string);
        texts.filter(|t| t.ends_with(id)).collect::<Vec<_>>()
    };
    let short = format!("ODD_{}", "X".repeat(96));
    for (count, id) in [(1, 30), (2, 31)] {
        assert_eq!(
            said(&format!("#{id}")),
            [format!(
                "not used: {short}... (a name of 5005 letters), {count} record(s), first #{id}"
            )]
        );
    }
}

/// Records that refer to one another in a ring, or to themselves, are still reported.
#[test]
fn a_ring_of_records_is_reported() {
    let records = "#30=DRAUGHTING_CALLOUT('',(#31));
#31=DRAUGHTING_CALLOUT('',(#32));
#32=DRAUGHTING_CALLOUT('',(#30));
#33=CAMERA_MODEL_D3('',#33,#33);
#34=GEOMETRIC_CURVE_SET('',(#35,#9999));
#35=GEOMETRIC_CURVE_SET('',(#34));";
    assert_eq!(
        groups(&report(&part("#18", records))),
        [
            ("drawn annotations", 1, 30),
            ("saved views", 1, 33),
            ("curves", 1, 34)
        ]
    );
}

/// A ring that something outside it holds belongs to that, wherever it stands in the file and
/// whichever of the ring's records it refers to; a holder further out holds both.
#[test]
fn a_ring_of_records_belongs_to_what_holds_it() {
    let ring = "#30=GEOMETRIC_CURVE_SET('',(#31));
#31=GEOMETRIC_CURVE_SET('',(#32));
#32=GEOMETRIC_CURVE_SET('',(#30));";
    for member in 30..=32 {
        for holder in [29, 33] {
            let one = format!("{ring}\n#{holder}=GEOMETRIC_CURVE_SET('',(#{member}));");
            assert_eq!(
                groups(&report(&part("#18", &one))),
                [("curves", 1, holder)],
                "#{holder} holds #{member}"
            );
            let two = format!("{one}\n#34=DRAUGHTING_CALLOUT('',(#{holder}));");
            assert_eq!(
                groups(&report(&part("#18", &two))),
                [("drawn annotations", 1, 34)],
                "#{holder} holds #{member}"
            );
        }
    }
    // Two holders of one ring count each, and a leaf they share with it hides neither.
    let shared = format!(
        "{ring}
#33=GEOMETRIC_CURVE_SET('',(#31,#36));
#34=GEOMETRIC_CURVE_SET('',(#32,#36));
#35=GEOMETRIC_CURVE_SET('',(#36));
#36=GEOMETRIC_CURVE_SET('',());"
    );
    assert_eq!(groups(&report(&part("#18", &shared))), [("curves", 3, 33)]);
}

/// What a constructive geometry representation lists is read as construction geometry
/// (`construction.rs`), and a curve set's curves with it: nothing of it is unused.
#[test]
fn construction_geometry_is_read() {
    let records = "#30=PLANE('datum plane',#18);
#31=POLYLINE('',(#15,#16));
#32=GEOMETRIC_CURVE_SET('sketch',(#31));
#33=CONSTRUCTIVE_GEOMETRY_REPRESENTATION('supplemental geometry',(#18,#30,#31,#32,#35),#14);
#34=CONSTRUCTIVE_GEOMETRY_REPRESENTATION_RELATIONSHIP('supplemental geometry','',#20,#33);
#35=CARTESIAN_POINT('datum point',(5.,5.,5.));";
    let got = read(&exchange(&part("#18", records)), &ReadOptions::default()).unwrap();
    assert_eq!(groups(&got.report), []);
    let listed = got.products.construction.iter().map(|i| i.entity);
    assert_eq!(listed.collect::<Vec<_>>(), [18, 30, 31, 32, 35]);
}

/// A part's file (#35), with all that is said of it, is one of its external files. Not used are a
/// file given to nothing (#37) and a printout (#38), which is no file.
#[test]
fn a_document_that_is_a_parts_file_is_used() {
    let records = "#34=DOCUMENT_TYPE('');
#35=DOCUMENT_FILE('drawing.pdf','','',#34,'',$);
#36=APPLIED_DOCUMENT_REFERENCE(#35,'',(#7));
#37=DOCUMENT_FILE('loose.pdf','','',#34,'',$);
#38=DOCUMENT_FILE('print','','',#34,'',$);
#39=DOCUMENT_REPRESENTATION_TYPE('physical',#38);
#40=APPLIED_DOCUMENT_REFERENCE(#38,'',(#7));
#41=EXTERNAL_SOURCE(IDENTIFIER('drawings/'));
#42=IDENTIFICATION_ROLE('external document id and location',$);
#43=APPLIED_EXTERNAL_IDENTIFICATION_ASSIGNMENT('drawing.pdf',#42,#41,(#35));
#44=IDENTIFICATION_ROLE('version',$);
#45=APPLIED_IDENTIFICATION_ASSIGNMENT('B',#44,(#35));
#46=PROPERTY_DEFINITION('document property','',#35);
#47=PROPERTY_DEFINITION_REPRESENTATION(#46,#48);
#48=REPRESENTATION('document format',(#49),#3);
#49=DESCRIPTIVE_REPRESENTATION_ITEM('data format','PDF');";
    assert_eq!(
        groups(&report(&part("#18", records))),
        [("documents", 2, 37)]
    );
}

/// The document of the dimensioning standard a part follows is read (`Pmi::standard`), of
/// whatever kind the document is.
#[test]
fn the_document_of_a_standard_is_used() {
    for document in [
        "DOCUMENT('ISO 1101','','',#30)",
        "DOCUMENT_FILE('ISO 1101','','',#30,'',$)",
        "DOCUMENT_WITH_CLASS('ISO 1101','','',#30,'')",
        "(CHARACTERIZED_OBJECT('','')DOCUMENT('ISO 1101','','',#30)DOCUMENT_FILE())",
    ] {
        let records = STANDARD.replace("DOCUMENT('ISO 1101','','',#30)", document);
        assert!(records.contains(document));
        assert_eq!(groups(&report(&part("#18", &records))), [], "{document}");
    }
}

/// A part's dimensioning standard as RP 4.1 §4 has it: the document #31 of the product #33,
/// applied to the context #35 of the product definition #7.
const STANDARD: &str = "#30=DOCUMENT_TYPE('configuration controlled document');
#31=DOCUMENT('ISO 1101','','',#30);
#32=DOCUMENT_PRODUCT_EQUIVALENCE('equivalence','',#31,#33);
#33=PRODUCT('ISO 1101','','',(#3));
#34=APPLIED_DOCUMENT_REFERENCE(#31,'',(#35));
#35=PRODUCT_DEFINITION_CONTEXT('',#1,'');
#36=PRODUCT_DEFINITION_CONTEXT_ROLE('additional context',$);
#37=PRODUCT_DEFINITION_CONTEXT_ASSOCIATION(#7,#35,#36);";

/// A number format or a type qualifier is used where a value, a limit or a deviation of a
/// dimension has it, and unused on anything else, as a tolerance's value: no record holds that.
#[test]
fn a_qualifier_is_used_where_a_dimension_has_it() {
    let measure = |id: u32, name: &str, qualifiers: &str| {
        format!(
            "#{id}=(LENGTH_MEASURE_WITH_UNIT()MEASURE_REPRESENTATION_ITEM()MEASURE_WITH_UNIT(LENGTH_MEASURE(5.),#900)QUALIFIED_REPRESENTATION_ITEM(({qualifiers}))REPRESENTATION_ITEM('{name}'));\n"
        )
    };
    let records = [
        "#900=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));\n".to_owned(),
        "#901=DIMENSIONAL_SIZE(#902,'diameter');\n#902=SHAPE_ASPECT('','',$,.T.);\n".to_owned(),
        "#903=DIMENSIONAL_CHARACTERISTIC_REPRESENTATION(#901,#904);\n".to_owned(),
        "#904=SHAPE_DIMENSION_REPRESENTATION('',(#905,#906),$);\n".to_owned(),
        measure(905, "nominal value", "#910,#911"),
        measure(906, "upper limit", "#912"),
        "#907=PLUS_MINUS_TOLERANCE(#908,#901);\n#908=TOLERANCE_VALUE(#909,#909);\n".to_owned(),
        "#909=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(0.1),#900);\n".to_owned(),
        "#910=VALUE_FORMAT_TYPE_QUALIFIER('NR2 1.1');\n".to_owned(),
        "#911=TYPE_QUALIFIER('maximum');\n".to_owned(),
        "#912=VALUE_FORMAT_TYPE_QUALIFIER('NR2 1.2');\n".to_owned(),
        "#913=VALUE_FORMAT_TYPE_QUALIFIER('NR2 0.3');\n".to_owned(),
        "#914=MEASURE_QUALIFICATION('','',#909,(#913));\n".to_owned(),
    ]
    .concat();
    let text = with(&block(), &records);
    assert_eq!(groups(&report(&text)), []);
    let toleranced = measure(920, "", "#921,#922")
        + "#921=VALUE_FORMAT_TYPE_QUALIFIER('NR2 0.2');\n#922=TYPE_QUALIFIER('maximum');";
    let text = with(&text, &toleranced);
    assert_eq!(
        groups(&report(&text)),
        [("dimension and tolerance details", 2, 921)]
    );
}

/// A document no standard is read from is not used: one of no product, of a product that is no
/// standard the read knows, applied to something else or to nothing, or of a context no product
/// definition has. Nor is a second standard of one part, as the read takes the first.
#[test]
fn a_document_no_standard_is_read_from_is_reported() {
    for (from, to) in [
        (
            "#32=DOCUMENT_PRODUCT_EQUIVALENCE('equivalence','',#31,#33);",
            "",
        ),
        ("PRODUCT('ISO 1101'", "PRODUCT('ISO 16792'"),
        // A longer text than a record keeps.
        (
            "PRODUCT('ISO 1101'",
            &format!("PRODUCT('{}'", "N".repeat(201)),
        ),
        ("(#31,'',(#35))", "(#31,'',(#7))"),
        ("#34=APPLIED_DOCUMENT_REFERENCE(#31,'',(#35));", ""),
        (
            "#37=PRODUCT_DEFINITION_CONTEXT_ASSOCIATION(#7,#35,#36);",
            "",
        ),
    ] {
        let records = STANDARD.replace(from, to);
        assert_ne!(records, STANDARD);
        assert_eq!(
            groups(&report(&part("#18", &records))),
            [("documents", 1, 31)],
            "{from}"
        );
    }
    let two = format!(
        "{STANDARD}
#38=DOCUMENT('ASME Y14.5-2009','','',#30);
#39=DOCUMENT_PRODUCT_EQUIVALENCE('equivalence','',#38,#40);
#40=PRODUCT_DEFINITION_FORMATION('ASME Y14.5-2009','',#41);
#41=PRODUCT('ASME Y14.5','','',(#3));
#42=APPLIED_DOCUMENT_REFERENCE(#38,'',(#35));"
    );
    assert_eq!(groups(&report(&part("#18", &two))), [("documents", 1, 38)]);
}

/// The general property of an association, and the group it is in, are the attribute reader's.
/// Reported are one that nothing associates and the group of a group, whose name it does not give.
#[test]
fn a_general_property_no_attribute_has_is_reported() {
    let records = "#30=GENERAL_PROPERTY('','colour',$);
#31=PROPERTY_DEFINITION('colour','',#7);
#32=GENERAL_PROPERTY_ASSOCIATION('','',#30,#31);
#33=GENERAL_PROPERTY('','finish',$);
#34=GENERAL_PROPERTY_RELATIONSHIP('decomposition','',#33,#30);
#35=GENERAL_PROPERTY('','surfaces',$);
#36=GENERAL_PROPERTY_RELATIONSHIP('decomposition','',#35,#33);
#37=GENERAL_PROPERTY('','supplier',$);
#38=DESCRIPTIVE_REPRESENTATION_ITEM('','red');
#39=REPRESENTATION('',(#38),#40);
#40=REPRESENTATION_CONTEXT('','');
#41=PROPERTY_DEFINITION_REPRESENTATION(#31,#39);";
    let text = part("#18", records);
    assert_eq!(groups(&report(&text)), [("attributes", 2, 35)]);
    let read = scx_step::attributes::read(&exchange(&text), &Default::default());
    let [a] = &read.attributes[..] else {
        panic!("{read:?}")
    };
    assert_eq!((&*a.name, a.group.as_deref()), ("colour", Some("finish")));
}

/// An association or a group that names another entity for its general property does not make that
/// one the attribute reader's: it is reported as ever.
#[test]
fn an_entity_named_for_a_general_property_is_reported() {
    let records = "#30=DOCUMENT_TYPE('');
#31=DOCUMENT_FILE('a.pdf','','',#30,'',$);
#32=DOCUMENT_FILE('b.pdf','','',#30,'',$);
#33=PROPERTY_DEFINITION('colour','',#7);
#34=GENERAL_PROPERTY_ASSOCIATION('','',#31,#33);
#35=PROPERTY_DEFINITION_RELATIONSHIP('decomposition','',#32,#33);
#36=GENERAL_PROPERTY('','supplier',$);";
    assert_eq!(
        groups(&report(&part("#18", records))),
        [("attributes", 1, 36), ("documents", 2, 31)]
    );
}

/// A body no product's representation lists is not read, and the import says so.
#[test]
fn a_body_of_no_product_is_reported() {
    let plain = block();
    let ex = exchange(&plain);
    let solid = the(&ex, "MANIFOLD_SOLID_BREP");
    let shell = ex.get(solid).unwrap().params()[1].as_ref_id().unwrap();
    let second = with(
        &plain,
        &format!("#9001=MANIFOLD_SOLID_BREP('second',#{shell});"),
    );
    let got = read(&exchange(&second), &ReadOptions::default()).unwrap();
    assert_eq!(got.bodies.len(), 1);
    assert_eq!(groups(&got.report), [("bodies", 1, 9001)]);
}

/// NIST's `nist_ctc_01` (US Government work, fetched by `cargo xtask corpus fetch nist-pmi`,
/// never committed): its 23 drawn callouts and its one saved view, and nothing else: the
/// attribute reader takes its five general properties, and the one curve set beside the solid (a
/// point, named so) is read. Without
/// `SCX_CORPUS_CACHE` (or the file) the test says so and passes.
#[test]
fn nist_ctc_01_names_its_callouts_and_its_view() {
    let Some(dir) = std::env::var_os("SCX_CORPUS_CACHE").map(std::path::PathBuf::from) else {
        eprintln!("SCX_CORPUS_CACHE not set: the NIST PMI file is not read");
        return;
    };
    let file = dir.join("nist-pmi/NIST-PMI-STEP-Files/nist_ctc_01_asme1_ap242-e1.stp");
    let Ok(bytes) = std::fs::read(&file) else {
        eprintln!("no {}: not read", file.display());
        return;
    };
    let ex = exchange(&String::from_utf8_lossy(&bytes));
    let got = read(&ex, &ReadOptions::default()).unwrap();
    assert_eq!(got.bodies.len(), 1);
    let sets = got.curves.iter().map(|c| (c.entity, c.name.as_str()));
    assert_eq!(sets.collect::<Vec<_>>(), [(634, "point")]);
    assert_eq!(
        groups(&got.report),
        [("drawn annotations", 23, 607), ("saved views", 1, 16),]
    );
}
