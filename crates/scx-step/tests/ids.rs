// Written for solidcorex. Apache-2.0.
//! The persistent identifiers of AP242 edition 4 read from a file (issue 429), against files
//! written here entity by entity after the CAx-IF recommended practice *Persistent IDs* 1.8. None
//! of the public test files holds a UUID.

#![allow(
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_num::budget::Stop;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_p21::{Exchange, parse};
use scx_step::ids::{FileTarget, Note, Relationship, Role, Version, is_uuid, on_bodies, read};
use scx_step::pmi::{self, Item, Record};
use scx_step::write::{Body, WriteOptions, write_bodies};
use scx_step::{ReadOptions, import};

/// The practice's own example UUIDs (§4.2, §4.3.5.1).
const A: &str = "8cab1aa3-0080-55a7-8181-6fbf4d831ca7";
const B: &str = "aa378c77-d030-5f0f-9cce-ddfdb81be968";
/// Written as version 5 by a shipping system, with the digit `A` where version 5 has `5`.
const C: &str = "D6DEF23B-76ED-A5DE-03CC-78238E586F87";
const D: &str = "0d1f8a52-6c3e-4b7a-9f10-2e5d7c8b9a01";

fn file(anchor: &str, data: &str) -> String {
    format!(
        "ISO-10303-21;\nHEADER;FILE_DESCRIPTION(('t'),'4;1');FILE_NAME('t','',(''),(''),'','','');\
         FILE_SCHEMA(('AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF {{ 1 0 10303 442 7 1 4 }}'));\
         ENDSEC;\n{anchor}DATA;\n{data}\nENDSEC;\nEND-ISO-10303-21;\n"
    )
}

fn exchange(data: &str) -> Exchange {
    let t = file("", data);
    parse(&t)
        .unwrap_or_else(|e| panic!("{}\n{t}", e.one_line()))
        .exchange
}

/// One entity of each kind an identifier is read on, and what each is.
const PART: &str = "#1=PRODUCT('p','p','',(#2));#2=PRODUCT_CONTEXT('',#3,'mechanical');\
    #3=APPLICATION_CONTEXT('x');#4=PRODUCT_DEFINITION('','',#5,#6);\
    #5=PRODUCT_DEFINITION_FORMATION('A.1','',#1);#6=PRODUCT_DEFINITION_CONTEXT('',#3,'design');\
    #7=PRODUCT_DEFINITION_SHAPE('','',#4);#8=PRODUCT_DEFINITION('','',#5,#6);\
    #9=NEXT_ASSEMBLY_USAGE_OCCURRENCE('1','1','',#8,#4,$);#10=PRODUCT_DEFINITION_SHAPE('','',#9);\
    #20=ADVANCED_FACE('',(),#90,.T.);#21=ADVANCED_FACE('',(),#90,.T.);\
    #22=EDGE_CURVE('',#24,#24,#91,.T.);#24=VERTEX_POINT('',#92);\
    #30=DATUM_FEATURE('',$,#7,.T.);#31=DATUM('',$,#7,.F.,'A');\
    #32=SHAPE_ASPECT_RELATIONSHIP('',$,#30,#31);#33=DIMENSIONAL_SIZE(#40,'diameter');\
    #34=FLATNESS_TOLERANCE('','',#93,#40);#40=SHAPE_ASPECT('','',#7,.T.);\
    #41=SHAPE_ASPECT('','',#7,.F.);\
    #42=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#41,#43,#44);\
    #43=CONSTRUCTIVE_GEOMETRY_REPRESENTATION('supplemental geometry',(#44),#94);\
    #44=PLANE('',#95);#45=PROPERTY_DEFINITION('user defined attribute','',#4);\
    #90=PLANE('',#95);#91=LINE('',#92,#96);#92=CARTESIAN_POINT('',(0.,0.,0.));\
    #93=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(0.1),#97);#94=X();\
    #95=AXIS2_PLACEMENT_3D('',#92,$,$);#96=VECTOR('',#98,1.);\
    #97=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));#98=DIRECTION('',(1.,0.,0.));";

fn numbered(k: u64) -> String {
    format!("{k:08x}-0000-5000-8000-000000000000")
}

/// Each entity of the part in a DATA section of its own reads as the part in one, and of an id
/// two sections define the first is meant, for what an identifier names and for what that wraps.
#[test]
fn a_part_in_many_sections_reads_as_in_one() {
    let more = "#60=ORIENTED_FACE('',*,#20,.T.);#61=ORIENTED_EDGE('',*,*,#22,.T.);";
    let on: [u64; 9] = [7, 10, 20, 22, 33, 41, 44, 60, 61];
    let ids: String = on
        .iter()
        .map(|id| {
            let uuid = numbered(*id);
            format!(
                "#{}=V5_UUID_ATTRIBUTE('{uuid}',UUID_SET_ITEM((#{id})));",
                100 + id
            )
        })
        .collect();
    let data = format!("{PART}{more}{ids}");
    let whole = read(&exchange(&data));
    assert_eq!((whole.identifiers.len(), &whole.notes), (9, &vec![]));
    let apart = data.replace(";#", ";ENDSEC;DATA;#");
    let again = "ENDSEC;DATA;#4=X();#20=X();#22=X();#41=X();#43=X();#44=X();";
    for data in [apart.clone(), apart + again] {
        let ex = exchange(&data);
        assert!(ex.sections.len() > 40, "{}", ex.sections.len());
        assert_eq!(read(&ex), whole);
    }
}

#[test]
fn an_identifier_reads_as_what_it_stands_on() {
    let truth = [
        (7, FileTarget::Product(7)),
        (1, FileTarget::Product(1)),
        (4, FileTarget::Version(4)),
        (5, FileTarget::Version(5)),
        (9, FileTarget::Occurrence(9)),
        (10, FileTarget::Occurrence(10)),
        (20, FileTarget::Face(20)),
        (22, FileTarget::Edge(22)),
        (30, FileTarget::Pmi(30)),
        (33, FileTarget::Pmi(33)),
        (34, FileTarget::Pmi(34)),
        (40, FileTarget::Aspect(40)),
        (
            41,
            FileTarget::Geometry {
                item: 44,
                aspect: Some(41),
            },
        ),
        (
            44,
            FileTarget::Geometry {
                item: 44,
                aspect: None,
            },
        ),
        (45, FileTarget::Attribute(45)),
        (24, FileTarget::Other(24)),
    ];
    let mut data = PART.to_owned();
    for (id, _) in truth {
        let (at, uuid) = (100 + id, numbered(id));
        data += &format!("#{at}=V5_UUID_ATTRIBUTE('{uuid}',UUID_SET_ITEM((#{id})));");
    }
    let got = read(&exchange(&data));
    // A vertex is nothing an identifier is read on: it is given as it is, and said.
    let other = Note::OtherItem {
        entity: 124,
        item: 24,
    };
    assert_eq!(got.notes, [other]);
    assert_eq!(got.identifiers.len(), truth.len());
    for (id, on) in truth {
        let found = got
            .identifiers
            .iter()
            .find(|x| x.uuid == numbered(id))
            .unwrap();
        assert_eq!((found.on.as_slice(), found.entity), (&[on][..], 100 + id));
    }
}

/// The entities of a frame and those below it, in the order of `Tolerance::frames`.
fn frame_entities(top: &pmi::FrameIds) -> Vec<u64> {
    let mut frames = vec![top];
    let mut k = 0;
    while let Some(at) = frames.get(k).copied() {
        frames.extend(&at.lower);
        k += 1;
    }
    frames.iter().map(|f| f.entity).collect()
}

/// A frame below another is a tolerance of its own that an identifier may stand on, and it is
/// found in the record it was read into: two frames under the first, one of them with a frame
/// below, and one that is not read (it has no size), which takes no place.
#[test]
fn a_frame_of_a_composite_tolerance_is_found_in_its_record() {
    let frame = |id: u64, size: &str| {
        let uuid = numbered(id);
        format!(
            "#{id}=FLATNESS_TOLERANCE('{id}','',{size},#40);\
             #{}=V5_UUID_ATTRIBUTE('{uuid}',UUID_SET_ITEM((#{id})));",
            id + 100
        )
    };
    let below = |id: u64, upper: u64, lower: u64| {
        format!("#{id}=GEOMETRIC_TOLERANCE_RELATIONSHIP('composite','',#{upper},#{lower});")
    };
    let mut data = format!("{PART}#50=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#40,#99,#20);#99=X();");
    for (id, size) in [
        (60, "#93"),
        (61, "$"),
        (62, "#93"),
        (63, "#93"),
        (64, "#93"),
    ] {
        data += &frame(id, size);
    }
    data += &below(70, 60, 61);
    data += &below(71, 60, 62);
    data += &below(72, 60, 63);
    data += &below(73, 62, 64);
    let ex = exchange(&data);
    let pmi = pmi::read(&ex);
    let mut found = Vec::new();
    for id in read(&ex).identifiers {
        let [FileTarget::Pmi(entity)] = id.on[..] else {
            panic!("{id:?}")
        };
        let part = &pmi.parts[0];
        let Some(record) = part.ids.records().get(&entity).copied() else {
            assert!(pmi.skipped.iter().any(|s| s.entity == entity), "{entity}");
            continue;
        };
        // The part's own #34 is the first.
        assert_eq!(record, Record::Tolerance(1));
        let frames = part.pmi.tolerances[1].frames();
        let entities = frame_entities(&part.ids.tolerances[1]);
        let frame = entities.iter().position(|f| *f == entity).unwrap();
        assert_eq!(frames[frame].name, entity.to_string());
        found.push((entity, frame));
    }
    assert_eq!(found, [(60, 0), (62, 1), (63, 2), (64, 3)]);
}

/// The type a file names is its own, not its supertype: every simple curve and surface the
/// geometry reader knows is geometry.
#[test]
fn a_simple_subtype_of_a_curve_or_a_surface_is_geometry() {
    for name in [
        "B_SPLINE_CURVE_WITH_KNOTS",
        "B_SPLINE_SURFACE_WITH_KNOTS",
        "BEZIER_CURVE",
        "QUASI_UNIFORM_SURFACE",
        "CONICAL_SURFACE",
        "SPHERICAL_SURFACE",
        "TOROIDAL_SURFACE",
        "SURFACE_OF_REVOLUTION",
        "OFFSET_CURVE_3D",
    ] {
        let got = read(&exchange(&format!(
            "#1={name}('');#2=V5_UUID_ATTRIBUTE('{A}',UUID_SET_ITEM((#1)));"
        )));
        let geometry = FileTarget::Geometry {
            item: 1,
            aspect: None,
        };
        assert_eq!(got.identifiers[0].on, [geometry], "{name}");
    }
}

/// The faces and edges the geometry reader builds: a `FACE_SURFACE` is a face, and an oriented
/// face or edge stands for the one it wraps, under whose id the build lists it. A `FACE` has no
/// surface to build on, but where polygons bound it, and an oriented face of an oriented one is no
/// face.
#[test]
fn every_face_and_edge_the_build_reads_is_one() {
    let names = "#60=FACE_SURFACE('',(),#90,.T.);#61=ORIENTED_FACE('',*,#60,.F.);\
        #62=FACE('',());#63=ORIENTED_FACE('',*,#61,.T.);#64=ORIENTED_FACE('',*,#64,.T.);\
        #65=ORIENTED_EDGE('',*,*,#22,.F.);#66=SEAM_EDGE('',*,*,#22,.F.,#99);#99=X();\
        #67=(ADVANCED_FACE()FACE('',())FACE_SURFACE(#90,.T.));\
        #68=FACE('',(#69));#69=FACE_OUTER_BOUND('',#70,.T.);#70=POLY_LOOP('',());";
    for (on, is) in [
        ("#60", vec![FileTarget::Face(60)]),
        ("#61", vec![FileTarget::Face(60)]),
        ("#62", vec![FileTarget::Other(62)]),
        ("#63", vec![FileTarget::Other(63)]),
        ("#64", vec![FileTarget::Other(64)]),
        ("#65", vec![FileTarget::Edge(22)]),
        ("#66", vec![FileTarget::Edge(22)]),
        ("#67", vec![FileTarget::Face(67)]),
        ("#68", vec![FileTarget::Face(68)]),
        // Two ways to one face are one item of a set.
        (
            "#61,#60,#20",
            vec![FileTarget::Face(60), FileTarget::Face(20)],
        ),
    ] {
        let got = read(&exchange(&format!(
            "{PART}{names}#100=V5_UUID_ATTRIBUTE('{A}',UUID_SET_ITEM(({on})));"
        )));
        assert_eq!(got.identifiers[0].on, is, "{on}");
    }
}

/// Every use of a part the product reader takes, itself or by its shape.
#[test]
fn every_occurrence_the_product_reader_takes_is_one() {
    for (kind, rest) in [
        ("NEXT_ASSEMBLY_USAGE_OCCURRENCE", ""),
        ("ASSEMBLY_COMPONENT_USAGE", ""),
        ("QUANTIFIED_ASSEMBLY_COMPONENT_USAGE", ",#55"),
        ("SPECIFIED_HIGHER_USAGE_OCCURRENCE", ",#53,#54"),
    ] {
        let ex = exchange(&format!(
            "{PART}#50={kind}('2','2','',#8,#4,$ {rest});#51=PRODUCT_DEFINITION_SHAPE('','',#50);\
             #52=PRODUCT_DEFINITION('','',#5,#6);#55=MEASURE_WITH_UNIT(COUNT_MEASURE(2.),#97);\
             #53=NEXT_ASSEMBLY_USAGE_OCCURRENCE('3','3','',#8,#52,$);\
             #54=NEXT_ASSEMBLY_USAGE_OCCURRENCE('4','4','',#52,#4,$);\
             #100=V5_UUID_ATTRIBUTE('{A}',UUID_SET_ITEM((#50)));\
             #101=V5_UUID_ATTRIBUTE('{B}',UUID_SET_ITEM((#51)));"
        ));
        let structure = scx_p21::product::read(&ex).unwrap();
        assert!(structure.occurrences.iter().any(|o| o.entity == 50));
        let on: Vec<_> = read(&ex).identifiers.into_iter().map(|i| i.on).collect();
        let is = [50, 51].map(|id| vec![FileTarget::Occurrence(id)]);
        assert_eq!(on, is, "{kind}");
    }
}

/// An instance written with its own type alone or with every supertype beside it (ISO 10303-21
/// §12.2.5) is the same thing to stand on.
#[test]
fn an_instance_written_complex_is_what_it_is_written_simple() {
    let geometry = |item, aspect| FileTarget::Geometry { item, aspect };
    for (simple, complex, is) in [
        (
            "ORIENTED_EDGE('',*,*,#22,.F.)",
            "(EDGE(*,*)ORIENTED_EDGE(#22,.F.)REPRESENTATION_ITEM('')\
             TOPOLOGICAL_REPRESENTATION_ITEM())",
            FileTarget::Edge(22),
        ),
        (
            "ORIENTED_FACE('',*,#20,.F.)",
            "(FACE(*)ORIENTED_FACE(#20,.F.)REPRESENTATION_ITEM('')\
             TOPOLOGICAL_REPRESENTATION_ITEM())",
            FileTarget::Face(20),
        ),
        (
            "PRODUCT_DEFINITION_SHAPE('','',#9)",
            "(PRODUCT_DEFINITION_SHAPE()PROPERTY_DEFINITION('','',#9))",
            FileTarget::Occurrence(200),
        ),
        (
            "NEXT_ASSEMBLY_USAGE_OCCURRENCE('1','1','',#8,#4,$)",
            "(ASSEMBLY_COMPONENT_USAGE($)NEXT_ASSEMBLY_USAGE_OCCURRENCE()\
             PRODUCT_DEFINITION_RELATIONSHIP('1','1','',#8,#4)PRODUCT_DEFINITION_USAGE())",
            FileTarget::Occurrence(200),
        ),
        (
            "COMPOSITE_SHAPE_ASPECT('','',#7,.T.)",
            "(COMPOSITE_SHAPE_ASPECT()SHAPE_ASPECT('','',#7,.T.))",
            FileTarget::Aspect(200),
        ),
        // Shape aspects that are no features of the part, and one that is no plain one.
        (
            "TOLERANCE_ZONE('',$,#7,.F.,(#34),#99)",
            "(SHAPE_ASPECT('',$,#7,.F.)TOLERANCE_ZONE((#34),#99))",
            FileTarget::Other(200),
        ),
        (
            "DATUM_SYSTEM('A',$,#7,.F.,(#99))",
            "(DATUM_SYSTEM((#99))SHAPE_ASPECT('A',$,#7,.F.))",
            FileTarget::Other(200),
        ),
        (
            "CENTRE_OF_SYMMETRY('',$,#7,.F.)",
            "(CENTRE_OF_SYMMETRY()DERIVED_SHAPE_ASPECT()SHAPE_ASPECT('',$,#7,.F.))",
            FileTarget::Other(200),
        ),
        (
            "DIMENSIONAL_LOCATION_WITH_NORMAL_CONSTRAINT('','',#40,#40,(#99))",
            "(DIMENSIONAL_LOCATION()DIMENSIONAL_LOCATION_WITH_NORMAL_CONSTRAINT((#99))\
             SHAPE_ASPECT_RELATIONSHIP('','',#40,#40))",
            FileTarget::Pmi(200),
        ),
        (
            "SPHERICAL_POINT('',1.,2.,3.)",
            "(CARTESIAN_POINT(*)GEOMETRIC_REPRESENTATION_ITEM()POINT()REPRESENTATION_ITEM('')\
             SPHERICAL_POINT(1.,2.,3.))",
            geometry(200, None),
        ),
        (
            "BOUNDARY_CURVE('',(#99),.F.)",
            "(BOUNDARY_CURVE()BOUNDED_CURVE()COMPOSITE_CURVE((#99),.F.)\
             COMPOSITE_CURVE_ON_SURFACE()CURVE()GEOMETRIC_REPRESENTATION_ITEM()\
             REPRESENTATION_ITEM(''))",
            geometry(200, None),
        ),
    ] {
        for written in [simple, complex] {
            let got = read(&exchange(&format!(
                "{PART}#99=X();#200={written};#201=V5_UUID_ATTRIBUTE('{A}',UUID_SET_ITEM((#200)));"
            )));
            assert_eq!(got.identifiers[0].on, [is], "{written}");
        }
    }
    // The usage that names an aspect's geometry, and the representation it is in.
    let usage = "#42=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#41,#43,#44);";
    let rep = "#43=CONSTRUCTIVE_GEOMETRY_REPRESENTATION('supplemental geometry',(#44),#94);";
    assert!(PART.contains(usage) && PART.contains(rep));
    let part = PART
        .replace(
            usage,
            "#42=(GEOMETRIC_ITEM_SPECIFIC_USAGE()\
             ITEM_IDENTIFIED_REPRESENTATION_USAGE('','',#41,#43,#44));",
        )
        .replace(
            rep,
            "#43=(CONSTRUCTIVE_GEOMETRY_REPRESENTATION()\
             REPRESENTATION('supplemental geometry',(#44),#94));",
        );
    let attribute = format!("#201=V5_UUID_ATTRIBUTE('{A}',UUID_SET_ITEM((#41)));");
    let got = read(&exchange(&(part + &attribute)));
    assert_eq!(got.identifiers[0].on, [geometry(44, Some(41))]);
}

/// The identifier of a PMI record finds it also where the usages that name its items, and the
/// edge they name, are written as complex instances.
#[test]
fn a_record_on_items_written_complex_is_found() {
    let edge = "#22=EDGE_CURVE('',#24,#24,#91,.T.);";
    assert!(PART.contains(edge));
    let complex_edge = "#22=(EDGE(#24,#24)EDGE_CURVE(#91,.T.)GEOMETRIC_REPRESENTATION_ITEM()\
        REPRESENTATION_ITEM('')TOPOLOGICAL_REPRESENTATION_ITEM());";
    let read_with = |edge_: &str, usage: &str| {
        let ex = exchange(&format!(
            "{}#50={usage};#99=X();#100=V5_UUID_ATTRIBUTE('{A}',UUID_SET_ITEM((#30)));",
            PART.replace(edge, edge_)
        ));
        let [FileTarget::Pmi(entity)] = read(&ex).identifiers[0].on[..] else {
            panic!()
        };
        let part = pmi::read(&ex).parts.remove(0);
        assert_eq!(part.ids.records().get(&entity), Some(&Record::Datum(0)));
        part.pmi
    };
    let simple = read_with(edge, "GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#30,#99,#22)");
    assert_eq!(simple.datums[0].items, [pmi::FileItem::Edge(22)]);
    let usage = "(GEOMETRIC_ITEM_SPECIFIC_USAGE()\
        ITEM_IDENTIFIED_REPRESENTATION_USAGE('','',#30,#99,#22))";
    assert_eq!(read_with(complex_edge, usage), simple);
}

#[test]
fn a_whole_body_of_any_kind_read_is_geometry() {
    for name in [
        "MANIFOLD_SOLID_BREP",
        "BREP_WITH_VOIDS",
        "FACETED_BREP",
        "SHELL_BASED_SURFACE_MODEL",
    ] {
        assert!(scx_p21::product::body_kind(name).is_some());
        let got = read(&exchange(&format!(
            "#1={name}('');#2=V5_UUID_ATTRIBUTE('{A}',UUID_SET_ITEM((#1)));"
        )));
        let geometry = FileTarget::Geometry {
            item: 1,
            aspect: None,
        };
        assert_eq!(got.identifiers[0].on, [geometry], "{name}");
    }
}

/// An aspect names its geometry by a usage of one item or by one of a set: one item is that
/// geometry, however it is named, and several are a feature.
#[test]
fn supplemental_geometry_is_found_by_either_usage() {
    let one = FileTarget::Geometry {
        item: 44,
        aspect: Some(40),
    };
    let set = |items: &str| {
        format!(
            "ITEM_IDENTIFIED_REPRESENTATION_USAGE('','',#40,#43,SET_REPRESENTATION_ITEM(({items})))"
        )
    };
    let single = "GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#40,#43,#44)".to_owned();
    for (usages, is) in [
        (vec![single.clone()], one),
        (vec![set("#44")], one),
        (vec![set("#44,#44"), single.clone()], one),
        (vec![set("#44,#91")], FileTarget::Aspect(40)),
        (vec![single, set("#91")], FileTarget::Aspect(40)),
        // A missing item is still a second one.
        (vec![set("#44,#777")], FileTarget::Aspect(40)),
    ] {
        let mut data = PART.to_owned();
        for (k, u) in usages.iter().enumerate() {
            data += &format!("#{}={u};", 200 + k);
        }
        data += &format!("#100=V5_UUID_ATTRIBUTE('{A}',UUID_SET_ITEM((#40)));");
        assert_eq!(read(&exchange(&data)).identifiers[0].on, [is], "{usages:?}");
    }
}

/// The aspect of supplemental geometry may be a characterized object too, which is the first
/// record of its complex instance. One that is something else beside is no such aspect.
#[test]
fn supplemental_geometry_is_found_on_a_characterized_aspect() {
    let on = |aspect: &str| {
        let data = PART.replace("#41=SHAPE_ASPECT('','',#7,.F.)", &format!("#41={aspect}"));
        assert_ne!(data, PART);
        let id = format!("#100=V5_UUID_ATTRIBUTE('{A}',UUID_SET_ITEM((#41)));");
        read(&exchange(&(data + &id))).identifiers[0].on.clone()
    };
    let geometry = FileTarget::Geometry {
        item: 44,
        aspect: Some(41),
    };
    for aspect in [
        "(SHAPE_ASPECT('','',#7,.F.))",
        "(CHARACTERIZED_OBJECT($,$)SHAPE_ASPECT('','',#7,.F.))",
    ] {
        assert_eq!(on(aspect), [geometry], "{aspect}");
    }
    let zone = "(SHAPE_ASPECT('','',#7,.F.)TOLERANCE_ZONE((#34),#99))";
    assert_eq!(on(zone), [FileTarget::Other(41)]);
}

#[test]
fn a_pmi_record_is_found_by_the_entity_its_identifier_stands_on() {
    let ex = exchange(&format!(
        "{PART}#50=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#30,#99,#20);#99=X();\
         #100=V5_UUID_ATTRIBUTE('{A}',UUID_SET_ITEM((#30)));"
    ));
    let [FileTarget::Pmi(entity)] = read(&ex).identifiers[0].on[..] else {
        panic!()
    };
    let part = &pmi::read(&ex).parts[0];
    assert_eq!(
        (part.shape, part.ids.records().get(&entity)),
        (7, Some(&Record::Datum(0)))
    );
    assert_eq!((part.ids.features[0], part.ids.datums[0]), (30, 31));
}

/// The `DATUM` of a size that is its own datum feature is found in the size. One that only a
/// datum target or a datum reference names is no record: those name the datum and are not it.
#[test]
fn a_datum_is_found_in_the_record_that_is_its_feature() {
    let ex = exchange(&format!(
        "{PART}#50=DIMENSIONAL_SIZE_WITH_DATUM_FEATURE('',$,#7,.T.,#50,'diameter');\
         #51=DATUM('',$,#7,.F.,'B');#52=SHAPE_ASPECT_RELATIONSHIP('',$,#50,#51);\
         #53=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#50,#99,#20);#99=X();\
         #54=(LENGTH_MEASURE_WITH_UNIT()MEASURE_REPRESENTATION_ITEM()\
         MEASURE_WITH_UNIT(LENGTH_MEASURE(10.),#97)REPRESENTATION_ITEM('nominal value'));\
         #55=SHAPE_DIMENSION_REPRESENTATION('',(#54),$);\
         #56=DIMENSIONAL_CHARACTERISTIC_REPRESENTATION(#50,#55);\
         #60=DATUM('',$,#7,.F.,'C');#61=DATUM_TARGET('','area',#7,.T.,'1');\
         #62=SHAPE_ASPECT_RELATIONSHIP('',$,#61,#60);\
         #63=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#61,#99,#21);\
         #64=DATUM_REFERENCE_COMPARTMENT('',$,#7,.F.,#60,$);#65=DATUM_SYSTEM('C',$,#7,.F.,(#64));\
         #66=SHAPE_ASPECT('',$,#7,.T.);#67=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#66,#99,#20);\
         #68=PARALLELISM_TOLERANCE('','',#93,#66,(#65));"
    ));
    let read = pmi::read(&ex);
    let ids = &read.parts[0].ids;
    assert_eq!(ids.dimensions, [Some(51)]);
    assert_eq!(ids.targets, [60]);
    assert_eq!(ids.tolerances[0].datums, [60]);
    let records = ids.records();
    let first = Some(&Record::Dimension(0));
    assert_eq!((records.get(&50), records.get(&51)), (first, first));
    assert_eq!(records.get(&61), Some(&Record::Target(0)));
    assert_eq!(records.get(&60), None);
}

#[test]
fn one_identifier_on_two_half_cylinders_is_one_entry_with_two_faces() {
    let got = read(&exchange(&format!(
        "{PART}#100=V5_UUID_ATTRIBUTE('{A}',UUID_SET_ITEM((#20,#21,#20)));"
    )));
    assert_eq!(got.notes, []);
    assert_eq!(got.identifiers.len(), 1);
    let id = &got.identifiers[0];
    assert_eq!(id.on, [FileTarget::Face(20), FileTarget::Face(21)]);
    assert!(id.steps.is_empty(), "a set has no order");
}

#[test]
fn an_ordered_collection_keeps_its_steps() {
    // The practice's Example 3: an order of steps, each with its own items.
    let got = read(&exchange(&format!(
        "{PART}#100=V5_UUID_ATTRIBUTE('{A}',UUID_LIST_ITEM(((#20),(#22,#777),(#21,#20))));"
    )));
    let id = &got.identifiers[0];
    let faces = [20, 21, 20].map(FileTarget::Face);
    assert_eq!(id.on, [faces[0], FileTarget::Edge(22), faces[1], faces[2]]);
    assert_eq!(id.steps, [1, 1, 2]);
    assert_eq!(
        got.notes,
        [Note::MissingItem {
            entity: 100,
            item: 777
        }]
    );
}

/// A face and an oriented face of it, or an edge and an oriented edge of it, are one item of a
/// step; in another step the item is there again.
#[test]
fn an_item_is_once_in_a_step_and_again_in_another() {
    let data = format!(
        "{PART}#60=ORIENTED_FACE('',*,#20,.T.);#61=ORIENTED_EDGE('',*,*,#22,.T.);\
         #100=V5_UUID_ATTRIBUTE('{A}',UUID_LIST_ITEM(((#20,#60,#21,#20),(#60),(#22,#61,#999))));"
    );
    let got = read(&exchange(&data));
    let (face, edge) = (FileTarget::Face, FileTarget::Edge);
    assert_eq!(
        got.identifiers[0].on,
        [face(20), face(21), face(20), edge(22)]
    );
    assert_eq!(got.identifiers[0].steps, [2, 1, 1]);
}

#[test]
fn the_text_and_the_kind_are_the_files_own() {
    let got = read(&exchange(&format!(
        "{PART}#100=V5_UUID_ATTRIBUTE('{C}',UUID_SET_ITEM((#20)));\
         #101=V4_UUID_ATTRIBUTE('{D}',(#21));\
         #102=(UUID_ATTRIBUTE('{A}',UUID_SET_ITEM((#22)))\
         UUID_ATTRIBUTE_WITH_APPROXIMATE_LOCATION(#43,#92)V5_UUID_ATTRIBUTE());"
    )));
    assert_eq!(got.notes, [Note::MoreThanRead { entity: 102 }]);
    let is: Vec<_> = got
        .identifiers
        .iter()
        .map(|i| (i.uuid.as_str(), i.version, i.on.as_slice()))
        .collect();
    assert_eq!(
        is,
        [
            (C, Version::V5, &[FileTarget::Face(20)][..]),
            (D, Version::V4, &[FileTarget::Face(21)][..]),
            (A, Version::V5, &[FileTarget::Edge(22)][..]),
        ]
    );
}

#[test]
fn a_split_keeps_its_direction() {
    let (r1, r2) = (numbered(1), numbered(2));
    let got = read(&exchange(&format!(
        "#1=UUID_RELATIONSHIP('{r1}','{A}','{B}',.SPLIT.);\
         #2=UUID_RELATIONSHIP('{r2}','{A}','{D}',.SPLIT.,$);"
    )));
    let split = |uuid: &str, to: &str| Relationship {
        uuid: uuid.into(),
        uuid_1: A.into(),
        uuid_2: to.into(),
        role: Role::Split,
    };
    assert_eq!(
        got.relationships,
        [(1, split(&r1, B)), (2, split(&r2, D))],
        "from the one to the two"
    );
    assert_eq!((got.identifiers, got.notes), (vec![], vec![]));
}

#[test]
fn every_role_of_the_schema_is_read_and_no_other() {
    let words = [
        ("SUPERSEDES", Role::Supersedes),
        ("MERGE", Role::Merge),
        ("SPLIT", Role::Split),
        ("DERIVE_FROM", Role::DeriveFrom),
        ("SAME_AS", Role::SameAs),
        ("SIMILAR_TO", Role::SimilarTo),
    ];
    for (word, role) in words {
        let got = read(&exchange(&format!(
            "#1=UUID_RELATIONSHIP('{D}','{A}','{B}',.{word}.);"
        )));
        assert_eq!(got.relationships[0].1.role, role);
    }
    let got = read(&exchange(&format!(
        "#1=UUID_RELATIONSHIP('{D}','{A}','{B}',.PARENT_CHILD.);\
         #2=UUID_RELATIONSHIP('{D}','{A}','',.SPLIT.);"
    )));
    assert!(got.relationships.is_empty());
    assert_eq!(
        got.notes,
        [
            Note::UnknownRole { entity: 1 },
            Note::NotAUuid { entity: 2 }
        ]
    );
}

#[test]
fn identifiers_in_the_anchor_section_alone_give_none_and_one_note() {
    let text = file(
        &format!("ANCHOR;\n<{A}>=#20;\n<{B}>=#22;\n<name>='<{D}>';\nENDSEC;\n"),
        PART,
    );
    let got = read(&parse(&text).unwrap().exchange);
    assert!(got.identifiers.is_empty());
    assert_eq!(got.notes, [Note::AnchorSection { uuids: 2 }]);
}

/// The section is kept as text, comments and all: a name in a comment is no anchor, an
/// apostrophe there opens no string, and neither does one in a name; a resource that is an
/// anchor's value names nothing.
#[test]
fn only_the_names_of_anchors_are_counted() {
    for (anchors, uuids) in [
        (format!("/* <{A}> */<name>=#20;"), 0),
        (format!("/* don't */<{A}>=#20;"), 1),
        (format!("<it's>=#20;/* ; */<{A}> /* ' */ = #22;"), 1),
        (format!("<a>='/*';<{A}>='it''s; <{B}>';<b>='*/';"), 1),
        (format!("<name>=<{A}>;<{B}>=(#20,<{D}>);"), 1),
        (format!("<name>=\"0AB\"; <{A}>=$;"), 1),
    ] {
        let text = file(&format!("ANCHOR;\n{anchors}\nENDSEC;\n"), PART);
        let notes = read(&parse(&text).unwrap().exchange).notes;
        let want: &[Note] = if uuids == 0 {
            &[]
        } else {
            &[Note::AnchorSection { uuids }]
        };
        assert_eq!(notes, want, "{anchors}");
    }
}

#[test]
fn what_is_not_taken_is_said() {
    let short = &A[..35];
    let upper = A.to_uppercase();
    let got = read(&exchange(&format!(
        "{PART}#100=V5_UUID_ATTRIBUTE('{A}',UUID_SET_ITEM((#20)));\
         #101=V5_UUID_ATTRIBUTE('{upper}',UUID_SET_ITEM((#21)));\
         #102=V5_UUID_ATTRIBUTE('{short}',UUID_SET_ITEM((#21)));\
         #103=V5_UUID_ATTRIBUTE('{B}',UUID_SET_ITEM(()));\
         #104=HASH_BASED_V5_UUID_ATTRIBUTE('{D}',UUID_SET_ITEM((#21)),'SHA-1');\
         #105=ID_ATTRIBUTE('{D}',#21);#106=V4_UUID_ATTRIBUTE();"
    )));
    let kept: Vec<_> = got.identifiers.iter().map(|i| i.entity).collect();
    assert_eq!(kept, [100, 101]);
    assert_eq!(
        got.notes,
        [
            Note::HashBased { entity: 104 },
            Note::Repeated {
                entity: 101,
                first: 100
            },
            Note::NotAUuid { entity: 102 },
            Note::NoItems { entity: 103 },
            Note::NotAUuid { entity: 106 },
        ]
    );
    assert_eq!(read(&exchange(PART)), scx_step::ids::Read::default());
}

/// What an identifier says beyond what is read of it, or an entity of identifiers of a kind that
/// is not read, is said.
#[test]
fn what_has_no_reading_is_said() {
    let got = read(&exchange(&format!(
        "{PART}#100=UUID_ATTRIBUTE('{A}',UUID_SET_ITEM((#20)));\
         #101=UUID_PROVENANCE('{A}',#20);\
         #102=V5_UUID_ATTRIBUTE('{A}',UUID_SET_ITEM((#20,$,'x')));\
         #103=V4_UUID_ATTRIBUTE('{B}',UUID_LIST_ITEM(((#21),(#22,5))));\
         #104=(UUID_ATTRIBUTE('{D}',UUID_SET_ITEM((#21)))\
         UUID_ATTRIBUTE_WITH_APPROXIMATE_LOCATION(#92)V5_UUID_ATTRIBUTE());"
    )));
    let kept: Vec<_> = got.identifiers.iter().map(|i| (i.entity, &*i.on)).collect();
    let (face, other, edge) = (
        FileTarget::Face(20),
        FileTarget::Face(21),
        FileTarget::Edge(22),
    );
    assert_eq!(
        kept,
        [
            (102, &[face][..]),
            (103, &[other, edge][..]),
            (104, &[other][..])
        ]
    );
    assert_eq!(got.identifiers[1].steps, [1, 1]);
    assert_eq!(
        got.notes,
        [
            Note::NoReading { entity: 100 },
            Note::NoReading { entity: 101 },
            Note::NotAnEntity { entity: 102 },
            Note::NotAnEntity { entity: 103 },
            Note::MoreThanRead { entity: 104 },
        ]
    );
}

#[test]
fn a_uuid_is_36_characters_in_five_groups() {
    for good in [A, B, C, D] {
        assert!(is_uuid(good), "{good}");
    }
    for bad in [
        "",
        &A[..35],
        &format!("{A}0"),
        &A.replace('-', "0"),
        &A.replace('a', "g"),
        &format!("{{{}}}", &A[..34]),
        // 36 bytes, but a character of two of them.
        "8cab1aa3-0080-55a7-8181-6fbf4d831cé",
    ] {
        assert!(!is_uuid(bad), "{bad}");
    }
}

/// A file this crate wrote, with identifiers added on two of its faces and an edge: they come
/// onto the imported body's own.
#[test]
fn identifiers_come_onto_the_imported_bodys_faces_and_edges() {
    let doc = Document::default();
    let at = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let size = [20.0, 30.0, 10.0].map(Length::from_mm);
    let block = scx_make::block(&at, size, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let (settings, stop, mut scratch) = (Settings::new(), Stop::new(), Scratch::default());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let opts = WriteOptions::default().without_validation();
    let w = write_bodies("p", &[Body::new("b", &block)], &opts, &mut cx).unwrap();
    let (f1, f2, e) = (w.faces[0][0][0].1, w.faces[0][0][1].1, w.edges[0][0][0].1);
    let text = w.into_parts().0.text;
    let end = text.rfind("ENDSEC;").unwrap();
    let text = format!(
        "{}#900001=V5_UUID_ATTRIBUTE('{A}',UUID_SET_ITEM((#{f1},#{f2})));\n\
         #900002=V5_UUID_ATTRIBUTE('{B}',UUID_SET_ITEM((#{e})));\n{}",
        &text[..end],
        &text[end..]
    );
    let ex = parse(&text).unwrap().exchange;
    let imp = import(&ex, &ReadOptions::default(), &mut cx).unwrap();
    let built = &imp.built[0];
    let identifiers = read(&ex).identifiers;
    let got = on_bodies(&identifiers, &imp.built);
    assert_eq!(got.target(&FileTarget::Face(f1)).len(), 1);
    assert_eq!(got.target(&FileTarget::Product(f1)), []);
    let file: Vec<Vec<u64>> = identifiers
        .iter()
        .map(|id| {
            got.of(id)
                .iter()
                .map(|on| match on.item {
                    Item::Face(f) => built.faces.iter().find(|x| x.1 == f).unwrap().0,
                    Item::Edge(e) => built.edges.iter().find(|x| x.1 == e).unwrap().0,
                    _ => panic!("{on:?}"),
                })
                .collect()
        })
        .collect();
    assert_eq!(file, [vec![f1, f2], vec![e]]);
}

/// A record that has no place on the bodies is left out, and the ones after it move up: the
/// identifier of the last is still on the last.
#[test]
fn an_identifier_stays_on_its_record_when_an_earlier_one_is_left_out() {
    use scx_step::pmi::{On, Pmi, Tolerance, ToleranceKind};
    use scx_step::write::{Part, write};
    let doc = Document::default();
    let at = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let size = [20.0, 30.0, 10.0].map(Length::from_mm);
    let block = scx_make::block(&at, size, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let tolerances = block.faces().take(3).enumerate().map(|(k, f)| Tolerance {
        name: format!("T{k}"),
        ..Tolerance::new(
            ToleranceKind::Flatness,
            0.1,
            vec![On {
                body: 0,
                item: Item::Face(f.id()),
            }],
        )
    });
    let part = Part {
        name: "p",
        bodies: vec![Body::new("b", &block)],
        pmi: Pmi {
            tolerances: tolerances.collect(),
            ..Pmi::default()
        },
        ..Part::default()
    };
    let (settings, stop, mut scratch) = (Settings::new(), Stop::new(), Scratch::default());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let opts = WriteOptions::default().without_validation();
    let w = write(&[part], 0, &opts, &mut cx).unwrap();
    let file = w.into_parts().0;
    let id_of = |name: &str| {
        let is = |p: &[scx_p21::Param]| p.first().and_then(scx_p21::Param::as_str) == Some(name);
        let mut all = file.exchange.instances();
        all.find(|(_, e)| e.name() == "FLATNESS_TOLERANCE" && is(e.params()))
            .unwrap()
            .0
    };
    let (first, last) = (id_of("T0"), id_of("T2"));
    // The first tolerance is put on the plane of its face, which is no face of the body.
    let get = |id: u64| file.exchange.get(id).unwrap().params();
    let aspect = get(first)[3].as_ref_id().unwrap();
    let usage = |e: &scx_p21::Instance| {
        e.name() == "GEOMETRIC_ITEM_SPECIFIC_USAGE" && e.params()[2].as_ref_id() == Some(aspect)
    };
    let face = file
        .exchange
        .instances()
        .find(|(_, e)| usage(e))
        .unwrap()
        .1
        .params()[4]
        .as_ref_id()
        .unwrap();
    let plane = get(face)[2].as_ref_id().unwrap();
    let mut text = String::new();
    for line in file.text.lines() {
        if line.contains("GEOMETRIC_ITEM_SPECIFIC_USAGE") && line.contains(&format!("#{aspect},")) {
            text += &line.replace(&format!("#{face})"), &format!("#{plane})"));
        } else {
            text += line;
        }
        text.push('\n');
    }
    let end = text.rfind("ENDSEC;").unwrap();
    text.insert_str(
        end,
        &format!("#900001=V5_UUID_ATTRIBUTE('{A}',UUID_SET_ITEM((#{last})));\n"),
    );
    let ex = parse(&text).unwrap().exchange;
    let built = import(&ex, &ReadOptions::default(), &mut cx).unwrap().built;
    let [FileTarget::Pmi(entity)] = read(&ex).identifiers[0].on[..] else {
        panic!()
    };
    let in_file = pmi::read(&ex);
    assert_eq!(
        in_file.parts[0].ids.records().get(&entity),
        Some(&Record::Tolerance(2))
    );
    let on = pmi::on_bodies(&in_file, &built).parts.remove(0);
    assert_eq!(on.left.len(), 1);
    let records = on.ids.records();
    assert_eq!(records.get(&entity), Some(&Record::Tolerance(1)));
    assert_eq!(on.pmi.tolerances[1].name, "T2");
    assert_eq!(records.get(&first), None, "left out");
}

/// Files with characters changed: every one that still parses is read without a panic, and
/// gives no identifier or relationship whose text is no UUID.
#[test]
fn a_damaged_file_reads_or_is_left_out() {
    let text = file(
        &format!("ANCHOR;\n<{A}>=#20;\nENDSEC;\n"),
        &format!(
            "{PART}#100=V5_UUID_ATTRIBUTE('{A}',UUID_SET_ITEM((#20,#41)));\
             #101=V4_UUID_ATTRIBUTE('{D}',UUID_LIST_ITEM(((#20),(#22,#21))));\
             #102=UUID_RELATIONSHIP('{B}','{A}','{D}',.SPLIT.);"
        ),
    );
    let mut rng = 0x429u64;
    let mut next = |n: usize| {
        // xorshift64
        rng ^= rng << 13;
        rng ^= rng >> 7;
        rng ^= rng << 17;
        (rng % n as u64) as usize
    };
    let from = text.find("ANCHOR;").unwrap();
    let swaps = b"(),;#$*'<>=.-0123456789AFUVT_";
    let mut parsed = 0;
    for _ in 0..4000 {
        let mut bytes = text.clone().into_bytes();
        for _ in 0..=next(3) {
            let at = from + next(bytes.len() - from);
            match next(3) {
                0 => bytes[at] = swaps[next(swaps.len())],
                1 => {
                    bytes.remove(at);
                }
                _ => bytes.insert(at, swaps[next(swaps.len())]),
            }
        }
        let Ok(p) = parse(&String::from_utf8(bytes).unwrap()) else {
            continue;
        };
        parsed += 1;
        let got = read(&p.exchange);
        for i in &got.identifiers {
            assert!(is_uuid(&i.uuid) && !i.on.is_empty());
            let held: usize = i.steps.iter().sum();
            assert!(i.steps.is_empty() || held == i.on.len());
        }
        for (_, r) in &got.relationships {
            assert!([&r.uuid, &r.uuid_1, &r.uuid_2].iter().all(|u| is_uuid(u)));
        }
    }
    assert!(parsed > 500, "{parsed} parsed");
}
