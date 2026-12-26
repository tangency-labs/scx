// Written for solidcorex. Apache-2.0.
//! The solids by construction among the rest of a file: beside other bodies, copied by a mapped
//! item, with the values a file states of them, and in the trees of others.

use std::collections::BTreeMap;

use scx_step::validation::{Found, Measured, Outcome, PartBodies, PartItem, compare};
use scx_step::write::{Body, WriteOptions, write_bodies};

use super::*;

/// A block of 6 mm³ and 22 mm².
const BLOCK: &str = "BLOCK('',#30,1.,2.,3.)";

/// A tree with an operation is skipped with all that stands in it, and a solid no reader takes
/// stays in the report.
#[test]
fn trees_and_other_sweeps_are_still_reported() {
    let records = format!(
        "{}#40={BLOCK};
#41=PLANE('',#30);
#42=HALF_SPACE_SOLID('',#41,.T.);
#43=ELLIPSOID('',#30,5.,5.,5.);
#44=BOOLEAN_RESULT('',.DIFFERENCE.,#43,#42);
#45=CSG_SOLID('',#44);
#46=SWEPT_DISK_SOLID('',#47,1.,$,0.,1.);
#47=POLYLINE('',(#32,#48));
#48=CARTESIAN_POINT('',(0.,0.,9.));",
        PLAIN.records()
    );
    let got = read(&part(Unit::Mm, "#40,#45,#46", &records));
    assert_eq!(got.built.len(), 1);
    assert_eq!(got.built[0].entity, 40);
    assert_eq!(got.read.skipped.len(), 1);
    assert_eq!(got.read.skipped[0].entity, 45);
    assert_eq!(
        unused(&got.read.report),
        [("constructed solids", 1, 46)],
        "{:?}",
        got.read.report.warnings
    );
}

/// A solid by its faces that a skipped tree is done on is of that tree, as its primitives are: the
/// report says of the tree that it was skipped. One that nothing has is in it.
///
/// Where a file lists none but solids by construction, one by faces that nothing has is a body of it,
/// as it was before these were read.
#[test]
fn what_a_skipped_tree_is_done_on() {
    let records = "#41=CSG_SOLID('',#42);
#42=BOOLEAN_RESULT('',.UNION.,#43,#50);
#43=BOOLEAN_RESULT('',.DIFFERENCE.,#44,#51);
#44=MANIFOLD_SOLID_BREP('',#201);
#50=SOLID_REPLICA('',#53,#52);
#51=ELLIPSOID('',#30,5.,5.,5.);
#52=CARTESIAN_TRANSFORMATION_OPERATOR_3D('','',$,$,#32,1.,$);
#53=MANIFOLD_SOLID_BREP('',#201);\n";
    let by_faces = faceted("MANIFOLD_SOLID_BREP", 200, PLAIN, [0.0; 3], [1.0, 2.0, 3.0]);
    let by_construction = by_faces.replace(
        "#200=MANIFOLD_SOLID_BREP('',#201)",
        &format!("#200={BLOCK}"),
    );
    let alone = "#56=MANIFOLD_SOLID_BREP('',#201);";
    for (good, more, bodies, left) in [
        (&by_faces, "", &[200][..], &[][..]),
        (&by_faces, alone, &[200], &[("bodies", 1, 56)]),
        (&by_construction, "", &[200], &[]),
        (&by_construction, alone, &[56, 200], &[]),
    ] {
        let records = format!("{}{records}{good}{more}", PLAIN.records());
        let got = read(&part(Unit::Mm, "#200,#41", &records));
        let built: Vec<_> = got.built.iter().map(|b| b.entity).collect();
        assert_eq!(built, bodies);
        assert_eq!(got.read.skipped.len(), 1);
        assert_eq!(got.read.skipped[0].entity, 41);
        let warnings = &got.read.report.warnings;
        assert_eq!(unused(&got.read.report), left, "{warnings:?}");
    }
}

/// So is one that is written as a complex instance, whose first record is of no body, and what that
/// is made of.
#[test]
fn a_skipped_tree_is_done_on_a_complex_instance() {
    let records = "#41=CSG_SOLID('',#42);
#42=BOOLEAN_RESULT('',.DIFFERENCE.,#44,#51);
#44=(GEOMETRIC_REPRESENTATION_ITEM()MANIFOLD_SOLID_BREP(#201)REPRESENTATION_ITEM('')SOLID_MODEL());
#51=ELLIPSOID('',#30,5.,5.,5.);\n";
    let by_faces = faceted("MANIFOLD_SOLID_BREP", 200, PLAIN, [0.0; 3], [1.0, 2.0, 3.0]);
    let by_faces = by_faces.replace("#200=MANIFOLD_SOLID_BREP('',#201);", "");
    let good = format!("#40={BLOCK};\n");
    let records = format!("{}{records}{by_faces}{good}", PLAIN.records());
    let got = read(&part(Unit::Mm, "#40,#41", &records));
    let built: Vec<_> = got.built.iter().map(|b| b.entity).collect();
    assert_eq!(built, [40]);
    let skipped: Vec<_> = got.read.skipped.iter().map(|s| s.entity).collect();
    assert_eq!(skipped, [41]);
    assert_eq!(unused(&got.read.report), []);
}

/// A half space is no body, and neither is what an operation gives: one that a file lists by itself
/// is in the report, for all that it is made of.
#[test]
fn what_is_only_part_of_a_tree() {
    for record in [
        "HALF_SPACE_SOLID('',#42,.T.);\n#42=PLANE('',#30)",
        "BOXED_HALF_SPACE('',#42,.T.,#43);\n#42=PLANE('',#30);\n#43=BOX_DOMAIN(#32,1.,1.,1.)",
        "BOOLEAN_RESULT('',.UNION.,#42,#42);\n#42=BLOCK('',#30,1.,2.,3.)",
    ] {
        let records = format!("{}#40={BLOCK};\n#41={record};", PLAIN.records());
        let got = read(&part(Unit::Mm, "#40,#41", &records));
        let built: Vec<_> = got.built.iter().map(|b| b.entity).collect();
        assert_eq!(built, [40], "{record}");
        assert!(got.read.skipped.is_empty(), "{record}");
        let left = unused(&got.read.report);
        assert_eq!(left, [("constructed solids", 1, 41)], "{record}");
    }
}

/// A solid by construction is numbered after the bodies that were read before it could be: what
/// was kept of a file then still names the same bodies.
#[test]
fn the_others_keep_their_numbers() {
    let block = run(|cx| {
        let at = scx_num::frame::Frame::WORLD;
        let size = [40.0, 24.0, 10.0].map(scx_num::units::Length::from_mm);
        let block = scx_make::block(&at, size, cx).unwrap().body;
        write_bodies(
            "part",
            &[Body::new("part", &block)],
            &WriteOptions::default(),
            cx,
        )
    });
    let text = block.unwrap().into_parts().0.text;
    let (before, after) = text
        .split_once("=ADVANCED_BREP_SHAPE_REPRESENTATION(")
        .unwrap();
    let (name, items) = after.split_once(",(").unwrap();
    let (data, end) = items.rsplit_once("ENDSEC;").unwrap();
    let text = format!(
        "{before}=ADVANCED_BREP_SHAPE_REPRESENTATION({name},(#9040,{data}\
         #9040=SPHERE('ball',1.,#9041);\n#9041=CARTESIAN_POINT('',(0.,0.,0.));\nENDSEC;{end}"
    );
    let got = read(&text);
    let names: Vec<_> = got.built.iter().map(|b| (&b.name[..], b.number)).collect();
    assert_eq!(names, [("part", 0), ("ball", 1)]);
    let placed: Vec<_> = got.read.products.placed.iter().map(|p| p.number).collect();
    assert_eq!(placed, [0, 1]);
}

/// A mapped item copies such a solid as it does any body, and it is read once.
#[test]
fn a_mapped_item_places_it() {
    let records = format!(
        "{}#40={BLOCK};
#41=SHAPE_REPRESENTATION('',(#40),#14);
#42=REPRESENTATION_MAP(#30,#41);
#43=MAPPED_ITEM('',#42,#30);
#44=MAPPED_ITEM('',#42,#45);
#45=AXIS2_PLACEMENT_3D('',#46,$,$);
#46=CARTESIAN_POINT('',(10.,0.,0.));",
        PLAIN.records()
    );
    let got = read(&part(Unit::Mm, "#43,#44", &records));
    assert_eq!(got.built.len(), 1);
    let at: Vec<f64> = got
        .read
        .products
        .placed
        .iter()
        .map(|p| {
            p.world
                .placed()
                .unwrap()
                .apply(Point3::new(0.0, 0.0, 0.0))
                .x
        })
        .collect();
    assert_eq!(at, [0.0, 10.0]);
}

/// A mirrored copy is the same body placed by a map that turns its sides over: the wedge's centre
/// is on the other side of x = 0.
#[test]
fn a_mirrored_copy() {
    let records = format!(
        "{}#40=RIGHT_ANGULAR_WEDGE('',#30,10.,20.,30.,4.);
#41=SHAPE_REPRESENTATION('',(#40),#14);
#42=REPRESENTATION_MAP(#30,#41);
#43=MAPPED_ITEM('',#42,#44);
#44=CARTESIAN_TRANSFORMATION_OPERATOR_3D('','',#45,#46,#32,1.,#33);
#45=DIRECTION('',(-1.,0.,0.));
#46=DIRECTION('',(0.,1.,0.));",
        PLAIN.records()
    );
    let got = read(&part(Unit::Mm, "#43", &records));
    let ([b], [p]) = (&got.built[..], &got.read.products.placed[..]) else {
        panic!("{:?}, {:?}", got.unbuilt, got.read.products.placed);
    };
    // The mean width at y: 10 - 6 y / 20. Its square's half over the volume is the centre in x.
    let area = 140.0;
    let x = (10.0 * 10.0 + 10.0 * 4.0 + 4.0 * 4.0) * 20.0 / 6.0 / area;
    let y = 20.0 * 20.0 * (10.0 + 2.0 * 4.0) / 6.0 / area;
    let own = measure(&b.body).centroid().unwrap();
    let at = p.world.placed().unwrap().apply(own);
    for (got, want) in [(own.x, x), (own.y, y), (own.z, 15.0)] {
        near(got, want, 100.0, "its own");
    }
    for (got, want) in [(at.x, -x), (at.y, y), (at.z, 15.0)] {
        near(got, want, 100.0, "mirrored");
    }
}

/// The volume a file states of a part is compared with that of its solids, these among them.
#[test]
fn a_stated_volume_is_compared() {
    for (volume, right) in [("6.", true), ("7.", false)] {
        let records = format!(
            "{}#40={BLOCK};
#41=PROPERTY_DEFINITION('geometric validation property','',#8);
#42=PROPERTY_DEFINITION_REPRESENTATION(#41,#43);
#43=REPRESENTATION('volume',(#44),#14);
#44=MEASURE_REPRESENTATION_ITEM('volume measure',VOLUME_MEASURE({volume}),#45);
#45=(DERIVED_UNIT((#46))NAMED_UNIT(*)VOLUME_UNIT());
#46=DERIVED_UNIT_ELEMENT(#10,3.);",
            PLAIN.records()
        );
        let text = part(Unit::Mm, "#40", &records);
        let body = &read(&text).built[0].body;
        let m = measure(body);
        let c = m.centroid().unwrap();
        let measured = Measured {
            volume: m.volume,
            area: m.area,
            shells: 1,
            centroid: [c.x, c.y, c.z],
            closed: true,
        };
        let parts = [PartBodies {
            definition: 7,
            name: String::from("part"),
            assembly: false,
            items: vec![PartItem {
                item: 40,
                body: Some(0),
            }],
        }];
        let measured = BTreeMap::from([(0, measured)]);
        let said = compare(&exchange(&text), &Found::new(&parts, &measured)).outcome();
        assert_eq!(said == Outcome::Matches, right, "{volume}: {said:?}");
        assert_eq!(matches!(said, Outcome::Differs { .. }), !right, "{said:?}");
    }
}

/// A block a part has as construction geometry is no body of the part, and is built as the others
/// of its kind.
#[test]
fn a_solid_of_construction_geometry() {
    let records = format!(
        "{}#40={BLOCK};
#41=CONSTRUCTIVE_GEOMETRY_REPRESENTATION('',(#40),#14);
#42=CONSTRUCTIVE_GEOMETRY_REPRESENTATION_RELATIONSHIP('','',#20,#41);",
        PLAIN.records()
    );
    let got = read(&part(Unit::Mm, "#30", &records));
    assert!(got.built.is_empty());
    assert_eq!(got.construction.len(), 1);
    assert_eq!(got.construction[0].body.faces().count(), 6);
}
