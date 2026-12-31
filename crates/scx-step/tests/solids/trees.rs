// Written for solidcorex. Apache-2.0.
//! The solids of trees (`CSG_SOLID`) that are one primitive, beside what [`primitives`] checks of
//! each: placed by mapped items, and what they are refused for, at the node that has the fault.
//! [`operations`] has the trees with more nodes.
//!
//! [`primitives`]: super::primitives
//! [`operations`]: super::operations

use scx_p21::P21Error;
use scx_step::BuildError;

use super::faults::{beside, fault};
use super::*;

/// The entity and the name of the innermost fault of `why`, and the entities it is within.
fn at(why: &P21Error) -> (Vec<u64>, u64, &'static str) {
    let (mut within, mut why) = (Vec::new(), why);
    while let P21Error::Within { id, source } = why {
        within.push(*id);
        why = source;
    }
    (within, why.id().unwrap(), why.name())
}

/// A shape of trees that mapped items copy, plain and turned: read once, and placed by each.
#[test]
fn a_tree_is_placed_by_mapped_items() {
    let records = format!(
        "{}#40=CSG_SOLID('{NAME}',#41);
#41=BLOCK('',#30,10.,20.,30.);
#42=CSG_SHAPE_REPRESENTATION('',(#40,#30),#14);
#43=REPRESENTATION_MAP(#30,#42);
#44=MAPPED_ITEM('',#43,#30);
#45=MAPPED_ITEM('',#43,#46);
#46=AXIS2_PLACEMENT_3D('',#47,#48,#49);
#47=CARTESIAN_POINT('',(100.,0.,0.));
#48=DIRECTION('',(1.,2.,2.));
#49=DIRECTION('',(2.,1.,-2.));
",
        PLAIN.records()
    );
    for unit in [Unit::Mm, Unit::Inch] {
        let got = read(&part(unit, "#44,#45", &records));
        assert_eq!(got.read.report.warnings, []);
        let [b] = &got.built[..] else {
            panic!("{} bodies", got.built.len());
        };
        assert_eq!((b.entity, &b.name[..]), (40, NAME));
        let full = run(|cx| check(&b.body, cx, Scope::Full)).unwrap();
        assert!(
            full.list.is_empty() && full.undecided.is_empty(),
            "{full:?}"
        );
        let (m, mm) = (measure(&b.body), unit.mm());
        let volume = 6000.0 * mm * mm * mm;
        near(m.volume, volume, volume, "volume");
        let turned = Place {
            at: [100.0, 0.0, 0.0],
            ..TURNED
        };
        let placed = &got.read.products.placed;
        assert_eq!(placed.len(), 2);
        for (p, place) in placed.iter().zip([PLAIN, turned]) {
            let c = p.world.placed().unwrap().apply(m.centroid().unwrap());
            let want = place.point([5.0, 10.0, 15.0]).map(|c| c * mm);
            for (got, want) in [c.x, c.y, c.z].into_iter().zip(want) {
                near(got, want, 100.0 * mm, "centroid");
            }
        }
    }
}

/// What is no tree of one primitive is skipped with the number of the node that has the fault, and
/// neither it nor what stands in it is said to be unused as well.
#[test]
fn a_tree_that_is_none() {
    for (record, node, name) in [
        // The root: left out, not in the file, the solid itself, and solids that are no root.
        ("CSG_SOLID('',$)", 40, "bad_param"),
        ("CSG_SOLID('')", 40, "bad_param"),
        ("CSG_SOLID('',#999)", 999, "missing"),
        ("CSG_SOLID('',#40)", 40, "wrong_type"),
        (
            "CSG_SOLID('',#41);\n#41=CSG_SOLID('',#40)",
            41,
            "wrong_type",
        ),
        ("CSG_SOLID('',#30)", 30, "wrong_type"),
        (
            "CSG_SOLID('',#41);\n#41=EXTRUDED_AREA_SOLID('',#42,#33,3.);
#42=CURVE_BOUNDED_SURFACE('',$,(),.T.)",
            41,
            "wrong_type",
        ),
        // A primitive that is not read.
        (
            "CSG_SOLID('',#41);\n#41=ELLIPSOID('',#30,1.,2.,3.)",
            41,
            "unsupported_entity",
        ),
        // The primitive's own faults.
        (
            "CSG_SOLID('',#41);\n#41=BLOCK('',#30,10.,0.,30.)",
            41,
            "solid_size",
        ),
        (
            "CSG_SOLID('',#41);\n#41=BLOCK('',#31,10.,20.,30.)",
            31,
            "wrong_type",
        ),
        (
            "CSG_SOLID('',#41);\n#41=BLOCK('',#42,1.,1.,1.);
#42=AXIS2_PLACEMENT_3D('',#32,#33,#33)",
            41,
            "solid_placement",
        ),
    ] {
        let why = fault(&beside(record));
        let (within, entity, what) = at(&why);
        assert_eq!((entity, what), (node, name), "{record}: {why:?}");
        let outer = within.first().copied().unwrap_or(entity);
        assert_eq!(outer, 40, "{record}: {why:?}");
    }
}

/// A primitive its constructor refuses is named by the build, not the solid of its tree.
#[test]
fn a_tree_that_cannot_be_built() {
    let got = read(&beside(
        "CSG_SOLID('',#41);\n#41=BLOCK('',#30,10.,20.,1.E-7)",
    ));
    assert_eq!(got.built.len(), 1);
    assert_eq!(got.built[0].entity, 100);
    assert!(got.read.skipped.is_empty());
    assert_eq!(unused(&got.read.report), []);
    let [unbuilt] = &got.unbuilt[..] else {
        panic!("{:?}", got.unbuilt);
    };
    assert_eq!(unbuilt.entity, 40);
    assert!(matches!(unbuilt.why, BuildError::Solid { entity: 41, .. }));
    assert_eq!(unbuilt.why.name(), "size");
}

/// A primitive that is listed too, or that two trees have, is a body for each of them.
#[test]
fn a_primitive_of_several() {
    let records = format!(
        "{}#40=CSG_SOLID('a',#41);\n#41=BLOCK('b',#30,1.,2.,3.);\n#42=CSG_SOLID('c',#41);",
        PLAIN.records()
    );
    let got = read(&part(Unit::Mm, "#40,#41,#42", &records));
    let names: Vec<_> = got.built.iter().map(|b| (&b.name[..], b.number)).collect();
    assert_eq!(names, [("a", 0), ("b", 1), ("c", 2)]);
    assert_eq!(got.read.report.warnings, []);
}

/// The name and the colour of the body are those of the `CSG_SOLID`. What the file says of the
/// primitive stays under the primitive's own number, and is not taken for the body's.
#[test]
fn whose_name_and_colour() {
    let of = |solid: u64| RED.replace(",#40);", &format!(",#{solid});"));
    // The second look, of the primitive, in green.
    let green = of(41)
        .replace("#5", "#15")
        .replace("'red',1.,0.", "'green',0.,1.");
    let (red, green_rgb) = ([1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    for (looks, tree, primitive) in [
        (of(40), Some(red), None),
        (green.clone(), None, Some(green_rgb)),
        (of(40) + &green, Some(red), Some(green_rgb)),
    ] {
        let records = format!(
            "{}#40=CSG_SOLID('{NAME}',#41);\n#41=BLOCK('other',#30,1.,2.,3.);\n{looks}",
            PLAIN.records()
        );
        let text = part(Unit::Mm, "#40", &records);
        let got = read(&text);
        let [b] = &got.built[..] else {
            panic!("{} bodies", got.built.len());
        };
        assert_eq!((b.entity, &b.name[..]), (40, NAME));
        assert_eq!(got.read.report.warnings, []);
        let styles = scx_step::presentation::presentation(&exchange(&text)).styles;
        let colour = |id: u64| styles.get(&id).map(|s| s.colour);
        assert_eq!((colour(40), colour(41)), (tree, primitive));
    }
}

/// A ring whose hole the constructor would close is named, not the solid of its tree.
#[test]
fn a_ring_of_a_tree_that_closes() {
    let got = read(&beside(
        "CSG_SOLID('',#41);\n#41=TORUS('',#31,10.,9.9999999)",
    ));
    assert_eq!(got.built.len(), 1);
    let [unbuilt] = &got.unbuilt[..] else {
        panic!("{:?}", got.unbuilt);
    };
    assert_eq!(unbuilt.entity, 40);
    let why = &unbuilt.why;
    assert!(
        matches!(why, BuildError::RingCloses { entity: 41, .. }),
        "{why:?}"
    );
}
