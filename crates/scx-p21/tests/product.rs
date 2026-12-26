// Derived from solidcore `solidcore/crates/solidcore-record/src/step/product/tests.rs` at
// commit 03e16c9ee766de5b9b1ced845e5149d62ff493b8 (its own origin: SolidCraft's
// `crates/kernel/src/step_in/tests.rs`, MIT OR Apache-2.0).
// Upstream record (verbatim from that file): The product structure, one case at a time: a
// part, an assembly with a shared sub-assembly, mapped items, colours, names with escapes,
// and what is refused. Lengths are the file's numbers times the context's unit, written as
// the same products, so every comparison is exact.
// Changes: an integration test of `scx_p21::product`; `file` builds the exchange with
// `scx_p21::parse` and checks its `Warning::DuplicateId`s (was `Exchange::duplicates`);
// `refused` returns the `P21Error`, and the new `at` builds one, so `refusals_say_why`,
// `nesting_is_bounded` and `a_sub_assembly_shared_at_every_level_is_read_once` assert typed
// causes naming the instance at fault where the pin compared strings (the latter two also
// check the new causes' text); `an_assembly_with_a_shared_sub_assembly` expects `Node`s (the
// pin's `Instance`); `an_operator_written_without_its_description` cites no issue; new:
// `transform_items_written_the_other_way_round`. Refusals met inside another instance
// expect the path to them (`within`, new) where the pin's message carried a prefix.
//! The product structure (ISO 10303-41, -43, -44, -46) one case at a time: a part, an
//! assembly with a shared sub-assembly, mapped items, colours, names with escapes, and what is
//! refused, as typed causes naming the instance at fault. Lengths are the file's numbers times
//! the context's unit, written as the same products, so every comparison is exact.

#![allow(
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::fmt::Write as _;

use scx_p21::error::{EntityCause, Limit, Warning};
use scx_p21::part42::geom::Placement;
use scx_p21::product::{
    BodyKind, Colour, Definition, Frame, Item, ItemKind, Link, MAX_ASSEMBLY_DEPTH, MAX_VISITS,
    Node, Operator, Product, ProductStructure, Representation, RepresentationMap, Side, StyledItem,
    SurfaceStyle, Transformation, pre_defined_rgb, read, read_assuming,
};
use scx_p21::units::{Context, MissingUnits, Unit, UnitsFault};
use scx_p21::{Exchange, P21Error, parse};

/// The refusal of `#id` for `cause`.
fn at(id: u64, cause: EntityCause) -> P21Error {
    P21Error::entity(id, cause)
}

/// `leaf`, met through the instances of `path`, the instance read first.
fn within(path: &[u64], leaf: P21Error) -> P21Error {
    path.iter()
        .rev()
        .fold(leaf, |source, &id| P21Error::Within {
            id,
            source: Box::new(source),
        })
}

fn file(data: &str) -> Exchange {
    let t = format!(
        "ISO-10303-21;\nHEADER;FILE_SCHEMA(('AUTOMOTIVE_DESIGN'));ENDSEC;\nDATA;\n{data}\nENDSEC;\nEND-ISO-10303-21;\n"
    );
    match parse(&t) {
        Ok(p) => {
            let twice: Vec<_> = p
                .warnings
                .iter()
                .filter(|w| matches!(w, Warning::DuplicateId { .. }))
                .collect();
            assert!(twice.is_empty(), "ids defined twice: {twice:?}\n{t}");
            p.exchange
        }
        Err(e) => panic!("{}\n{t}", e.one_line()),
    }
}

fn structure(data: &str) -> ProductStructure {
    read(&file(data)).unwrap_or_else(|e| panic!("{}", e.one_line()))
}

/// What the structure of `data` leaves out.
fn left_out(data: &str) -> Vec<P21Error> {
    structure(data).left_out
}

/// The application contexts and a body: #8, #9, the solid #101 'Cube' (its shell #100 empty:
/// the product structure does not read topology).
const BASE: &str = "#8=PRODUCT_DEFINITION_CONTEXT('part definition',#9,'design');\
#9=APPLICATION_CONTEXT('');#100=CLOSED_SHELL('',());#101=MANIFOLD_SOLID_BREP('Cube',#100);\n";

/// A geometric context `#id` in the length unit `unit` (#id+2), radians (#id+3) and an
/// uncertainty of 1e-6 in that unit (#id+1).
fn context(id: u64, unit: &str) -> String {
    format!(
        "#{id}=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#{}))GLOBAL_UNIT_ASSIGNED_CONTEXT((#{},#{}))REPRESENTATION_CONTEXT('',''));\n#{}=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-6),#{},'','');\n#{}={unit};\n#{}=(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.));\n",
        id + 1,
        id + 2,
        id + 3,
        id + 1,
        id + 2,
        id + 2,
        id + 3
    )
}

const MM: &str = "(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.))";
const CM: &str = "(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.CENTI.,.METRE.))";
/// Millimetres per centimetre as `units` forms it (prefix times metre).
const CM_MM: f64 = 1e-2 * 1000.0;

/// A product `name` and its definition `#pd`: `PRODUCT` #pd+1, `PRODUCT_CONTEXT` #pd+2, formation
/// #pd+3, `PRODUCT_DEFINITION_SHAPE` #pd+4.
fn product(pd: u64, name: &str) -> String {
    format!(
        "#{}=PRODUCT('{name}','{name}','',(#{}));\n#{}=PRODUCT_CONTEXT('',#9,'mechanical');\n#{}=PRODUCT_DEFINITION_FORMATION('','',#{});\n#{pd}=PRODUCT_DEFINITION('design','',#{},#8);\n#{}=PRODUCT_DEFINITION_SHAPE('','',#{pd});\n",
        pd + 1,
        pd + 2,
        pd + 2,
        pd + 3,
        pd + 1,
        pd + 3,
        pd + 4
    )
}

fn mm(len: f64) -> Context {
    Context {
        length: Unit::Named(len),
        angle: Unit::Named(1.0),
        distances: vec![(1.0E-6, Some(len))],
        undefined_prefixes: vec![],
        unreadable: vec![],
        unreadable_distances: vec![],
    }
}

fn product_of(entity: u64, name: &str) -> Product {
    Product {
        entity,
        id: name.into(),
        name: name.into(),
        description: String::new(),
    }
}

fn placement(origin: [f64; 3], axis: Option<[f64; 3]>, ref_direction: Option<[f64; 3]>) -> Frame {
    Frame::Placement(Placement {
        origin,
        axis,
        ref_direction,
    })
}

/// A part in inches with a colour: SolidCraft's `hand_written_part_in_inches_with_colour`. The
/// definition's shape is an empty representation linked to the one with the solid.
#[test]
fn a_part() {
    let mut t = String::from(BASE);
    t += &context(
        20,
        "(CONVERSION_BASED_UNIT('INCH',#30)LENGTH_UNIT()NAMED_UNIT(*));\n#30=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#31);\n#31=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.))",
    );
    t += &product(50, "Widget");
    t += "#60=ADVANCED_BREP_SHAPE_REPRESENTATION('brep',(#101,#65),#20);\n#61=SHAPE_DEFINITION_REPRESENTATION(#54,#62);\n#62=SHAPE_REPRESENTATION('',(),#20);\n#63=SHAPE_REPRESENTATION_RELATIONSHIP('','',#62,#60);\n";
    t += "#65=AXIS2_PLACEMENT_3D('',#66,$,$);\n#66=CARTESIAN_POINT('',(0.,0.,0.));\n";
    t += "#70=STYLED_ITEM('',(#71),#101);\n#71=PRESENTATION_STYLE_ASSIGNMENT((#72));\n#72=SURFACE_STYLE_USAGE(.BOTH.,#73);\n#73=SURFACE_SIDE_STYLE('',(#74));\n#74=SURFACE_STYLE_FILL_AREA(#75);\n#75=FILL_AREA_STYLE('',(#76));\n#76=FILL_AREA_STYLE_COLOUR('',#77);\n#77=COLOUR_RGB('',1.,0.5,0.);\n";
    let inch = std::sync::Arc::new(mm(25.4 * 1.0));
    assert_eq!(
        structure(&t),
        ProductStructure {
            products: vec![product_of(51, "Widget")],
            definitions: vec![Definition {
                entity: 50,
                id: "design".into(),
                description: String::new(),
                formation: Some(53),
                revision: String::new(),
                formation_description: String::new(),
                product: Some(0),
                shapes: vec![1],
            }],
            representations: vec![
                Representation {
                    entity: 60,
                    kind: "ADVANCED_BREP_SHAPE_REPRESENTATION".into(),
                    name: "brep".into(),
                    items: vec![
                        Item {
                            entity: 101,
                            name: "Cube".into(),
                            kind: ItemKind::Body(BodyKind::ManifoldSolidBrep),
                        },
                        Item {
                            entity: 65,
                            name: String::new(),
                            kind: ItemKind::Other("AXIS2_PLACEMENT_3D".into()),
                        },
                    ],
                    context: Some(20),
                    units: inch.clone(),
                },
                Representation {
                    entity: 62,
                    kind: "SHAPE_REPRESENTATION".into(),
                    name: String::new(),
                    items: Vec::new(),
                    context: Some(20),
                    units: inch,
                },
            ],
            maps: Vec::new(),
            links: vec![Link {
                entity: 63,
                rep_1: 1,
                rep_2: 0,
                transformation: None,
                construction: false,
            }],
            occurrences: Vec::new(),
            roots: vec![0],
            styles: vec![StyledItem {
                entity: 70,
                name: String::new(),
                item: 101,
                overrides: None,
                surface: vec![SurfaceStyle {
                    side: Side::Both,
                    fill: Some(Colour::Rgb {
                        name: String::new(),
                        rgb: [1.0, 0.5, 0.0],
                    }),
                    rendering: None,
                    transparency: None,
                }],
                curve: Vec::new(),
            }],
            placing: Vec::new(),
            construction: Vec::new(),
            unlocated: Vec::new(),
            left_out: Vec::new(),
        }
    );
}

/// A solid outside any product: its representation is still read, and nothing else.
#[test]
fn a_loose_solid() {
    let mut t = String::from(BASE);
    t += &context(20, MM);
    t += "#60=MANIFOLD_SURFACE_SHAPE_REPRESENTATION('',(#101),#20);\n";
    let s = structure(&t);
    assert_eq!(
        (s.products.len(), s.definitions.len(), s.roots.len()),
        (0, 0, 0)
    );
    assert_eq!(s.representations.len(), 1);
    assert_eq!(s.representations[0].entity, 60);
    assert_eq!(*s.representations[0].units, mm(1e-3 * 1000.0));
}

/// The occurrence `#n` of `child` in `parent` placed by an `ITEM_DEFINED_TRANSFORMATION` of
/// `item_1` (in `rep_1`) onto `item_2` (in `rep_2`): NAUO #n, its PDS #n+1, the transformation
/// #n+2, the relationship #n+3, the CDSR #n+4.
fn occurrence(
    n: u64,
    name: &str,
    parent: u64,
    child: u64,
    reps: (u64, u64),
    items: (u64, u64),
) -> String {
    let mut t = String::new();
    let _ = write!(
        t,
        "#{n}=NEXT_ASSEMBLY_USAGE_OCCURRENCE('{n}','{name}','',#{parent},#{child},$);\n\
#{}=PRODUCT_DEFINITION_SHAPE('','',#{n});\n\
#{}=ITEM_DEFINED_TRANSFORMATION('','',#{},#{});\n\
#{}=(REPRESENTATION_RELATIONSHIP('','',#{},#{})REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION(#{})SHAPE_REPRESENTATION_RELATIONSHIP());\n\
#{}=CONTEXT_DEPENDENT_SHAPE_REPRESENTATION(#{},#{});\n",
        n + 1,
        n + 2,
        items.0,
        items.1,
        n + 3,
        reps.0,
        reps.1,
        n + 2,
        n + 4,
        n + 3,
        n + 1
    );
    t
}

/// Top uses Sub twice and Part once; Sub uses Part once. Sub's placements are in centimetres,
/// Top's and Part's in millimetres. Four occurrences, six instances; the transformation is the
/// two placements as written, each in its representation's unit.
#[test]
fn an_assembly_with_a_shared_sub_assembly() {
    let mut t = String::from(BASE);
    t += &context(20, CM);
    t += &context(30, MM);
    t += &product(50, "Top");
    t += &product(70, "Sub");
    t += &product(90, "Part");
    // Top (mm): its own frame #161 and the places of its three components #163, #165, #167.
    t += "#160=SHAPE_REPRESENTATION('Top',(#161,#163,#165,#167),#30);\n#162=SHAPE_DEFINITION_REPRESENTATION(#54,#160);\n";
    t += "#161=AXIS2_PLACEMENT_3D('',#1610,$,$);\n#1610=CARTESIAN_POINT('',(0.,0.,0.));\n";
    t += "#163=AXIS2_PLACEMENT_3D('',#1630,#1631,#1632);\n#1630=CARTESIAN_POINT('',(100.,0.,0.));\n#1631=DIRECTION('',(0.,0.,1.));\n#1632=DIRECTION('',(0.,2.,0.));\n";
    t += "#165=AXIS2_PLACEMENT_3D('',#1650,$,$);\n#1650=CARTESIAN_POINT('',(0.,100.,0.));\n";
    t += "#167=AXIS2_PLACEMENT_3D('',#1670,$,$);\n#1670=CARTESIAN_POINT('',(0.,0.,100.));\n";
    // Sub (cm): its frame #171 and the place of its part #173.
    t += "#170=SHAPE_REPRESENTATION('Sub',(#171,#173),#20);\n#172=SHAPE_DEFINITION_REPRESENTATION(#74,#170);\n";
    t += "#171=AXIS2_PLACEMENT_3D('',#1710,$,$);\n#1710=CARTESIAN_POINT('',(1.,2.,3.));\n";
    t += "#173=AXIS2_PLACEMENT_3D('',#1730,$,$);\n#1730=CARTESIAN_POINT('',(5.,0.,0.));\n";
    // Part (mm): the solid and its frame.
    t += "#180=ADVANCED_BREP_SHAPE_REPRESENTATION('Part',(#101,#181),#30);\n#182=SHAPE_DEFINITION_REPRESENTATION(#94,#180);\n";
    t += "#181=AXIS2_PLACEMENT_3D('',#1810,$,$);\n#1810=CARTESIAN_POINT('',(0.,0.,0.));\n";
    t += &occurrence(600, "Sub:1", 50, 70, (170, 160), (171, 163));
    t += &occurrence(610, "Sub:2", 50, 70, (170, 160), (171, 165));
    t += &occurrence(620, "Part:1", 70, 90, (180, 170), (181, 173));
    t += &occurrence(630, "Part:2", 50, 90, (180, 160), (181, 167));
    let s = structure(&t);
    assert_eq!(
        s.products,
        [
            product_of(51, "Top"),
            product_of(71, "Sub"),
            product_of(91, "Part")
        ]
    );
    // Representations in id order: #160 Top, #170 Sub, #180 Part.
    let shapes: Vec<_> = s
        .definitions
        .iter()
        .map(|d| (d.entity, d.product, d.shapes.clone()))
        .collect();
    assert_eq!(
        shapes,
        [
            (50, Some(0), vec![0]),
            (70, Some(1), vec![1]),
            (90, Some(2), vec![2])
        ]
    );
    assert_eq!(s.roots, [0]);
    let occ: Vec<_> = s
        .occurrences
        .iter()
        .map(|o| {
            (
                o.entity,
                o.id.as_str(),
                o.name.as_str(),
                o.parent,
                o.child,
                o.placements.clone(),
            )
        })
        .collect();
    assert_eq!(
        occ,
        [
            (600, "600", "Sub:1", 0, 1, vec![0]),
            (610, "610", "Sub:2", 0, 1, vec![1]),
            (620, "620", "Part:1", 1, 2, vec![2]),
            (630, "630", "Part:2", 0, 2, vec![3]),
        ]
    );
    assert_eq!(s.occurrences[0].reference_designator, None);
    // Sub:1: Sub's frame (cm: 1, 2, 3 → 10, 20, 30 mm) onto Top's place for it, as written.
    assert_eq!(
        s.links[0],
        Link {
            entity: 603,
            rep_1: 1,
            rep_2: 0,
            transformation: Some(Transformation::Items {
                entity: 602,
                item_1: placement([1.0 * CM_MM, 2.0 * CM_MM, 3.0 * CM_MM], None, None),
                item_2: placement(
                    [100.0, 0.0, 0.0],
                    Some([0.0, 0.0, 1.0]),
                    Some([0.0, 2.0, 0.0])
                ),
            }),
            construction: false,
        }
    );
    // Part:1: Part's frame (mm) onto Sub's place for it (cm: 5 → 50 mm).
    assert_eq!(
        s.links[2].transformation,
        Some(Transformation::Items {
            entity: 622,
            item_1: placement([0.0; 3], None, None),
            item_2: placement([5.0 * CM_MM, 0.0, 0.0], None, None),
        })
    );
    // Expanded: Top; Sub:1 with its Part:1; Sub:2 with its Part:1; Part:2.
    let inst = s.instances();
    assert!(inst.left_out.is_empty(), "{:?}", inst.left_out);
    assert_eq!(
        inst.nodes,
        [
            Node {
                definition: 0,
                occurrence: None,
                parent: None
            },
            Node {
                definition: 1,
                occurrence: Some(0),
                parent: Some(0)
            },
            Node {
                definition: 2,
                occurrence: Some(2),
                parent: Some(1)
            },
            Node {
                definition: 1,
                occurrence: Some(1),
                parent: Some(0)
            },
            Node {
                definition: 2,
                occurrence: Some(2),
                parent: Some(3)
            },
            Node {
                definition: 2,
                occurrence: Some(3),
                parent: Some(0)
            },
        ]
    );
}

/// SolidCraft's `exponential_assemblies_are_bounded`: P0 uses P1 twice, P1 uses P2 twice, … 30
/// levels. Reading is linear (31 definitions, 60 occurrences); expanding stops at
/// [`MAX_VISITS`] instances, the rest left out and said once (the pin's walk, row PF5012).
/// Three levels expand to 1 + 2 + 4 + 8 instances.
#[test]
fn a_sub_assembly_shared_at_every_level_is_read_once() {
    let levels = |n: u64| {
        let mut t = String::from(BASE);
        for l in 0..=n {
            t += &product(1000 + l * 10, &format!("P{l}"));
            if l < n {
                for k in 0..2 {
                    let _ = writeln!(
                        t,
                        "#{}=NEXT_ASSEMBLY_USAGE_OCCURRENCE('','','',#{},#{},$);",
                        2000 + l * 10 + k,
                        1000 + l * 10,
                        1000 + (l + 1) * 10
                    );
                }
            }
        }
        t
    };
    let s = structure(&levels(30));
    assert_eq!(
        (s.definitions.len(), s.occurrences.len(), s.roots.clone()),
        (31, 60, vec![0])
    );
    let expanded = s.instances();
    assert_eq!(expanded.nodes.len(), MAX_VISITS);
    assert_eq!(
        expanded.left_out,
        [P21Error::Exhausted(Limit::TooManyInstances {
            id: 1000,
            limit: MAX_VISITS
        })]
    );
    assert_eq!(
        Limit::TooManyInstances { id: 3, limit: 7 }.to_string(),
        "#3: expands to more than 7 instances"
    );
    let three = structure(&levels(3)).instances();
    assert_eq!((three.nodes.len(), three.left_out.len()), (15, 0));
}

/// A representation placed twice by `MAPPED_ITEM`s: once by a placement, once by a
/// non-uniform operator. The map's origin is in the mapped representation's unit (inches), each
/// target in the unit of the representation that lists it (millimetres).
#[test]
fn mapped_items() {
    let mut t = String::from(BASE);
    t += &context(20, MM);
    t += &context(
        30,
        "(CONVERSION_BASED_UNIT('INCH',#40)LENGTH_UNIT()NAMED_UNIT(*));\n#40=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#41);\n#41=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.))",
    );
    t += &product(50, "Holder");
    t += "#60=SHAPE_REPRESENTATION('',(#110,#115),#20);\n#61=SHAPE_DEFINITION_REPRESENTATION(#54,#60);\n";
    t += "#110=MAPPED_ITEM('first',#111,#112);\n#111=REPRESENTATION_MAP(#113,#120);\n";
    t += "#112=AXIS2_PLACEMENT_3D('',#1120,#1121,$);\n#1120=CARTESIAN_POINT('',(5.,0.,0.));\n#1121=DIRECTION('',(0.,0.,-1.));\n";
    t += "#113=AXIS2_PLACEMENT_3D('',#1130,$,$);\n#1130=CARTESIAN_POINT('',(1.,0.,0.));\n";
    t += "#115=MAPPED_ITEM('second',#111,#116);\n";
    t += "#116=CARTESIAN_TRANSFORMATION_OPERATOR_3D_NON_UNIFORM('','',#1161,$,#1160,2.,$,$,3.);\n#1160=CARTESIAN_POINT('',(0.,7.,0.));\n#1161=DIRECTION('',(0.,1.,0.));\n";
    t += "#120=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#101,#113),#30);\n";
    let s = structure(&t);
    assert_eq!(
        s.representations[0].items,
        [
            Item {
                entity: 110,
                name: "first".into(),
                kind: ItemKind::Mapped {
                    map: 0,
                    target: placement([5.0, 0.0, 0.0], Some([0.0, 0.0, -1.0]), None),
                },
            },
            Item {
                entity: 115,
                name: "second".into(),
                kind: ItemKind::Mapped {
                    map: 0,
                    target: Frame::Operator(Operator {
                        axis1: Some([0.0, 1.0, 0.0]),
                        axis2: None,
                        axis3: None,
                        origin: [0.0, 7.0, 0.0],
                        scale: Some(2.0),
                        scale2: None,
                        scale3: Some(3.0),
                    }),
                },
            },
        ]
    );
    assert_eq!(
        s.maps,
        [RepresentationMap {
            entity: 111,
            origin: placement([1.0 * (25.4 * 1.0), 0.0, 0.0], None, None),
            representation: 1,
        }]
    );
    assert_eq!(s.representations[1].entity, 120);
    assert_eq!(
        s.representations[1].items[0].kind,
        ItemKind::Body(BodyKind::ManifoldSolidBrep)
    );
}

/// Some writers leave an operator's description out (`'',axis1,...`), and some write all three
/// labels (`'','','',axis1,...`, the pin's #24325): the operator reads the same written any of
/// those ways, uniform or not, with its axes and scales unset or set.
#[test]
fn an_operator_written_without_its_description() {
    let target = |op: &str| {
        let mut t = String::from(BASE);
        t += &context(20, MM);
        t += &product(50, "Holder");
        t += "#60=SHAPE_REPRESENTATION('',(#110),#20);\n#61=SHAPE_DEFINITION_REPRESENTATION(#54,#60);\n";
        t += "#110=MAPPED_ITEM('',#111,#116);\n#111=REPRESENTATION_MAP(#113,#120);\n";
        t += "#113=AXIS2_PLACEMENT_3D('',#1130,$,$);\n#1130=CARTESIAN_POINT('',(0.,0.,0.));\n";
        t += "#116=CARTESIAN_TRANSFORMATION_OPERATOR_3D";
        t += op;
        t += ";\n";
        t += "#1160=CARTESIAN_POINT('',(0.,7.,0.));\n#1161=DIRECTION('',(0.,1.,0.));\n";
        t += "#120=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#101,#113),#20);\n";
        match &structure(&t).representations[0].items[0].kind {
            ItemKind::Mapped { target, .. } => target.clone(),
            k => panic!("{k:?}"),
        }
    };
    let operator = |axis1, scale, scale3| {
        Frame::Operator(Operator {
            axis1,
            axis2: None,
            axis3: None,
            origin: [0.0, 7.0, 0.0],
            scale,
            scale2: None,
            scale3,
        })
    };
    for (op, want) in [
        (
            "_NON_UNIFORM('','',#1161,$,#1160,2.,$,$,3.)",
            operator(Some([0.0, 1.0, 0.0]), Some(2.0), Some(3.0)),
        ),
        (
            "_NON_UNIFORM('',#1161,$,#1160,2.,$,$,3.)",
            operator(Some([0.0, 1.0, 0.0]), Some(2.0), Some(3.0)),
        ),
        (
            "_NON_UNIFORM('',$,$,#1160,$,$,$,$)",
            operator(None, None, None),
        ),
        (
            "_NON_UNIFORM('','','',#1161,$,#1160,2.,$,$,3.)",
            operator(Some([0.0, 1.0, 0.0]), Some(2.0), Some(3.0)),
        ),
        (
            "('','','',#1161,$,#1160,2.,$)",
            operator(Some([0.0, 1.0, 0.0]), Some(2.0), None),
        ),
        ("('','','',$,$,#1160,$,$)", operator(None, None, None)),
        ("('','',$,$,#1160,$,$)", operator(None, None, None)),
        ("('',$,$,#1160,$,$)", operator(None, None, None)),
        (
            "('',#1161,$,#1160,2.,$)",
            operator(Some([0.0, 1.0, 0.0]), Some(2.0), None),
        ),
    ] {
        assert_eq!(target(op), want, "{op}");
    }
}

/// Colours on a body and on a face: a fill colour, a rendering colour with a transparency, a
/// pre-defined colour, one ISO 10303-46 does not name, a curve style's colour, and an override.
#[test]
fn colours_of_bodies_and_faces() {
    let mut t = String::from(BASE);
    t += "#102=ADVANCED_FACE('',(),#103,.T.);\n#103=PLANE('',$);\n";
    // The body: fill colour and the curve colour of its edges.
    t += "#70=STYLED_ITEM('body',(#71,#78),#101);\n#71=PRESENTATION_STYLE_ASSIGNMENT((#72));\n#72=SURFACE_STYLE_USAGE(.POSITIVE.,#73);\n#73=SURFACE_SIDE_STYLE('',(#74));\n#74=SURFACE_STYLE_FILL_AREA(#75);\n#75=FILL_AREA_STYLE('',(#76));\n#76=FILL_AREA_STYLE_COLOUR('',#77);\n#77=COLOUR_RGB('steel',0.2,0.25,1.5);\n";
    t += "#78=PRESENTATION_STYLE_ASSIGNMENT((#79));\n#79=CURVE_STYLE('',#80,POSITIVE_LENGTH_MEASURE(0.1),#81);\n#80=DRAUGHTING_PRE_DEFINED_CURVE_FONT('continuous');\n#81=DRAUGHTING_PRE_DEFINED_COLOUR('black');\n";
    // The face, over the body's style: rendered red, a quarter transparent, filled 'mauve'.
    t += "#90=OVER_RIDING_STYLED_ITEM('face',(#91),#102,#70);\n#91=PRESENTATION_STYLE_ASSIGNMENT((#92));\n#92=SURFACE_STYLE_USAGE(.BOTH.,#93);\n#93=SURFACE_SIDE_STYLE('',(#94,#97));\n";
    t += "#94=SURFACE_STYLE_RENDERING_WITH_PROPERTIES(.NORMAL_SHADING.,#95,(#96));\n#95=DRAUGHTING_PRE_DEFINED_COLOUR('red');\n#96=SURFACE_STYLE_TRANSPARENT(0.25);\n";
    t += "#97=SURFACE_STYLE_FILL_AREA(#98);\n#98=FILL_AREA_STYLE('',(#99));\n#99=FILL_AREA_STYLE_COLOUR('',#89);\n#89=DRAUGHTING_PRE_DEFINED_COLOUR('mauve');\n";
    let s = structure(&t);
    assert_eq!(
        s.styles,
        [
            StyledItem {
                entity: 70,
                name: "body".into(),
                item: 101,
                overrides: None,
                surface: vec![SurfaceStyle {
                    side: Side::Positive,
                    fill: Some(Colour::Rgb {
                        name: "steel".into(),
                        rgb: [0.2, 0.25, 1.5],
                    }),
                    rendering: None,
                    transparency: None,
                }],
                curve: vec![Colour::PreDefined {
                    name: "black".into(),
                    rgb: Some([0.0, 0.0, 0.0]),
                }],
            },
            StyledItem {
                entity: 90,
                name: "face".into(),
                item: 102,
                overrides: Some(70),
                surface: vec![SurfaceStyle {
                    side: Side::Both,
                    fill: Some(Colour::PreDefined {
                        name: "mauve".into(),
                        rgb: None,
                    }),
                    rendering: Some(Colour::PreDefined {
                        name: "red".into(),
                        rgb: Some([1.0, 0.0, 0.0]),
                    }),
                    transparency: Some(0.25),
                }],
                curve: Vec::new(),
            },
        ]
    );
}

/// ISO 10303-46's eight pre-defined colours.
#[test]
fn pre_defined_colours() {
    let names = [
        "red", "green", "blue", "yellow", "magenta", "cyan", "black", "white",
    ];
    let rgb: Vec<_> = names.iter().map(|n| pre_defined_rgb(n)).collect();
    assert_eq!(
        rgb,
        [
            Some([1.0, 0.0, 0.0]),
            Some([0.0, 1.0, 0.0]),
            Some([0.0, 0.0, 1.0]),
            Some([1.0, 1.0, 0.0]),
            Some([1.0, 0.0, 1.0]),
            Some([0.0, 1.0, 1.0]),
            Some([0.0, 0.0, 0.0]),
            Some([1.0, 1.0, 1.0]),
        ]
    );
    assert_eq!(pre_defined_rgb("Red"), None);
}

/// Names keep their escapes decoded, and are not trimmed.
#[test]
fn names_with_escapes() {
    let mut t = String::from(BASE);
    t += "#51=PRODUCT('P-\\X2\\00E9\\X0\\',' B\\X\\E4r ''7'' ','\\X2\\5706\\X0\\',(#52));\n#52=PRODUCT_CONTEXT('',#9,'mechanical');\n#53=PRODUCT_DEFINITION_FORMATION('','R\\X\\FCckl.',#51);\n#50=PRODUCT_DEFINITION('d\\\\1',$,#53,#8);\n";
    t += &product(70, "Child");
    t += "#600=NEXT_ASSEMBLY_USAGE_OCCURRENCE('NAUO1','Gr\\X\\FC\\X\\DFe:1','',#50,#70,'R\\X2\\00E9\\X0\\f');\n";
    let s = structure(&t);
    assert_eq!(
        s.products[0],
        Product {
            entity: 51,
            id: "P-\u{e9}".into(),
            name: " B\u{e4}r '7' ".into(),
            description: "\u{5706}".into(),
        }
    );
    assert_eq!(
        (
            s.definitions[0].id.as_str(),
            s.definitions[0].description.as_str(),
            s.definitions[0].formation_description.as_str()
        ),
        ("d\\1", "", "R\u{fc}ckl.")
    );
    let o = &s.occurrences[0];
    assert_eq!(
        (
            o.id.as_str(),
            o.name.as_str(),
            o.reference_designator.as_deref()
        ),
        ("NAUO1", "Gr\u{fc}\u{df}e:1", Some("R\u{e9}f"))
    );
}

/// A chain of `n` + 1 definitions, each the only component of the one before.
fn chain(n: u64) -> String {
    let mut t = String::from(BASE);
    for l in 0..=n {
        t += &product(1000 + l * 10, &format!("P{l}"));
        if l < n {
            let _ = writeln!(
                t,
                "#{}=NEXT_ASSEMBLY_USAGE_OCCURRENCE('','','',#{},#{},$);",
                5000 + l,
                1000 + l * 10,
                1000 + (l + 1) * 10
            );
        }
    }
    t
}

/// An assembly nested past [`MAX_ASSEMBLY_DEPTH`] is cut there, the definition one level too
/// deep named; the levels above it are expanded (the pin's walk, row PF5012).
#[test]
fn nesting_is_bounded() {
    let depth = MAX_ASSEMBLY_DEPTH as u64;
    let s = structure(&chain(depth)).instances();
    assert_eq!(
        (s.nodes.len(), s.left_out.len()),
        (MAX_ASSEMBLY_DEPTH + 1, 0)
    );
    let deeper = structure(&chain(depth + 1)).instances();
    assert_eq!(deeper.nodes.len(), MAX_ASSEMBLY_DEPTH + 1);
    assert_eq!(
        deeper.left_out,
        [P21Error::Exhausted(Limit::TooDeep {
            id: 1330,
            limit: MAX_ASSEMBLY_DEPTH
        })]
    );
}

/// SolidCraft's `assembly_cycles_are_bounded`: an assembly that uses itself is read; where a
/// root reaches the cycle it is cut at the definition met again, named (the pin's walk, row
/// PF5012); a cycle no root reaches expands to nothing.
#[test]
fn assembly_cycles_are_cut_where_they_are_met() {
    let two = || {
        let mut t = String::from(BASE);
        t += &product(50, "A");
        t += &product(70, "B");
        t
    };
    // A contains B contains A: every definition is a component, so no root.
    let cycle = structure(
        &(two()
            + "#90=NEXT_ASSEMBLY_USAGE_OCCURRENCE('1','','',#50,#70,$);\n#91=NEXT_ASSEMBLY_USAGE_OCCURRENCE('2','','',#70,#50,$);\n"),
    );
    assert!(cycle.roots.is_empty());
    assert_eq!(cycle.instances(), Default::default());
    // R contains A contains B contains A: R, A, B expanded, the second A cut.
    let reached = structure(
        &(two()
            + &product(30, "R")
            + "#89=NEXT_ASSEMBLY_USAGE_OCCURRENCE('0','','',#30,#50,$);\n#90=NEXT_ASSEMBLY_USAGE_OCCURRENCE('1','','',#50,#70,$);\n#91=NEXT_ASSEMBLY_USAGE_OCCURRENCE('2','','',#70,#50,$);\n"),
    )
    .instances();
    assert_eq!(reached.nodes.len(), 3);
    assert_eq!(reached.left_out, [at(50, EntityCause::Cycle)]);
    assert_eq!(EntityCause::Cycle.to_string(), "part of a cycle");
    // R contains A, which uses itself: R and A expanded, the use of A in A cut.
    let itself = structure(
        &(two()
            + &product(30, "R")
            + "#89=NEXT_ASSEMBLY_USAGE_OCCURRENCE('0','','',#30,#50,$);\n#90=NEXT_ASSEMBLY_USAGE_OCCURRENCE('1','','',#50,#50,$);\n"),
    );
    let e = itself.instances();
    // B (#70) is a root of its own.
    assert_eq!(
        (e.nodes.len(), e.left_out),
        (3, vec![at(50, EntityCause::Cycle)])
    );
}

/// A record that cannot be read is left out, named with the instance at fault and its typed
/// cause, and the rest is read: the solid's representation in every case, both definitions.
#[test]
fn broken_records_are_left_out_and_say_why() {
    let two = || {
        let mut t = String::from(BASE);
        t += &product(50, "A");
        t += &product(70, "B");
        t
    };
    let missing_child = two() + "#90=NEXT_ASSEMBLY_USAGE_OCCURRENCE('1','','',#50,#999,$);\n";
    let s = structure(&missing_child);
    assert_eq!(s.left_out, [within(&[90], at(999, EntityCause::Missing))]);
    assert!(s.occurrences.is_empty());
    assert_eq!((s.definitions.len(), s.roots), (2, vec![0, 1]));
    // One whose parent is missing makes its child no root: nothing says where it belongs.
    let missing_parent = two() + "#90=NEXT_ASSEMBLY_USAGE_OCCURRENCE('1','','',#999,#50,$);\n";
    let s = structure(&missing_parent);
    assert_eq!(s.left_out, [within(&[90], at(999, EntityCause::Missing))]);
    assert_eq!((s.occurrences.len(), s.roots), (0, vec![1]));
    let not_a_definition = two() + "#90=NEXT_ASSEMBLY_USAGE_OCCURRENCE('1','','',#50,#51,$);\n";
    assert_eq!(
        left_out(&not_a_definition),
        [within(
            &[90],
            at(
                51,
                EntityCause::WrongType {
                    expected: "PRODUCT_DEFINITION",
                    found: "PRODUCT".into(),
                }
            )
        )]
    );
    let missing_product = String::from(BASE)
        + "#53=PRODUCT_DEFINITION_FORMATION('','',#51);\n#50=PRODUCT_DEFINITION('design','',#53,#8);\n";
    // The definition is kept, without a product.
    let s = structure(&missing_product);
    assert_eq!(s.left_out, [within(&[50], at(51, EntityCause::Missing))]);
    assert_eq!(
        (s.definitions[0].formation, s.definitions[0].product),
        (Some(53), None)
    );
    let missing_formation = String::from(BASE) + "#50=PRODUCT_DEFINITION('design','',#53,#8);\n";
    let s = structure(&missing_formation);
    assert_eq!(s.left_out, [within(&[50], at(53, EntityCause::Missing))]);
    assert_eq!(
        (s.definitions[0].formation, s.definitions[0].product),
        (None, None)
    );
    let missing_rep = two() + "#61=SHAPE_DEFINITION_REPRESENTATION(#54,#999);\n";
    assert_eq!(
        left_out(&missing_rep),
        [within(&[61], at(999, EntityCause::Missing))]
    );
    let not_a_rep = two() + "#61=SHAPE_DEFINITION_REPRESENTATION(#54,#101);\n";
    assert_eq!(
        left_out(&not_a_rep),
        [within(
            &[61],
            at(
                101,
                EntityCause::WrongType {
                    expected: "a representation",
                    found: "MANIFOLD_SOLID_BREP".into(),
                }
            )
        )]
    );
    let missing_item = two()
        + "#60=SHAPE_REPRESENTATION('',(#101,#999),$);\n#61=SHAPE_DEFINITION_REPRESENTATION(#54,#60);\n";
    let s = structure(&missing_item);
    assert_eq!(s.left_out, [within(&[60], at(999, EntityCause::Missing))]);
    let items: Vec<u64> = s.representations[0]
        .items
        .iter()
        .map(|i| i.entity)
        .collect();
    assert_eq!(items, [101]);
    let mapped = |rest: &str| {
        two()
            + "#60=SHAPE_REPRESENTATION('',(#110),#20);\n#61=SHAPE_DEFINITION_REPRESENTATION(#54,#60);\n#110=MAPPED_ITEM('',#111,#112);\n#112=AXIS2_PLACEMENT_3D('',#113,$,$);\n#113=CARTESIAN_POINT('',(0.,0.,0.));\n"
            + &context(20, MM)
            + rest
    };
    // A mapped item that cannot be read is kept with its fault, within it, and the rest of
    // the structure read (the pin's walk says "mapped item #n" and goes on, row PF5012).
    let unread = |text: &str| -> P21Error {
        let s = structure(text);
        let item = s
            .representations
            .iter()
            .flat_map(|r| &r.items)
            .find(|i| i.entity == 110)
            .map(|i| i.kind.clone());
        match item {
            Some(ItemKind::Unread(e)) => *e,
            other => panic!("#110: {other:?}"),
        }
    };
    // A map of the representation that lists it reads; the cycle is cut where bodies are
    // walked (scx-step).
    let cycle = structure(&mapped("#111=REPRESENTATION_MAP(#112,#60);\n"));
    assert!(matches!(
        cycle.representations[0].items[0].kind,
        ItemKind::Mapped { map: 0, .. }
    ));
    assert_eq!(
        unread(&mapped("#111=SHAPE_REPRESENTATION('',(),$);\n")),
        within(
            &[110],
            at(
                111,
                EntityCause::WrongType {
                    expected: "REPRESENTATION_MAP",
                    found: "SHAPE_REPRESENTATION".into(),
                }
            )
        )
    );
    assert_eq!(
        unread(&mapped("#111=REPRESENTATION_MAP(#112,#999);\n")),
        within(&[110], at(999, EntityCause::Missing))
    );
    assert_eq!(
        unread(
            &mapped(
                "#111=REPRESENTATION_MAP(#112,#120);\n#120=SHAPE_REPRESENTATION('',(#101),#20);\n"
            )
            .replace(
                "#110=MAPPED_ITEM('',#111,#112);",
                "#110=MAPPED_ITEM('',#111,#114);#114=CARTESIAN_TRANSFORMATION_OPERATOR_3D('','',$,$,#113,0.,$);"
            )
        ),
        within(
            &[110],
            at(
                114,
                EntityCause::BadParam {
                    index: 5,
                    expected: "a finite number other than zero",
                }
            )
        )
    );
    // A map whose origin cannot be read is not kept; its item names it.
    let text =
        mapped("#111=REPRESENTATION_MAP(#113,#120);\n#120=SHAPE_REPRESENTATION('',(#101),#20);\n");
    assert!(structure(&text).maps.is_empty());
    assert_eq!(
        unread(&text),
        within(
            &[110, 111],
            at(
                113,
                EntityCause::WrongType {
                    expected: "a placement or a cartesian transformation operator",
                    found: "CARTESIAN_POINT".into(),
                }
            )
        )
    );
    let styled = |rest: &str| two() + rest;
    assert_eq!(
        left_out(&styled("#170=STYLED_ITEM('',(),#999);\n")),
        [within(&[170], at(999, EntityCause::Missing))]
    );
    assert_eq!(
        left_out(&styled(
            "#170=STYLED_ITEM('',(#171),#101);\n#171=PRESENTATION_STYLE_ASSIGNMENT((#172));\n#172=SURFACE_STYLE_USAGE(.BOTH.,#173);\n#173=SURFACE_SIDE_STYLE('',(#174));\n#174=SURFACE_STYLE_RENDERING(.NORMAL_SHADING.,#175);\n#175=COLOUR_RGB('',1.,$,0.);\n"
        )),
        [within(
            &[170],
            at(
                175,
                EntityCause::BadParam {
                    index: 2,
                    expected: "a number smaller than 1e9 in size",
                }
            )
        )]
    );
    let placed = two()
        + "#60=SHAPE_REPRESENTATION('',(),$);\n#80=SHAPE_REPRESENTATION('',(),$);\n#90=NEXT_ASSEMBLY_USAGE_OCCURRENCE('1','','',#50,#70,$);\n#91=PRODUCT_DEFINITION_SHAPE('','',#90);\n#93=(REPRESENTATION_RELATIONSHIP('','',#60,#80)REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION(#92)SHAPE_REPRESENTATION_RELATIONSHIP());\n#94=CONTEXT_DEPENDENT_SHAPE_REPRESENTATION(#93,#91);\n";
    // The relationship, and with it the placement it gives: the occurrence stays, unplaced.
    let s = structure(&placed);
    assert_eq!(
        s.left_out,
        [
            within(&[93], at(92, EntityCause::Missing)),
            within(&[94, 93], at(92, EntityCause::Missing)),
        ]
    );
    assert!(s.links.is_empty());
    assert!(s.occurrences[0].placements.is_empty());
    // A property of nothing, and the shape that hangs on it.
    let property = two()
        + "#60=SHAPE_REPRESENTATION('',(#101),$);\n#61=SHAPE_DEFINITION_REPRESENTATION(#62,#60);\n#62=PRODUCT_DEFINITION_SHAPE('','',#999);\n";
    let s = structure(&property);
    assert_eq!(
        s.left_out,
        [
            within(&[61, 62], at(999, EntityCause::Missing)),
            within(&[62], at(999, EntityCause::Missing)),
        ]
    );
    assert_eq!(s.representations[0].items[0].entity, 101);
}

/// An `ITEM_DEFINED_TRANSFORMATION` written with its items the other way round from the
/// representations (`transform_item_1` listed in `rep_2`) reads as the one written right:
/// `item_1` is always `rep_1`'s, in `rep_1`'s unit.
#[test]
fn transform_items_written_the_other_way_round() {
    let read_with = |items: (u64, u64)| {
        let mut t = String::from(BASE);
        t += &context(20, CM);
        t += &context(30, MM);
        t += &product(50, "Top");
        t += &product(70, "Sub");
        t += "#160=SHAPE_REPRESENTATION('Top',(#163),#30);\n#162=SHAPE_DEFINITION_REPRESENTATION(#54,#160);\n";
        t += "#163=AXIS2_PLACEMENT_3D('',#1630,$,$);\n#1630=CARTESIAN_POINT('',(100.,0.,0.));\n";
        t += "#170=SHAPE_REPRESENTATION('Sub',(#171),#20);\n#172=SHAPE_DEFINITION_REPRESENTATION(#74,#170);\n";
        t += "#171=AXIS2_PLACEMENT_3D('',#1710,$,$);\n#1710=CARTESIAN_POINT('',(1.,2.,3.));\n";
        t += &occurrence(600, "Sub:1", 50, 70, (170, 160), items);
        structure(&t).links[0].transformation.clone()
    };
    let want = Some(Transformation::Items {
        entity: 602,
        item_1: placement([1.0 * CM_MM, 2.0 * CM_MM, 3.0 * CM_MM], None, None),
        item_2: placement([100.0, 0.0, 0.0], None, None),
    });
    assert_eq!(read_with((171, 163)), want);
    assert_eq!(read_with((163, 171)), want);
}

/// A context that names no length unit gives a frame no size: the mapped item it places is
/// kept unread, saying why (row PF5012: the rest of the structure is read), and it is read in
/// the length unit the caller assumes (never one of its own).
#[test]
fn a_frame_in_a_context_without_a_length_unit() {
    let data = String::from(BASE)
        + "#60=SHAPE_REPRESENTATION('',(#101,#110),$);\n#110=MAPPED_ITEM('',#111,#114);\n#111=REPRESENTATION_MAP(#112,#120);\n#112=AXIS2_PLACEMENT_3D('',#113,$,$);\n#113=CARTESIAN_POINT('',(1.,0.,0.));\n#114=AXIS2_PLACEMENT_3D('',#113,$,$);\n#120=SHAPE_REPRESENTATION('',(#101),$);\n";
    let missing = UnitsFault::Missing(MissingUnits {
        length: true,
        angle: false,
    });
    let unassumed = read(&file(&data)).unwrap();
    let kind = &unassumed.representations[0].items[1].kind;
    assert!(matches!(kind, ItemKind::Unread(_)), "{kind:?}");
    assert!(
        format!("{kind:?}").contains(&format!("Units({missing:?})")),
        "{kind:?}"
    );
    let assumed = read_assuming(
        &file(&data),
        Some(scx_p21::units::Units {
            len: 25.4,
            ang: 1.0,
        }),
    )
    .unwrap();
    assert_eq!(assumed.representations[0].units.length, Unit::Missing);
    let ItemKind::Mapped { target, .. } = &assumed.representations[0].items[1].kind else {
        panic!("a mapped item");
    };
    let Frame::Placement(p) = target else {
        panic!("a placement");
    };
    assert_eq!(p.origin[0], 25.4);
}

/// Representations of one context share what it says: its list of uncertainties is not copied
/// for each of many sketches.
#[test]
fn representations_of_one_context_share_it() {
    const MANY: usize = 3_000;
    let ids: Vec<String> = (0..MANY).map(|k| format!("#{}", 10_000 + k)).collect();
    let mut t = format!(
        "#1=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));
#2=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT(({}))\
GLOBAL_UNIT_ASSIGNED_CONTEXT((#1))REPRESENTATION_CONTEXT('',''));\n",
        ids.join(",")
    );
    for k in 0..MANY {
        t += &format!(
            "#{}=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-3),#1,'','');
#{}=CONSTRUCTIVE_GEOMETRY_REPRESENTATION('',(),#2);\n",
            10_000 + k,
            20_000 + k
        );
    }
    let got = structure(&t).representations;
    assert_eq!(got.len(), MANY);
    assert_eq!(got[0].units.distances.len(), MANY);
    let shared = |r: &Representation| std::sync::Arc::ptr_eq(&r.units, &got[0].units);
    assert!(got.iter().all(shared));
}

/// One mapped item listed by a representation whose units read and by one that names none is
/// without a placement in the second alone.
#[test]
fn a_mapped_item_is_unlocated_where_it_does_not_read() {
    let t = "#1=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));
#2=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNIT_ASSIGNED_CONTEXT((#1))REPRESENTATION_CONTEXT('',''));
#3=(GEOMETRIC_REPRESENTATION_CONTEXT(3)REPRESENTATION_CONTEXT('',''));
#4=CARTESIAN_POINT('',(0.,0.,0.));
#5=AXIS2_PLACEMENT_3D('',#4,$,$);
#10=CONSTRUCTIVE_GEOMETRY_REPRESENTATION('',(#30),#2);
#20=CONSTRUCTIVE_GEOMETRY_REPRESENTATION('',(#30),#3);
#30=MAPPED_ITEM('',#31,#5);
#31=REPRESENTATION_MAP(#5,#40);
#40=SHAPE_REPRESENTATION('',(#4),#2);";
    let got = structure(t);
    let kind = |r: usize| &got.representations[r].items[0].kind;
    assert!(matches!(kind(0), ItemKind::Mapped { .. }));
    assert!(matches!(kind(1), ItemKind::Unread(_)));
    let unlocated: Vec<_> = got
        .unlocated
        .iter()
        .map(|u| (u.entity, u.from, u.to))
        .collect();
    assert_eq!(unlocated, [(30, 1, 2)]);
}
