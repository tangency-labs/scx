// Written for solidcorex. Apache-2.0.
//! Every entity the geometry reader takes as a simple instance, written as a complex one too:
//! a file may do either (ISO 10303-21, 12.2.5), and a shape has to read the same from both.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use std::collections::BTreeSet;

use scx_p21::exchange::{Exchange, Instance};
use scx_p21::part42::read::Reader;
use scx_p21::units::Units;
use scx_p21::{DataSection, P21Error, parse};

use super::super::{Composites, UnreadKind, read};
use super::{CARRIERS, COMPOSITES, Geometry, Links, PARAMETRIC, normalised};
use crate::ReadOptions;

/// The items and what they stand on. #100 is the entity a [`Row`] writes, #101 to #109 are free
/// for what uses it.
const BASE: &str = "\
#1=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));
#2=(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.));
#4=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNIT_ASSIGNED_CONTEXT((#1,#2))REPRESENTATION_CONTEXT('',''));
#5=(GEOMETRIC_REPRESENTATION_CONTEXT(2)PARAMETRIC_REPRESENTATION_CONTEXT()REPRESENTATION_CONTEXT('',''));
#10=CARTESIAN_POINT('',(1.,2.,3.));
#11=DIRECTION('',(0.,0.,1.));
#12=DIRECTION('',(1.,0.,0.));
#13=AXIS2_PLACEMENT_3D('',#10,#11,#12);
#14=VECTOR('',#12,2.);
#15=LINE('',#10,#14);
#16=PLANE('',#13);
#17=AXIS1_PLACEMENT('',#10,#11);
#18=CIRCLE('',#13,5.);
#20=CARTESIAN_POINT('',(4.,2.,3.));
#21=CARTESIAN_POINT('',(4.,6.,3.));
#22=CARTESIAN_POINT('',(1.,6.,5.));
#23=COMPOSITE_CURVE_SEGMENT(.CONTINUOUS.,.T.,#15);
#24=CARTESIAN_TRANSFORMATION_OPERATOR_3D('','',#12,$,#10,2.,#11);
#30=CARTESIAN_POINT('',(1.,2.));
#31=DIRECTION('',(1.,0.));
#32=VECTOR('',#31,1.);
#33=LINE('',#30,#32);
#34=DEFINITIONAL_REPRESENTATION('',(#33),#5);
#35=PCURVE('',#16,#34);
#36=AXIS2_PLACEMENT_2D('',#30,#31);
#40=PRODUCT_DEFINITION_FORMATION('','',$);
#41=PLY_LAMINATE_TABLE('','',#40,$);
#42=PRODUCT_DEFINITION_SHAPE('','',#41);
#43=SHAPE_DEFINITION_REPRESENTATION(#42,#44);
";

/// One entity in both forms.
struct Row {
    name: &'static str,
    /// Its attributes in a simple instance.
    simple: &'static str,
    /// The records of the complex instance that have attributes.
    complex: &'static str,
    /// What the shape lists, and the records between that and the entity; #100 is itself.
    item: u64,
    uses: &'static str,
}

const fn row(name: &'static str, simple: &'static str, complex: &'static str) -> Row {
    used(name, simple, complex, 100, "")
}

const fn used(
    name: &'static str,
    simple: &'static str,
    complex: &'static str,
    item: u64,
    uses: &'static str,
) -> Row {
    Row {
        name,
        simple,
        complex,
        item,
        uses,
    }
}

const NAMED: &str = "GEOMETRIC_REPRESENTATION_ITEM()REPRESENTATION_ITEM('n')";

#[rustfmt::skip]
const ROWS: &[Row] = &[
    row("CARTESIAN_POINT", "'n',(1.,2.,3.)", "CARTESIAN_POINT((1.,2.,3.))POINT()"),
    row("DIRECTION", "'n',(0.,1.,0.)", "DIRECTION((0.,1.,0.))"),
    used("VECTOR", "'n',#12,3.", "VECTOR(#12,3.)", 101, "#101=LINE('',#10,#100);\n"),
    used("AXIS1_PLACEMENT", "'n',#10,#11", "AXIS1_PLACEMENT(#11)PLACEMENT(#10)", 101,
        "#101=SURFACE_OF_REVOLUTION('',#15,#100);\n"),
    used("AXIS2_PLACEMENT_2D", "'n',#30,#31", "AXIS2_PLACEMENT_2D(#31)PLACEMENT(#30)", 101,
        "#101=SURFACE_CURVE('',#15,(#102),.CURVE_3D.);\n#102=PCURVE('',#16,#103);\n\
         #103=DEFINITIONAL_REPRESENTATION('',(#104),#5);\n#104=CIRCLE('',#100,2.);\n"),
    row("AXIS2_PLACEMENT_3D", "'n',#10,#11,#12", "AXIS2_PLACEMENT_3D(#11,#12)PLACEMENT(#10)"),
    row("CIRCLE", "'n',#13,2.", "CIRCLE(2.)CONIC(#13)CURVE()"),
    row("ELLIPSE", "'n',#13,2.,1.", "CONIC(#13)CURVE()ELLIPSE(2.,1.)"),
    row("HYPERBOLA", "'n',#13,2.,1.", "CONIC(#13)CURVE()HYPERBOLA(2.,1.)"),
    row("PARABOLA", "'n',#13,2.", "CONIC(#13)CURVE()PARABOLA(2.)"),
    row("LINE", "'n',#10,#14", "CURVE()LINE(#10,#14)"),
    row("POLYLINE", "'n',(#10,#20,#21)", "BOUNDED_CURVE()CURVE()POLYLINE((#10,#20,#21))"),
    row("TRIMMED_CURVE", "'n',#18,(#20),(PARAMETER_VALUE(1.)),.T.,.PARAMETER.",
        "BOUNDED_CURVE()CURVE()TRIMMED_CURVE(#18,(#20),(PARAMETER_VALUE(1.)),.T.,.PARAMETER.)"),
    row("SEAM_CURVE", "'n',#15,(#35,#35),.PCURVE_S1.",
        "CURVE()SEAM_CURVE()SURFACE_CURVE(#15,(#35,#35),.PCURVE_S1.)"),
    row("INTERSECTION_CURVE", "'n',#15,(#35,#16),.CURVE_3D.",
        "CURVE()INTERSECTION_CURVE()SURFACE_CURVE(#15,(#35,#16),.CURVE_3D.)"),
    row("BOUNDED_SURFACE_CURVE", "'n',#15,(#35),.CURVE_3D.",
        "BOUNDED_CURVE()BOUNDED_SURFACE_CURVE()CURVE()SURFACE_CURVE(#15,(#35),.CURVE_3D.)"),
    row("SURFACE_CURVE", "'n',#15,(#35),.CURVE_3D.", "CURVE()SURFACE_CURVE(#15,(#35),.CURVE_3D.)"),
    used("PCURVE", "'n',#16,#34", "CURVE()PCURVE(#16,#34)", 101,
        "#101=SURFACE_CURVE('',#15,(#100),.CURVE_3D.);\n"),
    row("OFFSET_CURVE_3D", "'n',#15,2.,.F.,#11", "CURVE()OFFSET_CURVE_3D(#15,2.,.F.,#11)"),
    row("CURVE_REPLICA", "'n',#15,#24", "CURVE()CURVE_REPLICA(#15,#24)"),
    row("PLANE", "'n',#13", "ELEMENTARY_SURFACE(#13)PLANE()SURFACE()"),
    row("CYLINDRICAL_SURFACE", "'n',#13,2.",
        "CYLINDRICAL_SURFACE(2.)ELEMENTARY_SURFACE(#13)SURFACE()"),
    row("CONICAL_SURFACE", "'n',#13,2.,0.5",
        "CONICAL_SURFACE(2.,0.5)ELEMENTARY_SURFACE(#13)SURFACE()"),
    row("SPHERICAL_SURFACE", "'n',#13,2.", "ELEMENTARY_SURFACE(#13)SPHERICAL_SURFACE(2.)SURFACE()"),
    row("DEGENERATE_TOROIDAL_SURFACE", "'n',#13,1.,2.,.T.",
        "DEGENERATE_TOROIDAL_SURFACE(.T.)ELEMENTARY_SURFACE(#13)SURFACE()TOROIDAL_SURFACE(1.,2.)"),
    row("TOROIDAL_SURFACE", "'n',#13,3.,2.",
        "ELEMENTARY_SURFACE(#13)SURFACE()TOROIDAL_SURFACE(3.,2.)"),
    row("SURFACE_OF_REVOLUTION", "'n',#15,#17",
        "SURFACE()SURFACE_OF_REVOLUTION(#17)SWEPT_SURFACE(#15)"),
    row("SURFACE_OF_LINEAR_EXTRUSION", "'n',#18,#14",
        "SURFACE()SURFACE_OF_LINEAR_EXTRUSION(#14)SWEPT_SURFACE(#18)"),
    row("OFFSET_SURFACE", "'n',#16,2.,.F.", "OFFSET_SURFACE(#16,2.,.F.)SURFACE()"),
    row("RECTANGULAR_TRIMMED_SURFACE", "'n',#16,0.,1.,2.,3.,.T.,.F.",
        "BOUNDED_SURFACE()RECTANGULAR_TRIMMED_SURFACE(#16,0.,1.,2.,3.,.T.,.F.)SURFACE()"),
    row("SURFACE_REPLICA", "'n',#16,#24", "SURFACE()SURFACE_REPLICA(#16,#24)"),
    used("CARTESIAN_TRANSFORMATION_OPERATOR_3D_NON_UNIFORM", "'n','',#12,$,#10,2.,#11,3.,4.",
        "CARTESIAN_TRANSFORMATION_OPERATOR(#12,$,#10,2.)CARTESIAN_TRANSFORMATION_OPERATOR_3D(#11)\
         CARTESIAN_TRANSFORMATION_OPERATOR_3D_NON_UNIFORM(3.,4.)\
         FUNCTIONALLY_DEFINED_TRANSFORMATION('n','')", 101, "#101=SURFACE_REPLICA('',#16,#100);\n"),
    used("CARTESIAN_TRANSFORMATION_OPERATOR_3D", "'n',$,#12,$,#10,$,$",
        "CARTESIAN_TRANSFORMATION_OPERATOR(#12,$,#10,$)CARTESIAN_TRANSFORMATION_OPERATOR_3D($)\
         FUNCTIONALLY_DEFINED_TRANSFORMATION('n',$)", 101, "#101=CURVE_REPLICA('',#15,#100);\n"),
    // Read as complex instances by the geometry reader itself.
    row("B_SPLINE_CURVE_WITH_KNOTS", "'n',1,(#10,#20,#21),.UNSPECIFIED.,.F.,.F.,(2,1,2),(0.,1.,2.),.UNSPECIFIED.",
        "BOUNDED_CURVE()B_SPLINE_CURVE(1,(#10,#20,#21),.UNSPECIFIED.,.F.,.F.)\
         B_SPLINE_CURVE_WITH_KNOTS((2,1,2),(0.,1.,2.),.UNSPECIFIED.)CURVE()"),
    row("BEZIER_CURVE", "'n',2,(#10,#20,#21),.UNSPECIFIED.,.F.,.F.",
        "BEZIER_CURVE()BOUNDED_CURVE()B_SPLINE_CURVE(2,(#10,#20,#21),.UNSPECIFIED.,.F.,.F.)CURVE()"),
    row("UNIFORM_CURVE", "'n',1,(#10,#20,#21),.UNSPECIFIED.,.F.,.F.",
        "BOUNDED_CURVE()B_SPLINE_CURVE(1,(#10,#20,#21),.UNSPECIFIED.,.F.,.F.)CURVE()UNIFORM_CURVE()"),
    row("QUASI_UNIFORM_CURVE", "'n',1,(#10,#20,#21),.UNSPECIFIED.,.F.,.F.",
        "BOUNDED_CURVE()B_SPLINE_CURVE(1,(#10,#20,#21),.UNSPECIFIED.,.F.,.F.)CURVE()QUASI_UNIFORM_CURVE()"),
    row("B_SPLINE_SURFACE_WITH_KNOTS",
        "'n',1,1,((#10,#20),(#22,#21)),.UNSPECIFIED.,.F.,.F.,.F.,(2,2),(2,2),(0.,1.),(0.,1.),.UNSPECIFIED.",
        "BOUNDED_SURFACE()B_SPLINE_SURFACE(1,1,((#10,#20),(#22,#21)),.UNSPECIFIED.,.F.,.F.,.F.)\
         B_SPLINE_SURFACE_WITH_KNOTS((2,2),(2,2),(0.,1.),(0.,1.),.UNSPECIFIED.)SURFACE()"),
    row("BEZIER_SURFACE", "'n',1,1,((#10,#20),(#22,#21)),.UNSPECIFIED.,.F.,.F.,.F.",
        "BEZIER_SURFACE()BOUNDED_SURFACE()B_SPLINE_SURFACE(1,1,((#10,#20),(#22,#21)),.UNSPECIFIED.,.F.,.F.,.F.)SURFACE()"),
    row("UNIFORM_SURFACE", "'n',1,1,((#10,#20),(#22,#21)),.UNSPECIFIED.,.F.,.F.,.F.",
        "BOUNDED_SURFACE()B_SPLINE_SURFACE(1,1,((#10,#20),(#22,#21)),.UNSPECIFIED.,.F.,.F.,.F.)SURFACE()UNIFORM_SURFACE()"),
    row("QUASI_UNIFORM_SURFACE", "'n',1,1,((#10,#20),(#22,#21)),.UNSPECIFIED.,.F.,.F.,.F.",
        "BOUNDED_SURFACE()B_SPLINE_SURFACE(1,1,((#10,#20),(#22,#21)),.UNSPECIFIED.,.F.,.F.,.F.)QUASI_UNIFORM_SURFACE()SURFACE()"),
    // Read by this module.
    row("COMPOSITE_CURVE", "'n',(#23,#23),.F.", "BOUNDED_CURVE()COMPOSITE_CURVE((#23,#23),.F.)CURVE()"),
    row("COMPOSITE_CURVE_ON_SURFACE", "'n',(#23,#23),.F.",
        "BOUNDED_CURVE()COMPOSITE_CURVE((#23,#23),.F.)COMPOSITE_CURVE_ON_SURFACE()CURVE()"),
    row("BOUNDARY_CURVE", "'n',(#23,#23),.F.",
        "BOUNDARY_CURVE()BOUNDED_CURVE()COMPOSITE_CURVE((#23,#23),.F.)COMPOSITE_CURVE_ON_SURFACE()CURVE()"),
    row("OUTER_BOUNDARY_CURVE", "'n',(#23,#23),.F.",
        "BOUNDARY_CURVE()BOUNDED_CURVE()COMPOSITE_CURVE((#23,#23),.F.)COMPOSITE_CURVE_ON_SURFACE()\
         CURVE()OUTER_BOUNDARY_CURVE()"),
    row("GEOMETRIC_SET", "'n',(#10,#15,#16)", "GEOMETRIC_SET((#10,#15,#16))"),
    row("GEOMETRIC_CURVE_SET", "'n',(#10,#15)", "GEOMETRIC_CURVE_SET()GEOMETRIC_SET((#10,#15))"),
];

/// The entities with no name of an item, whole: name, simple attributes, complex records, uses.
#[rustfmt::skip]
const OTHERS: &[Row] = &[
    used("COMPOSITE_CURVE_SEGMENT", ".CONTINUOUS.,.F.,#15",
        "COMPOSITE_CURVE_SEGMENT(.CONTINUOUS.,.F.,#15)FOUNDED_ITEM()", 101,
        "#101=COMPOSITE_CURVE('',(#100),.F.);\n"),
    used("REPARAMETRISED_COMPOSITE_CURVE_SEGMENT", ".CONTINUOUS.,.F.,#15,PARAMETER_VALUE(2.)",
        "COMPOSITE_CURVE_SEGMENT(.CONTINUOUS.,.F.,#15)FOUNDED_ITEM()\
         REPARAMETRISED_COMPOSITE_CURVE_SEGMENT(PARAMETER_VALUE(2.))", 101,
        "#101=COMPOSITE_CURVE('',(#100),.F.);\n"),
    used(PARAMETRIC, "'n',(#33),#5", "DEFINITIONAL_REPRESENTATION()REPRESENTATION('n',(#33),#5)",
        101, "#101=SURFACE_CURVE('',#15,(#102),.CURVE_3D.);\n#102=PCURVE('',#16,#100);\n"),
];

fn exchange(row: &Row, entity: &str) -> Exchange {
    let text = format!(
        "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\n\
         FILE_NAME('','',(''),(''),'','','');\nFILE_SCHEMA(('AP242'));\nENDSEC;\nDATA;\n\
         {BASE}#44=SHAPE_REPRESENTATION('',(#{}),#4);\n#100={entity};\n{}ENDSEC;\n\
         END-ISO-10303-21;\n",
        row.item, row.uses
    );
    parse(&text).unwrap().exchange
}

fn composites(row: &Row, entity: &str) -> Composites {
    read(&exchange(row, entity), &ReadOptions::default())
}

/// How many things of a shape were read.
fn things(c: &Composites) -> usize {
    let s = &c.tables[0].shapes[0];
    s.surfaces.len() + s.curves.len() + s.points.len() + s.placements.len() + s.directions.len()
}

#[test]
fn each_carrier_reads_alike_as_a_complex_instance() {
    let rows = ROWS.iter().map(|r| (r, NAMED));
    for (row, named) in rows.chain(OTHERS.iter().map(|r| (r, ""))) {
        let simple = composites(row, &format!("{}({})", row.name, row.simple));
        assert_eq!(simple.unread, [], "{}", row.name);
        assert!(things(&simple) > 0, "{}", row.name);
        let complex = composites(row, &format!("({}{named})", row.complex));
        assert_eq!(complex, simple, "{}", row.name);
    }
}

/// The rational B-splines have no simple form.
#[test]
fn a_rational_spline_is_read() {
    for spline in [
        "BOUNDED_CURVE()B_SPLINE_CURVE(1,(#10,#20,#21),.UNSPECIFIED.,.F.,.F.)\
         B_SPLINE_CURVE_WITH_KNOTS((2,1,2),(0.,1.,2.),.UNSPECIFIED.)CURVE()\
         RATIONAL_B_SPLINE_CURVE((1.,2.,1.))",
        "BOUNDED_SURFACE()B_SPLINE_SURFACE(1,1,((#10,#20),(#22,#21)),.UNSPECIFIED.,.F.,.F.,.F.)\
         B_SPLINE_SURFACE_WITH_KNOTS((2,2),(2,2),(0.,1.),(0.,1.),.UNSPECIFIED.)\
         RATIONAL_B_SPLINE_SURFACE(((1.,2.),(1.,1.)))SURFACE()",
    ] {
        let c = composites(&row("", "", ""), &format!("({spline}{NAMED})"));
        assert_eq!((things(&c), c.unread.len()), (1, 0));
    }
}

/// A body is read as a complex instance too, whichever of its types comes first, as the import reads
/// it. One without the type that has its shell is listed, and one whose types are not one body.
#[test]
fn a_complex_body_is_read() {
    let uses = "#50=CLOSED_SHELL('',());\n";
    let bodies = |body: &str| {
        let c = composites(&used("", "", "", 100, uses), &format!("({body}{NAMED})"));
        (c.tables[0].shapes[0].bodies.len(), c.unread.len())
    };
    for body in [
        "MANIFOLD_SOLID_BREP(#50)SOLID_MODEL()",
        "BREP_WITH_VOIDS((#50))MANIFOLD_SOLID_BREP(#50)SOLID_MODEL()",
        "FACETED_BREP()MANIFOLD_SOLID_BREP(#50)SOLID_MODEL()",
        "SOLID_MODEL()MANIFOLD_SOLID_BREP(#50)",
        "SHELL_BASED_SURFACE_MODEL((#50))",
    ] {
        assert_eq!(bodies(body), (1, 0), "{body}");
    }
    for body in [
        "BREP_WITH_VOIDS((#50))SOLID_MODEL()",
        // types that are not one body, and one type twice
        "MANIFOLD_SOLID_BREP(#50)SHELL_BASED_SURFACE_MODEL((#50))SOLID_MODEL()",
        "MANIFOLD_SOLID_BREP(#50)MANIFOLD_SOLID_BREP(#50)SOLID_MODEL()",
    ] {
        assert_eq!(bodies(body), (0, 1), "{body}");
    }
}

/// The curves, surfaces and what they stand on in the schema of AP242 edition 4, and the
/// operator that scales by axis, which older editions have.
#[rustfmt::skip]
const SCHEMA: &[&str] = &[
    "BEZIER_CURVE", "BOUNDARY_CURVE", "BOUNDED_CURVE", "BOUNDED_CURVE_WITH_LENGTH",
    "BOUNDED_PCURVE", "BOUNDED_SURFACE_CURVE", "B_SPLINE_CURVE", "B_SPLINE_CURVE_WITH_KNOTS",
    "CIRCLE", "CIRCULAR_INVOLUTE", "CLOTHOID", "COMPOSITE_CURVE", "COMPOSITE_CURVE_ON_SURFACE",
    "CONIC", "CURVE", "CURVE_REPLICA", "ELLIPSE", "HYPERBOLA", "INTERSECTION_CURVE", "LINE",
    "LOCALLY_REFINED_SPLINE_CURVE", "OFFSET_CURVE_2D", "OFFSET_CURVE_3D", "OUTER_BOUNDARY_CURVE",
    "PARABOLA", "PCURVE", "POLYLINE", "QUASI_UNIFORM_CURVE", "RATIONAL_B_SPLINE_CURVE",
    "SEAM_CURVE", "SURFACE_CURVE", "TRIMMED_CURVE", "UNIFORM_CURVE",
    "BEZIER_SURFACE", "BOUNDED_SURFACE", "B_SPLINE_SURFACE", "B_SPLINE_SURFACE_WITH_KNOTS",
    "CONICAL_SURFACE", "CURVE_BOUNDED_SURFACE", "CYLINDRICAL_SURFACE",
    "DEGENERATE_TOROIDAL_SURFACE", "DUPIN_CYCLIDE_SURFACE", "ELEMENTARY_SURFACE",
    "FIXED_REFERENCE_SWEPT_SURFACE", "LOCALLY_REFINED_SPLINE_SURFACE", "OFFSET_SURFACE",
    "ORIENTED_SURFACE", "PLANE", "QUASI_UNIFORM_SURFACE", "RATIONAL_B_SPLINE_SURFACE",
    "RECTANGULAR_COMPOSITE_SURFACE", "RECTANGULAR_TRIMMED_SURFACE", "SPHERICAL_SURFACE",
    "SURFACE", "SURFACE_CURVE_SWEPT_SURFACE", "SURFACE_OF_LINEAR_EXTRUSION",
    "SURFACE_OF_REVOLUTION", "SURFACE_REPLICA", "SWEPT_SURFACE", "TOROIDAL_SURFACE",
    "UNIFORM_SURFACE",
    "CARTESIAN_POINT", "DIRECTION", "VECTOR", "AXIS1_PLACEMENT", "AXIS2_PLACEMENT_2D",
    "AXIS2_PLACEMENT_3D", "CARTESIAN_TRANSFORMATION_OPERATOR_3D",
    "CARTESIAN_TRANSFORMATION_OPERATOR_3D_NON_UNIFORM", PARAMETRIC,
];

/// The rows above are the entities the code has, and the code has every one the geometry reader
/// takes: one it does not know it calls unsupported, one it knows it asks for its attributes.
#[test]
fn the_rows_are_what_the_code_and_the_reader_take() {
    let names = |rows: &[Row]| -> BTreeSet<&str> { rows.iter().map(|r| r.name).collect() };
    let rows = names(ROWS);
    for carrier in CARRIERS {
        assert!(rows.contains(carrier.0), "{}", carrier.0);
    }
    for name in COMPOSITES {
        assert!(rows.contains(name), "{name}");
    }
    let spline = |n: &str| {
        ["B_SPLINE", "BEZIER", "UNIFORM"]
            .iter()
            .any(|s| n.contains(s))
    };
    let own = |n: &str| COMPOSITES.contains(&n) || n.starts_with("GEOMETRIC_");
    for name in &rows {
        assert!(
            CARRIERS.iter().any(|c| c.0 == *name) || spline(name) || own(name),
            "{name}"
        );
    }
    let all: BTreeSet<&str> = rows.union(&names(OTHERS)).copied().collect();
    let mut known = 0;
    for name in SCHEMA {
        let mut ex = Exchange::default();
        let one = vec![(1, Instance::simple(*name, Vec::new()))];
        ex.sections.push(DataSection::new(None, one).0);
        let mut reader = Reader::new(&ex, Units { len: 1.0, ang: 1.0 });
        let takes = |e: P21Error| {
            let mut e = &e;
            while let P21Error::Within { source, .. } = e {
                e = source;
            }
            !matches!(e, P21Error::Unsupported(_))
        };
        if reader.curve(1).is_err_and(takes) || reader.surface(1).is_err_and(takes) {
            known += 1;
            assert!(all.contains(name), "the reader takes {name}");
        }
    }
    // The splines' four forms of each, and of the carriers those that are a curve or surface of
    // their own: no point, direction, vector, placement, operator or curve in a surface.
    assert_eq!(known, 8 + CARRIERS.len() - 9);
}

/// Once the limit of nested curves is spent, the list of a further one is not looked at: one
/// that is no list is told of the limit, not of its fault.
#[test]
fn a_nested_curve_past_the_limit_is_not_copied() {
    let uses = "#101=COMPOSITE_CURVE_SEGMENT(.CONTINUOUS.,.T.,#100);\n\
                #102=COMPOSITE_CURVE('',(#101),.F.);\n";
    let ex = exchange(&used("", "", "", 102, uses), "COMPOSITE_CURVE('',.F.,.F.)");
    let (normal, opts) = (normalised(&ex), ReadOptions::default());
    for spent in [false, true] {
        let mut g = Geometry::new(&ex, &normal, &opts);
        if spent {
            g.joined = Links(0);
        }
        let why = UnreadKind::of(g.outline(Some(4), 102).unwrap_err());
        assert_eq!(why == UnreadKind::TooMany, spent, "{why:?}");
    }
}

/// A context with no units is refused before the curve is looked at.
#[test]
fn a_context_without_units_costs_no_geometry() {
    let ex = exchange(&row("", "", ""), "POLYLINE('',(#10,#20))");
    let (normal, opts) = (normalised(&ex), ReadOptions::default());
    let mut g = Geometry::new(&ex, &normal, &opts);
    // #5 names no length unit.
    assert!(g.outline(Some(5), 100).is_err());
    assert!(g.met.is_empty());
    assert!(g.outline(Some(4), 100).is_ok());
    assert_eq!(g.met.len(), 3);
}

/// The list of a nested curve is taken entry by entry, each from the limit first: a fault past
/// the limit is not reached.
#[test]
fn a_nested_list_is_charged_entry_by_entry() {
    let uses = "#101=COMPOSITE_CURVE_SEGMENT(.CONTINUOUS.,.T.,#100);\n\
                #102=COMPOSITE_CURVE('',(#101),.F.);\n";
    let ex = exchange(
        &used("", "", "", 102, uses),
        "COMPOSITE_CURVE('',(#23,#23,.F.),.F.)",
    );
    let (normal, opts) = (normalised(&ex), ReadOptions::default());
    for (left, limit) in [(2, true), (3, false)] {
        let mut g = Geometry::new(&ex, &normal, &opts);
        g.joined = Links(left);
        let why = UnreadKind::of(g.outline(Some(4), 102).unwrap_err());
        assert_eq!(why == UnreadKind::TooMany, limit, "{why:?}");
        assert_eq!(g.joined.0, 0);
    }
}
