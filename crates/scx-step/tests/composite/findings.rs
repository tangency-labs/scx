// Written for solidcorex. Apache-2.0.
//! What reviews of the reader found, each as the file that showed it.

use std::sync::Arc;

use scx_brep::Document;
use scx_brep::op::PlainCx;
use scx_num::math::Affine;
use scx_p21::part42::geom::Curve;
use scx_p21::units::Units;
use scx_step::composite::{Basis, Composites, Fault, PlyKind, Shape, UnreadKind, read};
use scx_step::{ImportWarning, ImportedBody, PlacedBody, ReadOptions, World, build, import};

use super::file::{FOUR, File, plate, ply};

fn said(c: &Composites, entity: u64, what: &UnreadKind) -> bool {
    c.unread
        .iter()
        .any(|u| u.entity == entity && u.what == *what)
}

/// The context of a file whose length unit is the inch, its factor a complex instance.
const INCHES: &str = "GLOBAL_UNIT_ASSIGNED_CONTEXT((#9,#10,#3))";
const MILLIMETRES: &str = "GLOBAL_UNIT_ASSIGNED_CONTEXT((#1,#10,#3))";

/// The factor of #9 is `(LENGTH_MEASURE_WITH_UNIT()MEASURE_WITH_UNIT(..))`, which the geometry
/// reader of a part does not take: the caller's millimetres must not stand in for it.
#[test]
fn a_complex_inch_is_no_missing_unit() {
    let p = plate("PLY_LAMINATE", &FOUR[..1], 0.0);
    let ex = p.file.whole().replace(MILLIMETRES, INCHES);
    let ex = scx_p21::parse(&ex).unwrap().exchange;
    let assumed = Units { len: 1.0, ang: 1.0 };
    for opts in [
        ReadOptions::default(),
        ReadOptions::default().assuming_units(assumed),
    ] {
        let mut p = plate("PLY_LAMINATE", &FOUR[..1], 0.0);
        let f = &mut p.file;
        let at = f.point([1.0, 2.0, 4.0]);
        let rep = f.add(format!("SHAPE_REPRESENTATION('',(#{at}),#4)"));
        f.aspect(p.plies[0], "sector strategy point", rep);
        let text = f.whole().replace(MILLIMETRES, INCHES);
        let shapes = &read(&scx_p21::parse(&text).unwrap().exchange, &opts).plies[0].shapes;
        assert_eq!(shapes[1].points, [[25.4, 50.8, 101.6]]);
        let context = shapes[0].bodies[0].context;
        assert_eq!(context.units.len, 25.4);
        assert!(!context.assumed.any());
        // The angle unit is the degree, whose factor is a simple instance.
        assert!((context.units.ang - 1f64.to_radians()).abs() < 1e-15);
        assert_eq!(read(&ex, &opts).unread, []);
    }
}

/// A sheet a ply's representation lists in inches, and the part's in millimetres. The part's is
/// the one it is read in, so nothing scales it.
#[test]
fn a_body_a_layer_lists_in_another_unit_keeps_the_parts_scale() {
    let mut p = plate("PLY_LAMINATE", &[], 0.0);
    let f = &mut p.file;
    let (_, part) = f.product("part", "part");
    let inch = f.add("LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#1)");
    let inch = f.add(format!(
        "(CONVERSION_BASED_UNIT('INCH',#{inch})LENGTH_UNIT()NAMED_UNIT(#11))"
    ));
    let inches = f.add(format!(
        "(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNIT_ASSIGNED_CONTEXT((#{inch},#10,#3))\
         REPRESENTATION_CONTEXT('',''))"
    ));
    let model = f.sheet([10.0, 10.0], 0.0);
    // The ply's first, with the lower id.
    let rep = f.add(format!(
        "MANIFOLD_SURFACE_SHAPE_REPRESENTATION('',(#{model}),#{inches})"
    ));
    let s = f.definition("PLY_LAMINATE_SEQUENCE_DEFINITION", "", "", p.formation);
    f.uses(p.table, s);
    let (_, d) = f.product("ply", "ply");
    f.uses(s, d);
    f.aspect(d, "laid ply shape", rep);
    let own = f.add(format!(
        "MANIFOLD_SURFACE_SHAPE_REPRESENTATION('',(#{model}),#4)"
    ));
    f.shape(part, own);
    let read = f.imported();
    let body = read.bodies.iter().find(|b| b.entity == model).unwrap();
    assert_eq!(
        (body.representation, body.context.units.len),
        (Some(own), 1.0)
    );
    let placed = read.products.placements_of(model).next().unwrap();
    let World::Placed(at) = placed.world else {
        panic!("{:?}", placed.world)
    };
    assert_eq!(at, Affine::IDENTITY);
}

/// A ply whose whole shape maps the representation its sheet is in.
#[test]
fn a_layers_mapped_body_is_no_body_of_the_import() {
    let mut p = plate("PLY_LAMINATE", &FOUR[..1], 0.0);
    let f = &mut p.file;
    let model = f.sheet([10.0, 10.0], 1.0);
    let rep = f.laid(model);
    let o = f.point([0.0; 3]);
    let at = f.add(format!("AXIS2_PLACEMENT_3D('',#{o},$,$)"));
    let map = f.add(format!("REPRESENTATION_MAP(#{at},#{rep})"));
    let item = f.add(format!("MAPPED_ITEM('',#{map},#{at})"));
    let whole = f.add(format!("SHAPE_REPRESENTATION('',(#{item}),#4)"));
    let (_, d) = f.product("mapped", "ply");
    f.uses(p.sequences[0], d);
    f.shape(d, whole);
    let read = f.imported();
    assert!(read.bodies.iter().all(|b| b.entity != model));
    assert_eq!((read.bodies.len(), read.products.placed.len()), (1, 1));
    // What a part maps too stays the part's.
    let (_, part) = f.product("part", "part");
    f.shape(part, whole);
    assert_eq!(f.imported().bodies.len(), 2);
}

/// A ply whose shape is the whole product's, with no aspect, as an assembly's part has it: a
/// frame, and the sheet in a representation related to that.
#[test]
fn a_whole_shape_of_a_ply_is_read_and_is_no_parts() {
    let mut p = plate("PLY_LAMINATE", &FOUR[..1], 0.0);
    let f = &mut p.file;
    let model = f.sheet([10.0, 10.0], 1.0);
    let rep = f.laid(model);
    let o = f.point([0.0; 3]);
    let at = f.add(format!("AXIS2_PLACEMENT_3D('',#{o},$,$)"));
    let whole = f.add(format!("SHAPE_REPRESENTATION('whole',(#{at}),#4)"));
    f.add(format!(
        "SHAPE_REPRESENTATION_RELATIONSHIP('','',#{whole},#{rep})"
    ));
    let (_, d) = f.product("whole", "ply");
    f.uses(p.sequences[0], d);
    f.shape(d, whole);
    let c = f.composites();
    assert_eq!(c.unread, []);
    let [shape] = &c.plies[1].shapes[..] else {
        panic!("{:?}", c.plies[1].shapes)
    };
    assert_eq!((shape.aspect, shape.name.as_str()), (None, "whole"));
    assert_eq!((shape.bodies.len(), shape.placements.len()), (1, 1));
    let read = f.imported();
    assert_eq!((read.bodies.len(), read.products.placed.len()), (1, 1));
}

fn curve_basis(f: &mut File, own: &str) -> u64 {
    let o = f.point([0.0; 3]);
    let at = f.add(format!("AXIS2_PLACEMENT_3D('',#{o},$,$)"));
    f.add(format!(
        "(CIRCLE(20.)CONIC(#{at})CURVE()CURVE_11()GEOMETRIC_REPRESENTATION_ITEM(){own}\
         REPRESENTATION_ITEM(''))"
    ))
}

#[test]
fn a_curves_own_offset_and_a_listed_one_have_to_agree() {
    let own = "MEASURE_REPRESENTATION_ITEM()MEASURE_WITH_UNIT(PLANE_ANGLE_MEASURE(5.),#10)";
    for (listed, reads) in [(5.0, true), (9.0, false)] {
        let mut p = plate("PLY_LAMINATE", &[], 0.0);
        let f = &mut p.file;
        let curve = curve_basis(f, own);
        let offset = f.add(format!(
            "MEASURE_REPRESENTATION_ITEM('fiber_11_offset',PLANE_ANGLE_MEASURE({listed:?}),#10)"
        ));
        f.add(format!("REPRESENTATION('',(#{curve},#{offset}),#4)"));
        let rob = f.basis(p.table, curve);
        let c = f.composites();
        let basis = &c.rosettes[1].basis;
        assert_eq!(matches!(basis, Basis::Curve { .. }), reads);
        assert_eq!(said(&c, rob, &UnreadKind::CurveOffset), !reads);
    }
}

/// N curves in one representation, each a basis: N² visits, counted and ended.
#[test]
fn many_curves_in_one_representation_are_bounded() {
    const N: usize = 1_500;
    let mut p = plate("PLY_LAMINATE", &FOUR, 0.0);
    let f = &mut p.file;
    let curves: Vec<u64> = (0..N).map(|_| curve_basis(f, "")).collect();
    let list: Vec<String> = curves.iter().map(|c| format!("#{c}")).collect();
    f.add(format!("REPRESENTATION('',({}),#4)", list.join(",")));
    let bases: Vec<u64> = curves.iter().map(|&c| f.basis(p.table, c)).collect();
    let c = f.composites();
    let cut = bases.iter().filter(|b| said(&c, **b, &UnreadKind::TooMany));
    assert!(cut.count() > 500);
    // A limit of its own: the plies' values are all there.
    assert!(
        c.plies
            .iter()
            .all(|p| p.thickness == Some(0.125) && p.orientations.len() == 1)
    );
    for r in c.rosettes.iter().filter(|r| bases.contains(&r.entity)) {
        let read = matches!(r.basis, Basis::Curve { .. });
        assert_ne!(read, said(&c, r.entity, &UnreadKind::TooMany));
    }
}

/// Complex curves that share what they stand on are all read: none is copied for each.
#[test]
fn complex_curves_over_shared_points_are_all_read() {
    let mut p = plate("PLY_LAMINATE", &[], 0.0);
    let f = &mut p.file;
    let points: Vec<String> = (0..10_000)
        .map(|i| format!("#{}", f.point([f64::from(i), 0.0, 0.0])))
        .collect();
    let points = points.join(",");
    for _ in 0..105 {
        let curve = f.add(format!(
            "(BOUNDED_CURVE()CURVE()CURVE_11()GEOMETRIC_REPRESENTATION_ITEM()POLYLINE(({points}))\
             REPRESENTATION_ITEM(''))"
        ));
        f.basis(p.table, curve);
    }
    let c = f.composites();
    assert_eq!(c.unread, []);
    assert_eq!(c.rosettes.len(), 106);
}

/// A core that states two thicknesses has none, whatever its bevelled sheet says.
#[test]
fn a_height_does_not_settle_two_thicknesses() {
    let mut p = plate("COMPOSITE_ASSEMBLY", &[ply(0.0, 0)], 0.0);
    let f = &mut p.file;
    let (_, core) = f.product("core", "processed_core");
    f.uses(p.sequences[0], core);
    let height = f.add("MEASURE_REPRESENTATION_ITEM('',LENGTH_MEASURE(12.),#1)");
    let rep = f.add(format!("BEVELED_SHEET_REPRESENTATION('',(#{height}),#4)"));
    f.aspect(core, "core shape", rep);
    assert_eq!(f.composites().plies[1].thickness, Some(12.0));
    f.thickness(core, 10.0, 1);
    assert_eq!(f.composites().plies[1].thickness, Some(10.0));
    f.thickness(core, 11.0, 1);
    let c = f.composites();
    assert_eq!((c.plies[1].thickness, c.tables[0].thickness), (None, None));
    assert!(said(&c, core, &UnreadKind::Thickness));
}

/// A laminate as a layer has its table's thickness, unless it states its own, or two.
#[test]
fn a_laminate_as_a_layer_has_its_tables_thickness() {
    let mut p = plate("COMPOSITE_ASSEMBLY", &[ply(0.0, 0)], 0.0);
    let f = &mut p.file;
    let (formation, skin) = f.product("skin", "ply_laminate");
    let table = f.definition("PLY_LAMINATE_TABLE", "", "", formation);
    f.made_from(skin, table);
    let s = f.definition("PLY_LAMINATE_SEQUENCE_DEFINITION", "", "", formation);
    f.uses(table, s);
    let (_, d) = f.product("S1", "ply");
    f.uses(s, d);
    f.thickness(d, 0.25, 1);
    let next = f.definition(
        "COMPOSITE_ASSEMBLY_SEQUENCE_DEFINITION",
        "",
        "",
        p.formation,
    );
    f.uses(p.sequences[0], next);
    f.uses(next, skin);
    let of = |c: &Composites| {
        let skin = c.plies.iter().find(|p| p.definition == skin).unwrap();
        assert_eq!(skin.kind, PlyKind::Laminate);
        (skin.thickness, c.table(p.table).unwrap().thickness)
    };
    assert_eq!(of(&f.composites()), (Some(0.25), Some(0.375)));
    f.thickness(skin, 0.3, 1);
    assert_eq!(of(&f.composites()), (Some(0.3), Some(0.425)));
    f.thickness(skin, 0.4, 1);
    assert_eq!(of(&f.composites()), (None, None));
}

/// A shape or basis whose representation stands in another by a transformation is not in the
/// part's coordinates, and that is said. A flat pattern has one by the practice.
#[test]
fn a_transformed_representation_is_said() {
    let mut p = plate("PLY_LAMINATE", &FOUR[..1], 0.0);
    let f = &mut p.file;
    let at = f.point([1.0, 2.0, 3.0]);
    let point = |f: &mut File| f.add(format!("SHAPE_REPRESENTATION('',(#{at}),#4)"));
    let (own, laid, flat) = (point(f), point(f), point(f));
    f.aspect(p.plies[0], "laid ply shape", laid);
    f.aspect(p.plies[0], "flat pattern ply shape", flat);
    let axes = f.add(format!("AXIS2_PLACEMENT_3D('',#{at},$,$)"));
    let by = f.add(format!(
        "ITEM_DEFINED_TRANSFORMATION('','',#{axes},#{axes})"
    ));
    for (kind, rep) in [
        ("", laid),
        ("FLAT_PATTERN_PLY_REPRESENTATION_RELATIONSHIP()", flat),
    ] {
        f.add(format!(
            "({kind}REPRESENTATION_RELATIONSHIP('','',#{own},#{rep})\
             REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION(#{by})\
             SHAPE_REPRESENTATION_RELATIONSHIP())"
        ));
    }
    let c = f.composites();
    assert!(said(&c, laid, &UnreadKind::Transformed));
    assert_eq!(c.unread.len(), 1);
}

/// A percentage ply whose makeup is a zone's table (the practice's figure 11).
#[test]
fn a_percentage_ply_has_its_makeup() {
    let mut f = File::new();
    let (formation, part) = f.product("panel", "ply_laminate");
    let table = f.definition("PERCENTAGE_LAMINATE_TABLE", "", "", formation);
    f.made_from(part, table);
    let d = f.definition("PRODUCT_DEFINITION", "p", "", formation);
    f.uses(table, d);
    let makeup = f.definition("THICKNESS_LAMINATE_TABLE", "", "", formation);
    f.uses(d, makeup);
    let c = f.composites();
    assert_eq!(c.plies[0].kind, PlyKind::Percentage);
    assert_eq!(c.plies[0].table, Some(makeup));
}

/// A frame, then a representation of nothing but another frame, then the sheet: an import
/// leaves the sheet out by the whole chain, so the ply has to have it by the whole chain.
#[test]
fn a_shape_is_followed_through_every_relation() {
    for whole in [true, false] {
        let mut p = plate("PLY_LAMINATE", &FOUR[..1], 0.0);
        let f = &mut p.file;
        let model = f.sheet([10.0, 10.0], 1.0);
        let o = f.point([0.0; 3]);
        // A frame of its own in each: one that several list would be one placement.
        let mut chain: Vec<u64> = (0..3)
            .map(|_| {
                let at = f.add(format!("AXIS2_PLACEMENT_3D('',#{o},$,$)"));
                f.add(format!("SHAPE_REPRESENTATION('',(#{at}),#4)"))
            })
            .collect();
        chain.push(f.laid(model));
        let first = chain[0];
        // Round and back to the first: a loop ends.
        chain.push(first);
        for r in chain.windows(2) {
            f.add(format!(
                "SHAPE_REPRESENTATION_RELATIONSHIP('','',#{},#{})",
                r[0], r[1]
            ));
        }
        let (_, d) = f.product("chained", "ply");
        f.uses(p.sequences[0], d);
        if whole {
            f.shape(d, first);
        } else {
            f.aspect(d, "laid ply shape", first);
        }
        let c = f.composites();
        assert_eq!(c.unread, []);
        let shape = &c.plies[1].shapes[0];
        assert_eq!((shape.bodies.len(), shape.placements.len()), (1, 3));
        assert_eq!(f.imported().bodies.len(), 1);
    }
}

/// A ply's shape related to the part's is not the part's: its body stays in the import alone.
#[test]
fn a_plys_shape_ends_where_the_parts_begins() {
    let mut p = plate("PLY_LAMINATE", &FOUR[..1], 0.0);
    let f = &mut p.file;
    let o = f.point([0.0; 3]);
    let at = f.add(format!("AXIS2_PLACEMENT_3D('',#{o},$,$)"));
    let frame = f.add(format!("SHAPE_REPRESENTATION('',(#{at}),#4)"));
    let model = f.sheet([10.0, 10.0], 1.0);
    let body = f.add(format!(
        "MANIFOLD_SURFACE_SHAPE_REPRESENTATION('',(#{model}),#4)"
    ));
    let (_, part) = f.product("part", "part");
    f.shape(part, frame);
    f.add(format!(
        "SHAPE_REPRESENTATION_RELATIONSHIP('','',#{frame},#{body})"
    ));
    let own = f.add(format!("SHAPE_REPRESENTATION('',(#{at}),#4)"));
    f.add(format!(
        "SHAPE_REPRESENTATION_RELATIONSHIP('','',#{own},#{body})"
    ));
    let (_, d) = f.product("founded", "ply");
    f.uses(p.sequences[0], d);
    f.shape(d, own);
    let c = f.composites();
    assert!(c.plies[1].shapes[0].bodies.is_empty());
    let read = f.imported();
    assert!(read.bodies.iter().any(|b| b.entity == model));
    assert_eq!(read.products.placements_of(model).count(), 1);
}

/// What the import leaves out as a layer's and no table read gives is said.
#[test]
fn a_body_left_out_of_the_import_is_read_or_said() {
    // The shape of a sequence, which no field holds.
    let mut p = plate("PLY_LAMINATE", &FOUR[..1], 0.0);
    let f = &mut p.file;
    let model = f.sheet([10.0, 10.0], 1.0);
    let rep = f.laid(model);
    f.shape(p.sequences[0], rep);
    assert_eq!(f.imported().bodies.len(), 1);
    assert!(said(&f.composites(), rep, &UnreadKind::Shape));
    // The plies of a table that is a fault.
    let mut p = plate("PLY_LAMINATE", &FOUR, 0.0);
    p.file.uses(p.sequences[3], p.sequences[1]);
    let c = p.file.composites();
    let shapes = c.unread.iter().filter(|u| u.what == UnreadKind::Shape);
    assert_eq!(shapes.count(), 4);
}

/// Every entity a curve or surface stands on may be written as a complex instance.
#[test]
fn complex_instances_are_read_at_any_depth() {
    let mut p = plate("PLY_LAMINATE", &FOUR[..1], 0.0);
    let f = &mut p.file;
    let item = "GEOMETRIC_REPRESENTATION_ITEM()";
    let named = "REPRESENTATION_ITEM('')";
    let o = f.add(format!("(CARTESIAN_POINT((1.,2.,3.)){item}POINT(){named})"));
    let z = f.add(format!("(DIRECTION((0.,0.,1.)){item}{named})"));
    let at = f.add(format!(
        "(AXIS2_PLACEMENT_3D(#{z},$){item}PLACEMENT(#{o}){named})"
    ));
    let circle = f.add(format!("(CIRCLE(20.)CONIC(#{at})CURVE(){item}{named})"));
    let arc = |f: &mut File, basis: u64| {
        f.add(format!(
            "TRIMMED_CURVE('',#{basis},(PARAMETER_VALUE(0.)),(PARAMETER_VALUE(90.)),.T.,.PARAMETER.)"
        ))
    };
    let simple = arc(f, circle);
    let trimmed = f.add(format!(
        "(BOUNDED_CURVE()CURVE(){item}{named}TRIMMED_CURVE(#{circle},(PARAMETER_VALUE(0.)),\
         (PARAMETER_VALUE(90.)),.T.,.PARAMETER.))"
    ));
    // The finding's: a segment on the circle itself, whatever its schema says of bounds.
    let segments: Vec<String> = [simple, trimmed, circle]
        .iter()
        .map(|c| {
            let s = f.add(format!(
                "(COMPOSITE_CURVE_SEGMENT(.CONTINUOUS.,.T.,#{c})FOUNDED_ITEM())"
            ));
            format!("#{s}")
        })
        .collect();
    let curve = f.add(format!("COMPOSITE_CURVE('',({}),.F.)", segments.join(",")));
    let plane = f.add(format!(
        "(ELEMENTARY_SURFACE(#{at}){item}PLANE(){named}SURFACE())"
    ));
    let cylinder = f.add(format!(
        "(CYLINDRICAL_SURFACE(5.)ELEMENTARY_SURFACE(#{at}){item}{named}SURFACE())"
    ));
    let rep = f.add(format!(
        "SHAPE_REPRESENTATION('',(#{curve},#{plane},#{cylinder},#{o},#{z},#{at}),#4)"
    ));
    f.aspect(p.plies[0], "outer edge", rep);
    let guide = f.add(format!(
        "(BOUNDED_CURVE()COMPOSITE_CURVE(({}),.F.)CURVE()CURVE_11(){item}{named})",
        segments.join(",")
    ));
    f.basis(p.table, guide);
    let c = f.composites();
    assert_eq!(c.unread, []);
    let s = &c.plies[0].shapes[1];
    assert_eq!(s.curves[0].segments.len(), 3);
    assert_eq!((s.surfaces.len(), s.points[0]), (2, [1.0, 2.0, 3.0]));
    assert_eq!((s.directions[0], s.placements.len()), ([0.0, 0.0, 1.0], 1));
    assert!(
        matches!(&c.rosettes[1].basis, Basis::Curve { curve, .. } if curve.segments.len() == 3)
    );
}

/// A composite curve of composite curves is its curves in order, one against its sense
/// backwards.
#[test]
fn a_composite_curve_of_composite_curves_is_one_outline() {
    let mut p = plate("PLY_LAMINATE", &FOUR[..1], 0.0);
    let f = &mut p.file;
    let points: Vec<u64> = (0..4).map(|i| f.point([f64::from(i), 0.0, 0.0])).collect();
    let joined = |f: &mut File, of: &[(u64, &str)]| {
        let of: Vec<String> = of
            .iter()
            .map(|(c, sense)| {
                let s = f.add(format!(
                    "COMPOSITE_CURVE_SEGMENT(.CONTINUOUS.,.{sense}.,#{c})"
                ));
                format!("#{s}")
            })
            .collect();
        f.add(format!("COMPOSITE_CURVE('',({}),.F.)", of.join(",")))
    };
    let lines: Vec<u64> = points
        .windows(2)
        .map(|p| f.add(format!("POLYLINE('',(#{},#{}))", p[0], p[1])))
        .collect();
    let inner = joined(f, &[(lines[0], "T"), (lines[1], "T")]);
    let outer = joined(f, &[(inner, "F"), (lines[2], "T")]);
    let rep = f.add(format!("SHAPE_REPRESENTATION('',(#{outer}),#4)"));
    f.aspect(p.plies[0], "outer edge", rep);
    // One that is its own segment is no curve, and doubling ones end.
    let own = f.add("COMPOSITE_CURVE('',(#1000),.F.)");
    f.text.push_str(&format!(
        "#1000=COMPOSITE_CURVE_SEGMENT(.CONTINUOUS.,.T.,#{own});\n"
    ));
    let mut twice = lines[0];
    for _ in 0..30 {
        twice = joined(f, &[(twice, "T"), (twice, "T")]);
    }
    let bad = f.add(format!("SHAPE_REPRESENTATION('',(#{own},#{twice}),#4)"));
    f.aspect(p.plies[0], "cutouts", bad);
    let c = f.composites();
    let segments = &c.plies[0].shapes[1].curves[0].segments;
    let ends: Vec<_> = segments
        .iter()
        .map(|s| match &*s.curve {
            Curve::Polyline(p) => (p[0][0], s.same_sense),
            other => panic!("{other:?}"),
        })
        .collect();
    assert_eq!(ends, [(1.0, false), (0.0, false), (2.0, true)]);
    assert!(c.plies[0].shapes[2].curves.is_empty());
    assert!(said(&c, own, &UnreadKind::TooMany) && said(&c, twice, &UnreadKind::TooMany));
}

/// Composite curves of composite curves with nothing in them cost no square of the file.
#[test]
fn empty_nested_curves_are_bounded() {
    let mut p = plate("PLY_LAMINATE", &FOUR[..1], 0.0);
    let f = &mut p.file;
    let empty = f.add("COMPOSITE_CURVE('',(),.F.)");
    let wide = |f: &mut File, of: u64| {
        let s = f.add(format!("COMPOSITE_CURVE_SEGMENT(.CONTINUOUS.,.T.,#{of})"));
        let list = vec![format!("#{s}"); 2_000].join(",");
        f.add(format!("COMPOSITE_CURVE('',({list}),.F.)"))
    };
    let inner = wide(f, empty);
    let outer = wide(f, inner);
    let rep = f.add(format!("SHAPE_REPRESENTATION('',(#{outer}),#4)"));
    f.aspect(p.plies[0], "outer edge", rep);
    assert!(said(&f.composites(), outer, &UnreadKind::TooMany));
}

/// Geometry in a related representation is told of its transformation as that of the shape's own.
#[test]
fn a_transformed_related_representation_is_said() {
    let mut p = plate("PLY_LAMINATE", &FOUR[..1], 0.0);
    let f = &mut p.file;
    let at = f.point([1.0, 2.0, 3.0]);
    let reps: Vec<u64> = (0..4)
        .map(|i| {
            let own = f.point([f64::from(i), 2.0, 3.0]);
            f.add(format!("SHAPE_REPRESENTATION('',(#{own}),#4)"))
        })
        .collect();
    for (a, b) in [(reps[0], reps[1]), (reps[1], reps[2])] {
        f.add(format!(
            "SHAPE_REPRESENTATION_RELATIONSHIP('','',#{a},#{b})"
        ));
    }
    let axes = f.add(format!("AXIS2_PLACEMENT_3D('',#{at},$,$)"));
    let by = f.add(format!(
        "ITEM_DEFINED_TRANSFORMATION('','',#{axes},#{axes})"
    ));
    // As a simple instance, which some write.
    f.add(format!(
        "REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION('','',#{},#{},#{by})",
        reps[2], reps[3]
    ));
    f.shape(p.plies[0], reps[0]);
    let c = f.composites();
    let whole = c.plies[0].shapes.iter().find(|s| s.aspect.is_none());
    assert_eq!(whole.unwrap().points.len(), 3);
    assert!(said(&c, reps[2], &UnreadKind::Transformed));
    assert_eq!(c.unread.len(), 1);
}

/// A property of a ply's shape is the ply's, and no shape.
#[test]
fn a_thickness_of_the_shape_is_the_plys() {
    let mut p = plate("PLY_LAMINATE", &FOUR[..1], 0.0);
    let f = &mut p.file;
    let (_, d) = f.product("ply", "ply");
    f.uses(p.sequences[0], d);
    let shape = f.add(format!("PRODUCT_DEFINITION_SHAPE('','',#{d})"));
    f.thickness(shape, 0.5, 1);
    let ply = f.composites().plies.remove(1);
    assert_eq!((ply.thickness, ply.shapes.len()), (Some(0.5), 0));
}

/// A curve nested past the depth the geometry reader follows is a limit's, not malformed.
#[test]
fn a_curve_too_deep_is_too_many() {
    let mut p = plate("PLY_LAMINATE", &FOUR[..1], 0.0);
    let f = &mut p.file;
    let (a, b) = (f.point([0.0; 3]), f.point([1.0, 0.0, 0.0]));
    let mut curve = f.add(format!("POLYLINE('',(#{a},#{b}))"));
    for _ in 0..200 {
        curve = f.add(format!(
            "TRIMMED_CURVE('',#{curve},(PARAMETER_VALUE(0.)),(PARAMETER_VALUE(1.)),.T.,.PARAMETER.)"
        ));
    }
    let rep = f.add(format!("SHAPE_REPRESENTATION('',(#{curve}),#4)"));
    f.aspect(p.plies[0], "outer edge", rep);
    assert!(said(&f.composites(), curve, &UnreadKind::TooMany));
}

/// The layers of a table that is only listed, one under its name before the second edition of
/// AP209 and a smeared material, are in no field of the composite data: they stay in the import.
#[test]
fn the_layers_of_a_table_only_listed_stay_in_the_import() {
    for read_too in [false, true] {
        for name in ["PLY_LAMINATE_DEFINITION", "SMEARED_MATERIAL_DEFINITION"] {
            let mut f = if read_too {
                plate("PLY_LAMINATE", &FOUR[..1], 0.0).file
            } else {
                File::new()
            };
            let before = f.imported();
            let (formation, _) = f.product("panel", "part");
            let t = f.definition(name, "", "", formation);
            let s = f.definition("PLY_LAMINATE_SEQUENCE_DEFINITION", "", "", formation);
            f.uses(t, s);
            let (_, ply) = f.product("old ply", "ply");
            f.uses(s, ply);
            let model = f.sheet([10.0, 10.0], 1.0);
            let rep = f.laid(model);
            f.aspect(ply, "laid ply shape", rep);
            if read_too {
                // Also where a table that is read leads to it.
                let zone = f.definition("PERCENTAGE_LAMINATE_TABLE", "", "", formation);
                let share = f.definition("PERCENTAGE_PLY_DEFINITION", "", "", formation);
                f.uses(zone, share);
                f.uses(share, t);
            }
            let read = f.imported();
            assert!(read.products.parts.iter().any(|p| p.definition == ply));
            assert_eq!(read.bodies.len(), before.bodies.len() + 1);
            assert_eq!(read.bodies.last().unwrap().entity, model);
            assert_eq!(read.layers.len(), before.layers.len());
            let not_parts = read.report.warnings.iter().find_map(|w| match w {
                ImportWarning::PliesNotParts { tables, .. } => Some(tables),
                _ => None,
            });
            assert_eq!(not_parts.is_some(), read_too);
            assert!(not_parts.is_none_or(|tables| !tables.contains(&t)));
        }
    }
}

/// The warning names the bodies that only layers list: not one a part lists too.
#[test]
fn the_bodies_left_out_are_named() {
    let mut p = plate("PLY_LAMINATE", &FOUR[..1], 0.0);
    let f = &mut p.file;
    let model = f.sheet([10.0, 10.0], 1.0);
    let rep = f.laid(model);
    f.aspect(p.plies[0], "outer edge", rep);
    let shared = f.sheet([10.0, 10.0], 2.0);
    let rep = f.laid(shared);
    f.aspect(p.plies[0], "cutouts", rep);
    let (_, part) = f.product("part", "part");
    let own = f.add(format!("SHAPE_REPRESENTATION('',(#{shared}),#4)"));
    f.shape(part, own);
    let read = f.imported();
    let named = read.report.warnings.iter().find_map(|w| match w {
        ImportWarning::PliesNotParts { bodies, .. } => Some(bodies.clone()),
        _ => None,
    });
    let named = named.unwrap();
    assert_eq!(named.len(), 2);
    assert!(named.contains(&model) && !named.contains(&shared));
    let layers: Vec<_> = read.layers.iter().map(|b| b.entity).collect();
    assert_eq!(layers, named);
}

/// An occurrence below a table that leads to no entity is a fault of the file, which the import
/// says as it does of any other.
#[test]
fn an_occurrence_of_a_layer_to_nothing_is_said_by_the_import() {
    let mut p = plate("PLY_LAMINATE", &FOUR, 0.0);
    let left_out = |f: &File| -> Vec<_> {
        let warnings = f.imported().report.warnings;
        let of = warnings.iter().filter_map(|w| match w {
            ImportWarning::RecordLeftOut(e) => e.id(),
            _ => None,
        });
        of.collect()
    };
    assert_eq!(left_out(&p.file), [0_u64; 0]);
    let below_sequence = p.file.uses(p.sequences[1], 99_999);
    let below_ply = p.file.uses(p.plies[0], 99_998);
    assert_eq!(left_out(&p.file), [below_sequence, below_ply]);
}

/// Of two different things the file states where one is meant neither is taken, and that is
/// said. Two that are the same are one.
#[test]
fn of_two_different_statements_none_is_taken() {
    // The angles of one representation.
    for (second, read) in [(45.0, 1), (30.0, 0)] {
        let mut p = plate("PLY_LAMINATE", &[], 0.0);
        let f = &mut p.file;
        let s = f.definition("PLY_LAMINATE_SEQUENCE_DEFINITION", "", "", p.formation);
        f.uses(p.table, s);
        let (_, d) = f.product("ply", "ply");
        f.uses(s, d);
        let m = [45.0, second].map(|a| {
            f.add(format!(
                "MEASURE_REPRESENTATION_ITEM('',PLANE_ANGLE_MEASURE({a:?}),#10)"
            ))
        });
        let rep = f.add(format!(
            "PLY_ANGLE_REPRESENTATION('',(#{},#{}),#4)",
            m[0], m[1]
        ));
        f.property("orientation", d, rep);
        let c = f.composites();
        assert_eq!(c.plies[0].orientations.len(), read);
        assert_eq!(said(&c, rep, &UnreadKind::Angle), read == 0);
    }
    // The lengths and the angles of one shape.
    for (length, angle) in [(2.0, 30.0), (3.0, 40.0)] {
        let mut p = plate("PLY_LAMINATE", &FOUR[..1], 0.0);
        let f = &mut p.file;
        let items: Vec<String> = [(2.0, 30.0), (length, angle)]
            .iter()
            .flat_map(|(l, a)| {
                [
                    format!("MEASURE_REPRESENTATION_ITEM('',LENGTH_MEASURE({l:?}),#1)"),
                    format!("MEASURE_REPRESENTATION_ITEM('',PLANE_ANGLE_MEASURE({a:?}),#10)"),
                ]
            })
            .map(|m| format!("#{}", f.add(m)))
            .collect();
        let rep = f.add(format!("SHAPE_REPRESENTATION('',({}),#4)", items.join(",")));
        f.aspect(p.plies[0], "projected surface ply shape", rep);
        let c = f.composites();
        let shape = &c.plies[0].shapes[1];
        let one = length == 2.0;
        assert_eq!((shape.length.is_some(), shape.angle.is_some()), (one, one));
        for what in [UnreadKind::Length, UnreadKind::Angle] {
            assert_eq!(said(&c, rep, &what), !one);
        }
    }
    // The sides of a base surface, and the base surfaces of a table.
    let mut p = plate("PLY_LAMINATE", &FOUR[..1], 0.0);
    let f = &mut p.file;
    let t = f.definition("PLY_LAMINATE_TABLE", "", "", p.formation);
    let plane = f.plane("base_surface", 0.0);
    let (up, down) = (f.direction([0.0, 0.0, 1.0]), f.direction([0.0, 0.0, -1.0]));
    let rep = f.add(format!(
        "SHAPE_REPRESENTATION('',(#{plane},#{up},#{down}),#4)"
    ));
    f.aspect(t, "base surface", rep);
    let c = f.composites();
    let base = c.table(t).unwrap().base_surface.as_ref().unwrap();
    assert_eq!((base.entity, base.side), (plane, None));
    assert!(said(&c, rep, &UnreadKind::Side));
    f.base(p.table);
    let c = f.composites();
    let table = c.table(p.table).unwrap();
    assert_eq!((&table.base_surface, table.shapes.len()), (&None, 2));
    assert!(said(&c, p.table, &UnreadKind::BaseSurface));
    // The items of a basis.
    let mut p = plate("PLY_LAMINATE", &FOUR[..1], 0.0);
    let f = &mut p.file;
    let o = f.point([0.0; 3]);
    let items = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0]].map(|x| {
        let (z, x) = (f.direction([0.0, 0.0, 1.0]), f.direction(x));
        f.add(format!(
            "(AXIS2_PLACEMENT_3D(#{z},#{x})CARTESIAN_11()GEOMETRIC_REPRESENTATION_ITEM()\
             PLACEMENT(#{o})REPRESENTATION_ITEM(''))"
        ))
    });
    let two = f.add(format!(
        "REINFORCEMENT_ORIENTATION_BASIS('',(#{},#{}),#4)",
        items[0], items[1]
    ));
    f.property("basis", p.table, two);
    let c = f.composites();
    let basis = c.rosettes.iter().find(|r| r.entity == two).unwrap();
    assert_eq!(basis.basis, Basis::Unread);
    assert!(said(&c, two, &UnreadKind::SeveralBases));
    // The parts made from a table, and the tables a laminate is made from.
    let mut p = plate("PLY_LAMINATE", &FOUR[..1], 0.0);
    let f = &mut p.file;
    assert_eq!(f.composites().tables[0].part, Some(p.part));
    let (_, other) = f.product("other", "part");
    f.made_from(other, p.table);
    let c = f.composites();
    assert_eq!(c.tables[0].part, None);
    assert!(said(&c, p.table, &UnreadKind::Part));
    // Both are parts still.
    assert_eq!(f.imported().products.parts.len(), 2);
    let t = f.definition("PLY_LAMINATE_TABLE", "", "", p.formation);
    f.made_from(p.plies[0], p.table);
    f.made_from(p.plies[0], t);
    let c = f.composites();
    assert_eq!(
        (c.plies[0].kind, c.plies[0].table),
        (PlyKind::Laminate, None)
    );
    assert!(said(&c, p.plies[0], &UnreadKind::Table));
}

/// The shares of a percentage ply that differ give none, and that is said.
#[test]
fn shares_that_differ_are_said() {
    let mut p = plate("PLY_LAMINATE", &[], 0.0);
    let f = &mut p.file;
    let t = f.definition("PERCENTAGE_LAMINATE_TABLE", "", "", p.formation);
    let d = f.definition("PRODUCT_DEFINITION", "0", "", p.formation);
    f.uses(t, d);
    let unit = f.add("(NAMED_UNIT(#11)RATIO_UNIT())");
    for (share, read) in [(0.25, Some(0.25)), (0.5, None)] {
        let m = f.add(format!(
            "MEASURE_REPRESENTATION_ITEM('percentage',RATIO_MEASURE({share:?}),#{unit})"
        ));
        let rep = f.add(format!("REPRESENTATION('percentage',(#{m}),#4)"));
        f.property("percentage", d, rep);
        let c = f.composites();
        let ply = c.plies.iter().find(|p| p.definition == d).unwrap();
        assert_eq!(ply.percentage, read);
        assert_eq!(said(&c, d, &UnreadKind::Percentage), read.is_none());
    }
}

/// One curve and one sheet listed in every one of many contexts: what is read again has a limit,
/// and past it that is said. The first two are read whole.
#[test]
fn what_many_contexts_list_is_bounded() {
    let mut p = plate("PLY_LAMINATE", &FOUR[..1], 0.0);
    let f = &mut p.file;
    let points: Vec<String> = (0..10_000)
        .map(|i| format!("#{}", f.point([f64::from(i), 0.0, 0.0])))
        .collect();
    let line = f.add(format!("POLYLINE('',({}))", points.join(",")));
    let sheet = f.sheet([10.0, 10.0], 0.0);
    for i in 0..100 {
        let context = f.add(
            "(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNIT_ASSIGNED_CONTEXT((#1,#10,#3))\
             REPRESENTATION_CONTEXT('',''))",
        );
        // Each curve is another one, over the same points.
        let segment = f.add(format!("COMPOSITE_CURVE_SEGMENT(.CONTINUOUS.,.T.,#{line})"));
        let curve = f.add(format!("COMPOSITE_CURVE('{i}',(#{segment}),.F.)"));
        let rep = f.add(format!(
            "SHAPE_REPRESENTATION('',(#{curve},#{sheet}),#{context})"
        ));
        f.aspect(p.plies[0], "outer edge", rep);
    }
    let c = f.composites();
    let read = |s: &&Shape| !s.curves.is_empty();
    let shapes = &c.plies[0].shapes[1..];
    assert_eq!(shapes.len(), 100);
    assert!(shapes[..2].iter().all(|s| read(&s) && s.bodies.len() == 1));
    let whole = shapes.iter().filter(read).count();
    assert!((2..50).contains(&whole), "{whole}");
    let ends = c.unread.iter().filter(|u| u.what == UnreadKind::TooMany);
    assert!(ends.count() >= 100 - whole);
}

/// A basis that stands in another representation by a transformation is not in the part's
/// coordinates: it gives no direction.
#[test]
fn a_transformed_basis_gives_no_direction() {
    let mut p = plate("PLY_LAMINATE", &FOUR[..1], 0.0);
    let f = &mut p.file;
    let c = f.composites();
    assert!(c.fibre(&c.tables[0], &c.plies[0]).is_some());
    let basis = c.rosettes[0].entity;
    let o = f.point([1.0, 2.0, 3.0]);
    let at = f.add(format!("AXIS2_PLACEMENT_3D('',#{o},$,$)"));
    let own = f.add(format!("SHAPE_REPRESENTATION('',(#{at}),#4)"));
    let by = f.add(format!("ITEM_DEFINED_TRANSFORMATION('','',#{at},#{at})"));
    f.add(format!(
        "(REPRESENTATION_RELATIONSHIP('','',#{own},#{basis})\
         REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION(#{by})\
         SHAPE_REPRESENTATION_RELATIONSHIP())"
    ));
    let c = f.composites();
    assert!(said(&c, basis, &UnreadKind::Transformed));
    assert!(c.rosettes[0].transformed);
    assert_eq!(c.rosettes[0].fibre(0.0), None);
    assert_eq!(c.fibre(&c.tables[0], &c.plies[0]), None);
}

/// A place in the list of bodies kept from before the layers left it still finds its body, and a
/// place in the list of placed bodies its placement.
#[test]
fn an_old_place_still_finds_its_body() {
    let mut p = plate("PLY_LAMINATE", &FOUR, 0.0);
    let f = &mut p.file;
    // A part after the plies, whose shape is related to a ply's.
    let last = f.sheet([10.0, 10.0], 5.0);
    let own = f.add(format!(
        "MANIFOLD_SURFACE_SHAPE_REPRESENTATION('',(#{last}),#4)"
    ));
    let (_, part) = f.product("part", "part");
    f.shape(part, own);
    let founded = f.sheet([10.0, 10.0], 6.0);
    let laid = f.laid(founded);
    f.aspect(p.plies[0], "cutouts", laid);
    f.add(format!(
        "SHAPE_REPRESENTATION_RELATIONSHIP('','',#{own},#{laid})"
    ));
    let ex = f.exchange();
    let read = f.imported();
    let entities = |l: &[ImportedBody]| -> Vec<(usize, u64)> {
        l.iter().map(|b| (b.number, b.entity)).collect()
    };
    let (bodies, layers) = (entities(&read.bodies), entities(&read.layers));
    // The plate's sheet, the four plies', the part's and the ply's founded on it.
    assert_eq!(bodies.iter().map(|b| b.0).collect::<Vec<_>>(), [0, 5]);
    assert_eq!(
        layers.iter().map(|b| b.0).collect::<Vec<_>>(),
        [1, 2, 3, 4, 6]
    );
    assert_eq!((bodies[1].1, layers[4].1), (last, founded));
    // As the file reads with no table in it.
    let text = f
        .whole()
        .replace("PLY_LAMINATE_TABLE", "PLY_LAMINATE_DEFINITION");
    let before = scx_step::read(
        &scx_p21::parse(&text).unwrap().exchange,
        &ReadOptions::default(),
    )
    .unwrap();
    assert_eq!(before.bodies.len(), 7);
    for (n, b) in before.bodies.iter().enumerate() {
        assert_eq!((b.number, read.numbered(n)), (n, Some(b)));
    }
    assert_eq!(read.numbered(7), None);
    assert_eq!(read.numbered(ImportedBody::UNNUMBERED), None);
    let placed =
        |t: &[PlacedBody]| -> Vec<(usize, u64)> { t.iter().map(|p| (p.number, p.body)).collect() };
    let mut now = placed(&read.products.placed);
    now.extend(placed(&read.products.placed_layers));
    now.sort_unstable();
    assert_eq!(now, placed(&before.products.placed));
    assert_eq!(placed(&read.products.placed_layers).len(), 1);
    // And every body is built, in its old place.
    let doc = Document::default();
    let built = import(&ex, &ReadOptions::default(), &mut PlainCx::new().cx(&doc)).unwrap();
    assert_eq!((built.built.len(), built.layers.len()), (2, 5));
    let all: Vec<_> = built.all_built().iter().map(|b| b.entity).collect();
    let old: Vec<_> = before.bodies.iter().map(|b| b.entity).collect();
    assert_eq!(all, old);
}

/// A layer's shape in a context whose units do not read is skipped with that cause; the part is
/// read.
#[test]
fn a_layers_context_without_units_does_not_refuse_the_part() {
    let mut p = plate("PLY_LAMINATE", &FOUR[..1], 0.0);
    let f = &mut p.file;
    let context = f.add("(GEOMETRIC_REPRESENTATION_CONTEXT(3)REPRESENTATION_CONTEXT('',''))");
    let model = f.sheet([10.0, 10.0], 1.0);
    let rep = f.add(format!(
        "MANIFOLD_SURFACE_SHAPE_REPRESENTATION('',(#{model}),#{context})"
    ));
    f.aspect(p.plies[0], "outer edge", rep);
    let read = f.imported();
    assert_eq!((read.bodies.len(), read.layers.len()), (1, 1));
    let [skipped] = &read.skipped[..] else {
        panic!("{:?}", read.skipped)
    };
    assert_eq!(skipped.entity, model);
}

/// The offsets of two curves in one representation are each curve's own; one listed beside them
/// has to agree with each.
#[test]
fn another_curves_own_offset_is_not_a_listed_one() {
    let mut p = plate("PLY_LAMINATE", &FOUR[..1], 0.0);
    let f = &mut p.file;
    let own = |a: f64| format!("MEASURE_WITH_UNIT(PLANE_ANGLE_MEASURE({a:?}),#10)");
    let (o, d) = (f.point([0.0; 3]), f.direction([1.0, 0.0, 0.0]));
    let v = f.add(format!("VECTOR('',#{d},1.)"));
    let curves = [5.0, 9.0].map(|a| {
        f.add(format!(
            "(CURVE()CURVE_11()GEOMETRIC_REPRESENTATION_ITEM()LINE(#{o},#{v})\
             MEASURE_REPRESENTATION_ITEM(){}REPRESENTATION_ITEM(''))",
            own(a)
        ))
    });
    let bases = curves.map(|c| f.basis(p.table, c));
    f.add(format!(
        "REPRESENTATION('',(#{},#{}),#4)",
        curves[0], curves[1]
    ));
    let c = f.composites();
    assert_eq!(c.unread, []);
    let offsets = bases.map(|b| {
        let r = c.rosettes.iter().find(|r| r.entity == b).unwrap();
        let Basis::Curve { offset, .. } = r.basis else {
            panic!("{r:?}")
        };
        offset.to_degrees().round()
    });
    assert_eq!(offsets, [5.0, 9.0]);
}

/// A sheet a part shows by an aspect of its shape, or states by a property, and a ply maps: it
/// is the part's.
#[test]
fn what_an_aspect_of_a_part_shows_stays_in_the_import() {
    for how in 0..3 {
        let mut p = plate("PLY_LAMINATE", &FOUR[..1], 0.0);
        let f = &mut p.file;
        let model = f.sheet([10.0, 10.0], 1.0);
        let rep = f.laid(model);
        let o = f.point([0.0; 3]);
        let at = f.add(format!("AXIS2_PLACEMENT_3D('',#{o},$,$)"));
        let map = f.add(format!("REPRESENTATION_MAP(#{at},#{rep})"));
        let item = f.add(format!("MAPPED_ITEM('',#{map},#{at})"));
        let whole = f.add(format!("SHAPE_REPRESENTATION('',(#{item}),#4)"));
        f.aspect(p.plies[0], "outer edge", whole);
        match how {
            0 => {}
            1 => {
                f.aspect(p.part, "face", rep);
            }
            _ => f.property("surface", p.part, rep),
        }
        let read = f.imported();
        let has = |l: &[ImportedBody]| l.iter().any(|b| b.entity == model);
        assert_eq!((has(&read.bodies), has(&read.layers)), (how > 0, how == 0));
        assert_eq!(said(&f.composites(), rep, &UnreadKind::Shape), how == 0);
    }
}

/// A thickness table whose chain forks takes no piece from a ply of another table.
#[test]
fn a_faulty_zone_leaves_the_pieces_of_a_ply() {
    let mut p = plate("PLY_LAMINATE", &FOUR[..1], 0.0);
    let f = &mut p.file;
    let pieces = ["Q", "R"].map(|n| {
        let (_, d) = f.product(n, "ply");
        f.uses(p.plies[0], d);
        d
    });
    let zone = f.definition("THICKNESS_LAMINATE_TABLE", "", "", p.formation);
    f.uses(zone, p.plies[0]);
    let c = f.composites();
    assert_eq!(c.faults.len(), 1);
    let found: Vec<_> = c.plies[0]
        .pieces
        .iter()
        .map(|&i| c.plies[i].definition)
        .collect();
    assert_eq!(found, pieces);
}

/// The base surface of a whole shape is the one named so, and what else the shape has stays.
#[test]
fn the_base_surface_is_the_one_named_so() {
    let mut p = plate("PLY_LAMINATE", &FOUR[..1], 0.0);
    let f = &mut p.file;
    let t = f.definition("PLY_LAMINATE_TABLE", "", "", p.formation);
    let (other, base) = (f.plane("", 7.0), f.plane("base_surface", 0.0));
    let rep = f.add(format!("SHAPE_REPRESENTATION('',(#{other},#{base}),#4)"));
    f.shape(t, rep);
    let c = f.composites();
    let table = c.table(t).unwrap();
    assert_eq!(table.base_surface.as_ref().map(|b| b.entity), Some(base));
    let left: Vec<_> = table.shapes.iter().flat_map(|s| &s.surfaces).collect();
    assert_eq!(left.iter().map(|s| s.0).collect::<Vec<_>>(), [other]);
    assert_eq!(c.unread, []);
}

/// The plan of a body of many faces is not kept once for each of many contexts.
#[test]
fn a_body_in_many_contexts_is_bounded() {
    let mut p = plate("PLY_LAMINATE", &FOUR[..1], 0.0);
    let f = &mut p.file;
    // The shell of a sheet is the record before its model.
    let shells: Vec<String> = (0..300)
        .map(|i| format!("#{}", f.sheet([1.0, 1.0], f64::from(i)) - 1))
        .collect();
    let model = f.add(format!(
        "SHELL_BASED_SURFACE_MODEL('',({}))",
        shells.join(",")
    ));
    for _ in 0..100 {
        let context = f.add(
            "(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNIT_ASSIGNED_CONTEXT((#1,#10,#3))\
             REPRESENTATION_CONTEXT('',''))",
        );
        let rep = f.add(format!("SHAPE_REPRESENTATION('',(#{model}),#{context})"));
        f.aspect(p.plies[0], "outer edge", rep);
    }
    let c = f.composites();
    let shapes = &c.plies[0].shapes[1..];
    let kept = shapes.iter().filter(|s| !s.bodies.is_empty()).count();
    assert!((2..50).contains(&kept), "{kept}");
    assert!(said(&c, model, &UnreadKind::TooMany));
}

/// A percentage ply that uses two tables does not say which is its makeup.
#[test]
fn two_makeups_of_a_percentage_ply_are_none() {
    let mut p = plate("PLY_LAMINATE", &[], 0.0);
    let f = &mut p.file;
    let t = f.definition("PERCENTAGE_LAMINATE_TABLE", "", "", p.formation);
    let d = f.definition("PRODUCT_DEFINITION", "0", "", p.formation);
    f.uses(t, d);
    let makeups = ["a", "b"].map(|n| f.definition("THICKNESS_LAMINATE_TABLE", "", n, p.formation));
    for (n, m) in makeups.into_iter().enumerate() {
        f.uses(d, m);
        let c = f.composites();
        let ply = c.plies.iter().find(|p| p.definition == d).unwrap();
        assert_eq!(ply.table, (n == 0).then_some(m));
        assert_eq!(said(&c, d, &UnreadKind::Table), n == 1);
    }
}

/// A sheet and a plane that a frame's two related representations both list are one of each.
#[test]
fn what_related_representations_share_is_one() {
    let mut p = plate("PLY_LAMINATE", &FOUR[..1], 0.0);
    let f = &mut p.file;
    let model = f.sheet([10.0, 10.0], 1.0);
    let plane = f.plane("", 3.0);
    let (o, d) = (f.point([1.0, 2.0, 3.0]), f.direction([0.0, 1.0, 0.0]));
    let reps = [0; 2].map(|_| {
        f.add(format!(
            "SHAPE_REPRESENTATION('',(#{model},#{plane},#{o},#{d}),#4)"
        ))
    });
    f.add(format!(
        "SHAPE_REPRESENTATION_RELATIONSHIP('','',#{},#{})",
        reps[0], reps[1]
    ));
    f.aspect(p.plies[0], "outer edge", reps[0]);
    let c = f.composites();
    assert_eq!(c.unread, []);
    let s = &c.plies[0].shapes[1];
    assert_eq!((s.bodies.len(), s.surfaces.len()), (1, 1));
    assert_eq!((s.points.len(), s.directions.len()), (1, 1));
    assert_eq!(s.representations, reps);
}

/// A curve that carries the offset of the basis it also is, as an outline: it is a curve, and
/// its offset no angle of the shape.
#[test]
fn a_curve_that_carries_a_measure_is_a_curve() {
    let mut p = plate("PLY_LAMINATE", &FOUR[..1], 0.0);
    let f = &mut p.file;
    let (o, d) = (f.point([0.0; 3]), f.direction([1.0, 0.0, 0.0]));
    let v = f.add(format!("VECTOR('',#{d},1.)"));
    let curve = f.add(format!(
        "(CURVE()CURVE_11()GEOMETRIC_REPRESENTATION_ITEM()LINE(#{o},#{v})\
         MEASURE_REPRESENTATION_ITEM()MEASURE_WITH_UNIT(PLANE_ANGLE_MEASURE(5.),#10)\
         REPRESENTATION_ITEM(''))"
    ));
    let rep = f.add(format!("SHAPE_REPRESENTATION('',(#{curve}),#4)"));
    f.aspect(p.plies[0], "outer edge", rep);
    let c = f.composites();
    assert_eq!(c.unread, []);
    let s = &c.plies[0].shapes[1];
    assert_eq!((s.curves.len(), s.angle), (1, None));
}

/// A core whose shape is a frame, its bevelled sheet in a representation related to that.
#[test]
fn a_related_bevelled_sheet_gives_a_cores_height() {
    let mut p = plate("COMPOSITE_ASSEMBLY", &FOUR[..1], 0.0);
    let f = &mut p.file;
    let (_, core) = f.product("core", "processed core");
    f.uses(p.sequences[0], core);
    let o = f.point([0.0; 3]);
    let at = f.add(format!("AXIS2_PLACEMENT_3D('',#{o},$,$)"));
    let frame = f.add(format!("SHAPE_REPRESENTATION('',(#{at}),#4)"));
    let height = f.add("MEASURE_REPRESENTATION_ITEM('',LENGTH_MEASURE(10.),#1)");
    let bevel = f.add(format!("BEVELED_SHEET_REPRESENTATION('',(#{height}),#4)"));
    f.add(format!(
        "SHAPE_REPRESENTATION_RELATIONSHIP('','',#{frame},#{bevel})"
    ));
    f.aspect(core, "core shape", frame);
    let c = f.composites();
    assert_eq!(c.unread, []);
    assert_eq!(c.plies[1].thickness, Some(10.0));
    assert_eq!(c.tables[0].thickness, Some(10.0));
}

/// The surfaces made from another surface, as complex instances.
#[test]
fn a_complex_surface_of_a_surface_is_read() {
    for (record, inherits) in [
        ("OFFSET_SURFACE(#B,1.,.F.)", ""),
        (
            "RECTANGULAR_TRIMMED_SURFACE(#B,0.,1.,0.,1.,.T.,.T.)",
            "BOUNDED_SURFACE()",
        ),
    ] {
        let mut p = plate("PLY_LAMINATE", &FOUR[..1], 0.0);
        let f = &mut p.file;
        let basis = f.plane("", 1.0);
        let record = record.replace("#B", &format!("#{basis}"));
        let surface = f.add(format!(
            "({inherits}GEOMETRIC_REPRESENTATION_ITEM(){record}REPRESENTATION_ITEM('')SURFACE())"
        ));
        let rep = f.add(format!("SHAPE_REPRESENTATION('',(#{surface}),#4)"));
        f.aspect(p.plies[0], "projected surface ply shape", rep);
        let c = f.composites();
        assert_eq!(c.unread, []);
        assert_eq!(c.plies[0].shapes[1].surfaces.len(), 1);
    }
}

/// What a base surface's representation has beside the surface and its side stays.
#[test]
fn what_stands_beside_a_base_surface_stays() {
    for beside in 0..4 {
        let mut p = plate("PLY_LAMINATE", &FOUR[..1], 0.0);
        let f = &mut p.file;
        let t = f.definition("PLY_LAMINATE_TABLE", "", "", p.formation);
        let (plane, up) = (f.plane("", 0.0), f.direction([0.0, 0.0, 1.0]));
        let o = f.point([0.0; 3]);
        let more = match beside {
            0 => String::new(),
            1 => format!(",#{}", f.add(format!("AXIS2_PLACEMENT_3D('',#{o},$,$)"))),
            2 => format!(
                ",#{}",
                f.add("MEASURE_REPRESENTATION_ITEM('',LENGTH_MEASURE(2.),#1)")
            ),
            _ => format!(
                ",#{}",
                f.add("MEASURE_REPRESENTATION_ITEM('',PLANE_ANGLE_MEASURE(2.),#10)")
            ),
        };
        let rep = f.add(format!(
            "SHAPE_REPRESENTATION('',(#{plane},#{up}{more}),#4)"
        ));
        f.aspect(t, "base surface", rep);
        let c = f.composites();
        let t = c.table(t).unwrap();
        assert!(t.base_surface.as_ref().unwrap().side.is_some());
        assert_eq!(t.shapes.len(), usize::from(beside > 0));
        let left = t.shapes.first();
        assert_eq!(
            left.map_or(0, |s| s.placements.len()),
            usize::from(beside == 1)
        );
        assert_eq!(left.and_then(|s| s.length).is_some(), beside == 2);
        assert_eq!(left.and_then(|s| s.angle).is_some(), beside == 3);
    }
}

/// A core with one bevelled sheet that states two heights and one that states a third: the two
/// are not settled by the other. One that states none leaves it.
#[test]
fn a_rejected_height_is_not_settled_by_another() {
    for (heights, read) in [(vec![1.0, 3.0], None), (vec![], Some(2.0))] {
        let mut p = plate("COMPOSITE_ASSEMBLY", &FOUR[..1], 0.0);
        let f = &mut p.file;
        let (_, core) = f.product("core", "processed core");
        f.uses(p.sequences[0], core);
        for heights in [heights, vec![2.0]] {
            let items: Vec<String> = heights
                .iter()
                .map(|h| {
                    let m = format!("MEASURE_REPRESENTATION_ITEM('',LENGTH_MEASURE({h:?}),#1)");
                    format!("#{}", f.add(m))
                })
                .collect();
            let rep = f.add(format!(
                "BEVELED_SHEET_REPRESENTATION('',({}),#4)",
                items.join(",")
            ));
            f.aspect(core, "core shape", rep);
        }
        let c = f.composites();
        assert_eq!(c.plies[1].thickness, read);
        assert_eq!(said(&c, core, &UnreadKind::Thickness), read.is_none());
    }
}

/// A shape says whether every body it lists was read: a shell that is not in the file, or a
/// mapped item, is one that was not; a text or a point beside it is none.
#[test]
fn a_shape_says_whether_it_is_whole() {
    let mut p = plate("PLY_LAMINATE", &FOUR[..1], 0.0);
    let f = &mut p.file;
    let model = f.sheet([10.0, 10.0], 1.0);
    let broken = f.add("SHELL_BASED_SURFACE_MODEL('',(#999999))");
    let text = f.add("DESCRIPTIVE_REPRESENTATION_ITEM('','')");
    let mapped = f.add("MAPPED_ITEM('',$,$)");
    for beside in [text, broken, mapped, 999_998] {
        let rep = f.add(format!("SHAPE_REPRESENTATION('',(#{model},#{beside}),#4)"));
        f.aspect(p.plies[0], "projected surface ply shape", rep);
    }
    let c = f.composites();
    let whole: Vec<_> = c.plies[0].shapes.iter().map(|s| s.whole).collect();
    assert_eq!(whole, [true, true, false, false, false]);
    assert!(c.plies[0].shapes.iter().all(|s| s.bodies.len() == 1));
}

/// A ply and a stock material that a table only listed uses too stay in the import, whatever a
/// table that is read uses: the composite data has the ply as well, with its whole shape.
#[test]
fn what_a_listed_table_shares_stays_in_the_import() {
    for shared in [false, true] {
        let mut p = plate("PLY_LAMINATE", &FOUR[..2], 0.0);
        let f = &mut p.file;
        let o = f.point([0.0; 3]);
        let at = f.add(format!("AXIS2_PLACEMENT_3D('',#{o},$,$)"));
        let frame = f.add(format!("SHAPE_REPRESENTATION('',(#{at}),#4)"));
        let model = f.sheet([10.0, 10.0], 1.0);
        let laid = f.laid(model);
        f.add(format!(
            "SHAPE_REPRESENTATION_RELATIONSHIP('','',#{frame},#{laid})"
        ));
        f.shape(p.plies[0], frame);
        let (_, stock) = f.product("loose tape", "filament_assembly");
        if shared {
            let old = f.definition("PLY_LAMINATE_DEFINITION", "", "", p.formation);
            let s = f.definition("PLY_LAMINATE_SEQUENCE_DEFINITION", "", "", p.formation);
            f.uses(old, s);
            f.uses(s, p.plies[0]);
            f.uses(old, stock);
        }
        let read = f.imported();
        let part = |d: u64| read.products.parts.iter().any(|p| p.definition == d);
        assert_eq!((part(p.plies[0]), part(stock)), (shared, shared));
        assert!(!part(p.plies[1]));
        let body = |l: &[ImportedBody]| l.iter().any(|b| b.entity == model);
        assert_eq!((body(&read.bodies), body(&read.layers)), (shared, !shared));
        let c = f.composites();
        let ply = c.plies.iter().find(|x| x.definition == p.plies[0]).unwrap();
        assert!(
            ply.shapes
                .iter()
                .any(|s| s.bodies.iter().any(|b| b.entity == model))
        );
    }
}

/// A percentage ply made from one table that uses another does not say which is its makeup.
#[test]
fn makeups_by_both_ways_have_to_agree() {
    for same in [true, false] {
        let mut p = plate("PLY_LAMINATE", &[], 0.0);
        let f = &mut p.file;
        let t = f.definition("PERCENTAGE_LAMINATE_TABLE", "", "", p.formation);
        let d = f.definition("PRODUCT_DEFINITION", "0", "", p.formation);
        f.uses(t, d);
        let [a, b] =
            ["a", "b"].map(|n| f.definition("THICKNESS_LAMINATE_TABLE", "", n, p.formation));
        f.made_from(d, a);
        f.uses(d, if same { a } else { b });
        let c = f.composites();
        let ply = c.plies.iter().find(|p| p.definition == d).unwrap();
        assert_eq!(ply.table, same.then_some(a));
        assert_eq!(said(&c, d, &UnreadKind::Table), !same);
    }
}

/// A sheet a layer lists in inches and one part in millimetres, and another part related to the
/// layer's representation: it is read in millimetres, so its old place in the second part is
/// 25.4 times as large.
#[test]
fn a_placed_layer_has_the_scale_of_the_unit_it_is_read_in() {
    let mut p = plate("PLY_LAMINATE", &FOUR[..1], 0.0);
    let f = &mut p.file;
    let inches = f.add(
        "(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNIT_ASSIGNED_CONTEXT((#9,#10,#3))\
         REPRESENTATION_CONTEXT('',''))",
    );
    f.text = f.text.replace(
        "(LENGTH_MEASURE_WITH_UNIT()MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#1))",
        "LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#1)",
    );
    let model = f.sheet([10.0, 10.0], 0.0);
    let layer = f.add(format!(
        "MANIFOLD_SURFACE_SHAPE_REPRESENTATION('',(#{model}),#{inches})"
    ));
    f.aspect(p.plies[0], "cutouts", layer);
    let own = f.add(format!(
        "MANIFOLD_SURFACE_SHAPE_REPRESENTATION('',(#{model}),#4)"
    ));
    let (_, q) = f.product("q", "part");
    f.shape(q, own);
    let o = f.point([0.0; 3]);
    let at = f.add(format!("AXIS2_PLACEMENT_3D('',#{o},$,$)"));
    let frame = f.add(format!("SHAPE_REPRESENTATION('',(#{at}),#4)"));
    f.add(format!(
        "SHAPE_REPRESENTATION_RELATIONSHIP('','',#{frame},#{layer})"
    ));
    let (_, a) = f.product("a", "part");
    f.shape(a, frame);
    let read = f.imported();
    let body = read.bodies.iter().find(|b| b.entity == model).unwrap();
    assert!((body.context.units.len - 1.0).abs() < 1e-12);
    let [placed] = &read.products.placed_layers[..] else {
        panic!("{:?}", read.products.placed_layers)
    };
    let World::Placed(world) = placed.world else {
        panic!("{:?}", placed.world)
    };
    let x = world.apply(scx_num::vector3d::Point3::new(1.0, 0.0, 0.0)).x;
    assert!((x - 25.4).abs() < 1e-12, "{x}");
}

/// A piece is listed for each occurrence that uses it, one that two branches share for each of
/// them. Only one that leads back to itself is a loop.
#[test]
fn a_piece_used_twice_is_no_loop() {
    let pieces = |uses: &[[usize; 2]]| {
        let mut p = plate("PLY_LAMINATE", &FOUR[..1], 0.0);
        let f = &mut p.file;
        let mut all = vec![p.plies[0]];
        all.extend(["a", "b", "leaf"].map(|n| f.product(n, "ply").1));
        let occurrences: Vec<u64> = uses.iter().map(|&[a, b]| f.uses(all[a], all[b])).collect();
        let c = f.composites();
        let found = c.plies[0].pieces.iter().map(|&i| c.plies[i].definition);
        let found = found.map(|d| all.iter().position(|x| *x == d).unwrap());
        let loops = c.unread.iter().filter(|u| u.what == UnreadKind::PiecesLoop);
        let loops = loops.map(|u| occurrences.iter().position(|o| *o == u.entity).unwrap());
        (found.collect::<Vec<_>>(), loops.collect::<Vec<_>>())
    };
    assert_eq!(pieces(&[[0, 1], [0, 1]]), (vec![1, 1], vec![]));
    let shared = [[0, 1], [0, 2], [1, 3], [2, 3]];
    assert_eq!(pieces(&shared), (vec![1, 3, 2, 3], vec![]));
    assert_eq!(pieces(&[[0, 1], [1, 2], [2, 1]]), (vec![1, 2], vec![2]));
    assert_eq!(pieces(&[[0, 1], [1, 0]]), (vec![1], vec![1]));
}

/// A bevelled sheet of a height below 0 states none, as a thickness below 0 does, and no other
/// sheet settles it.
#[test]
fn a_height_below_zero_is_rejected() {
    for (heights, read) in [
        (&[-10.0][..], None),
        (&[2.0, -10.0], None),
        (&[0.0], Some(0.0)),
        (&[2.0], Some(2.0)),
    ] {
        let mut p = plate("COMPOSITE_ASSEMBLY", &FOUR[..1], 0.0);
        let f = &mut p.file;
        let (_, core) = f.product("core", "processed core");
        f.uses(p.sequences[0], core);
        for h in heights {
            let m = f.add(format!(
                "MEASURE_REPRESENTATION_ITEM('',LENGTH_MEASURE({h:?}),#1)"
            ));
            let rep = f.add(format!("BEVELED_SHEET_REPRESENTATION('',(#{m}),#4)"));
            f.aspect(core, "core shape", rep);
        }
        let c = f.composites();
        assert_eq!(c.plies[1].thickness, read);
        assert_eq!(said(&c, core, &UnreadKind::Thickness), read.is_none());
    }
}

/// The practice names no property for a thickness or a share, so one with no name is it; one of
/// another name is not, and is listed where nothing else is stated. A core has its height then.
#[test]
fn a_measure_of_another_name_is_not_the_value() {
    for (name, taken) in [("width", false), ("", true), ("Ply Thickness", true)] {
        let mut p = plate("COMPOSITE_ASSEMBLY", &[], 0.0);
        let f = &mut p.file;
        let s = f.definition(
            "COMPOSITE_ASSEMBLY_SEQUENCE_DEFINITION",
            "",
            "",
            p.formation,
        );
        f.uses(p.table, s);
        let mut state = |category: &str| {
            let (_, d) = f.product(category, category);
            f.uses(s, d);
            let m = f.add(format!(
                "MEASURE_REPRESENTATION_ITEM('{name}',LENGTH_MEASURE(200.),#1)"
            ));
            let rep = f.add(format!("REPRESENTATION('',(#{m}),#4)"));
            f.property(name, d, rep);
            (d, m)
        };
        let (_, of_ply) = state("ply");
        let (core, of_core) = state("processed core");
        let m = f.add("MEASURE_REPRESENTATION_ITEM('',LENGTH_MEASURE(10.),#1)");
        let rep = f.add(format!("BEVELED_SHEET_REPRESENTATION('',(#{m}),#4)"));
        f.aspect(core, "core shape", rep);
        let c = f.composites();
        let thick: Vec<_> = c.plies.iter().map(|p| p.thickness).collect();
        let (ply, core) = if taken {
            (Some(200.0), 200.0)
        } else {
            (None, 10.0)
        };
        assert_eq!(thick, [ply, Some(core)]);
        for m in [of_ply, of_core] {
            assert_eq!(said(&c, m, &UnreadKind::OtherMeasure), !taken, "{name}");
        }
    }
    for (name, read) in [
        ("fibre volume", None),
        ("", Some(0.5)),
        ("percent", Some(0.5)),
    ] {
        let mut p = plate("PLY_LAMINATE", &[], 0.0);
        let f = &mut p.file;
        let t = f.definition("PERCENTAGE_LAMINATE_TABLE", "", "", p.formation);
        let d = f.definition("PRODUCT_DEFINITION", "0", "", p.formation);
        f.uses(t, d);
        let unit = f.add("(NAMED_UNIT(#11)RATIO_UNIT())");
        let m = f.add(format!(
            "MEASURE_REPRESENTATION_ITEM('{name}',RATIO_MEASURE(0.5),#{unit})"
        ));
        let rep = f.add(format!("REPRESENTATION('',(#{m}),#4)"));
        f.property("", d, rep);
        let c = f.composites();
        let ply = c.plies.iter().find(|p| p.definition == d).unwrap();
        assert_eq!(ply.percentage, read);
        assert_eq!(said(&c, m, &UnreadKind::OtherMeasure), read.is_none());
    }
}

/// A basis by a placement as a simple instance with the placement's attributes reads as the
/// complex one. The schema has the complex one alone.
#[test]
fn a_simple_placement_basis_is_read() {
    let mut p = plate("PLY_LAMINATE", &FOUR[..1], 0.0);
    let f = &mut p.file;
    let o = f.point([1.0, 2.0, 3.0]);
    let (z, x) = (f.direction([0.0, 0.0, 1.0]), f.direction([0.0, 1.0, 0.0]));
    for name in ["CARTESIAN_11", "POLAR_11"] {
        let simple = f.add(format!("{name}('n',#{o},#{z},#{x})"));
        let complex = f.add(format!(
            "(AXIS2_PLACEMENT_3D(#{z},#{x}){}GEOMETRIC_REPRESENTATION_ITEM()\
             PLACEMENT(#{o}){}REPRESENTATION_ITEM('n'))",
            if name == "CARTESIAN_11" {
                "CARTESIAN_11()"
            } else {
                ""
            },
            if name == "POLAR_11" { "POLAR_11()" } else { "" },
        ));
        let bases = [simple, complex].map(|item| f.basis(p.table, item));
        let c = f.composites();
        assert_eq!(c.unread, []);
        let [a, b] = bases.map(|b| c.rosettes.iter().find(|r| r.entity == b).unwrap());
        assert_eq!((&a.name, &a.basis), (&b.name, &b.basis));
        assert_ne!(a.basis, Basis::Unread);
    }
    // One with a name alone has no placement, and is listed.
    let bare = f.add("CARTESIAN_11('n')");
    let bare = f.basis(p.table, bare);
    let c = f.composites();
    assert!(c.unread.iter().any(|u| u.entity == bare));
}

/// One of the three names of a measure, its item's, its representation's or its property's, has
/// to be a thickness' or a share's own: a tolerance of one is another value.
#[test]
fn a_tolerance_is_no_thickness() {
    let mut p = plate("PLY_LAMINATE", &[], 0.0);
    let f = &mut p.file;
    let s = f.definition("PLY_LAMINATE_SEQUENCE_DEFINITION", "", "", p.formation);
    f.uses(p.table, s);
    let t = f.definition("PERCENTAGE_LAMINATE_TABLE", "", "", p.formation);
    let unit = f.add("(NAMED_UNIT(#11)RATIO_UNIT())");
    let mut ply = |stated: &[([&str; 3], f64)], share: bool| {
        let (_, d) = f.product("ply", "ply");
        f.uses(if share { t } else { s }, d);
        let mut last = 0;
        for ([item, rep, property], v) in stated {
            last = f.add(if share {
                format!("MEASURE_REPRESENTATION_ITEM('{item}',RATIO_MEASURE({v:?}),#{unit})")
            } else {
                format!("MEASURE_REPRESENTATION_ITEM('{item}',LENGTH_MEASURE({v:?}),#1)")
            });
            let rep = f.add(format!("REPRESENTATION('{rep}',(#{last}),#4)"));
            f.property(property, d, rep);
        }
        (d, last)
    };
    let own = (["thickness"; 3], 2.0);
    let tolerance = (["core thickness tolerance", "", ""], 0.1);
    let (both, _) = ply(&[own, tolerance], false);
    let (alone, listed) = ply(&[tolerance], false);
    let parts = [
        ["Thickness", "", ""],
        ["", "thickness", ""],
        ["", "x", "thickness"],
    ];
    let named = parts.map(|n| ply(&[(n, 3.0)], false).0);
    let off = (["percentage tolerance", "", ""], 0.1);
    let (share, _) = ply(&[(["percentage"; 3], 0.5), off], true);
    let (no_share, _) = ply(&[off], true);
    let c = f.composites();
    let of = |d: u64| c.plies.iter().find(|p| p.definition == d).unwrap();
    assert_eq!((of(both).thickness, of(alone).thickness), (Some(2.0), None));
    assert!(said(&c, listed, &UnreadKind::OtherMeasure));
    assert!(named.iter().all(|d| of(*d).thickness == Some(3.0)));
    assert_eq!(
        (of(share).percentage, of(no_share).percentage),
        (Some(0.5), None)
    );
}

/// A shape's representation placed by a `CONTEXT_DEPENDENT_SHAPE_REPRESENTATION` that is of the
/// ply and of no occurrence is not placed in an assembly: its transformation is said.
#[test]
fn a_placement_of_no_occurrence_is_said() {
    for of_occurrence in [false, true] {
        let mut p = plate("PLY_LAMINATE", &FOUR[..1], 0.0);
        let f = &mut p.file;
        let o = f.point([1.0, 2.0, 3.0]);
        let [own, laid] = [0; 2].map(|_| f.add(format!("SHAPE_REPRESENTATION('',(#{o}),#4)")));
        f.aspect(p.plies[0], "outer edge", laid);
        let at = f.add(format!("AXIS2_PLACEMENT_3D('',#{o},$,$)"));
        let by = f.add(format!("ITEM_DEFINED_TRANSFORMATION('','',#{at},#{at})"));
        let link = f.add(format!(
            "(REPRESENTATION_RELATIONSHIP('','',#{own},#{laid})\
             REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION(#{by})\
             SHAPE_REPRESENTATION_RELATIONSHIP())"
        ));
        let (_, wing) = f.product("wing", "part");
        let occurrence = f.uses(wing, p.plies[0]);
        let of = if of_occurrence {
            occurrence
        } else {
            p.plies[0]
        };
        let pds = f.add(format!("PRODUCT_DEFINITION_SHAPE('','',#{of})"));
        f.add(format!(
            "CONTEXT_DEPENDENT_SHAPE_REPRESENTATION(#{link},#{pds})"
        ));
        let c = f.composites();
        assert_eq!(said(&c, laid, &UnreadKind::Transformed), !of_occurrence);
    }
}

/// A surface model of a thousand closed shells beside an open one is as many bodies: each shape
/// that lists it is charged for all of them, and past the limit that is said.
#[test]
fn the_pieces_of_a_shared_body_are_counted() {
    let mut p = plate("PLY_LAMINATE", &FOUR[..1], 0.0);
    let f = &mut p.file;
    let model = f.sheet([1.0, 1.0], 0.0);
    // The records before a sheet's model are its shell and its face.
    let (open, face) = (model - 1, model - 2);
    let mut shells = vec![format!("#{open}")];
    for _ in 0..1_000 {
        shells.push(format!("#{}", f.add(format!("CLOSED_SHELL('',(#{face}))"))));
    }
    let model = f.add(format!(
        "SHELL_BASED_SURFACE_MODEL('',({}))",
        shells.join(",")
    ));
    let rep = f.laid(model);
    for _ in 0..1_100 {
        f.aspect(p.plies[0], "outer edge", rep);
    }
    let c = f.composites();
    let shapes = &c.plies[0].shapes[1..];
    let kept: usize = shapes.iter().map(|s| s.bodies.len()).sum();
    assert_eq!(shapes[0].bodies.len(), 1_001);
    assert!(kept <= 1_001_000, "{kept}");
    assert!(said(&c, model, &UnreadKind::TooMany));
    assert!(shapes.iter().all(|s| s.whole == (s.bodies.len() == 1_001)));
}

/// An angle or a flag a shape lists beside a curve under a name of its own is no offset and no
/// sense of the basis that curve is too. One in the basis itself, which it can only be meant for,
/// leaves the basis unread.
#[test]
fn another_angle_beside_a_curve_is_no_offset() {
    let bevel = "MEASURE_REPRESENTATION_ITEM('bevel',PLANE_ANGLE_MEASURE(30.),#10)";
    let closed = "BOOLEAN_REPRESENTATION_ITEM('closed',.T.)";
    let own = "MEASURE_REPRESENTATION_ITEM('fiber_11_offset',PLANE_ANGLE_MEASURE(5.),#10)";
    let blank = "MEASURE_REPRESENTATION_ITEM('',PLANE_ANGLE_MEASURE(7.),#10)";
    for (listed, degrees) in [
        (vec![bevel, closed], 0.0),
        (vec![bevel, own], 5.0),
        (vec![bevel, blank], 7.0),
    ] {
        let mut p = plate("PLY_LAMINATE", &FOUR[..1], 0.0);
        let f = &mut p.file;
        let o = f.point([0.0; 3]);
        let at = f.add(format!("AXIS2_PLACEMENT_3D('',#{o},$,$)"));
        let curve = f.add(format!(
            "(CIRCLE(20.)CONIC(#{at})CURVE()CURVE_11()GEOMETRIC_REPRESENTATION_ITEM()\
             REPRESENTATION_ITEM(''))"
        ));
        let basis = f.basis(p.table, curve);
        let listed: Vec<String> = listed.iter().map(|m| format!("#{}", f.add(m))).collect();
        let rep = f.add(format!(
            "SHAPE_REPRESENTATION('',(#{curve},{}),#4)",
            listed.join(",")
        ));
        f.aspect(p.plies[0], "outer edge", rep);
        let c = f.composites();
        let r = c.rosettes.iter().find(|r| r.entity == basis).unwrap();
        let Basis::Curve {
            offset, reverse, ..
        } = r.basis
        else {
            panic!("{r:?}")
        };
        assert!((offset.to_degrees() - degrees).abs() < 1e-9, "{offset}");
        assert!(!reverse);
        let within = f.add(format!(
            "REINFORCEMENT_ORIENTATION_BASIS('',(#{curve},{}),#4)",
            listed[0]
        ));
        f.property("basis", p.table, within);
        assert!(said(&f.composites(), within, &UnreadKind::CurveOffset));
    }
}

/// One surface that two representations in different units list is two surfaces.
#[test]
fn a_base_surface_in_two_units_is_said() {
    for (unit, one) in [("#1", true), ("#13", false)] {
        let mut p = plate("PLY_LAMINATE", &FOUR[..1], 0.0);
        let f = &mut p.file;
        f.text
            .push_str("#13=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.CENTI.,.METRE.));\n");
        let t = f.definition("PLY_LAMINATE_TABLE", "", "", p.formation);
        let plane = f.plane("base_surface", 3.0);
        let context = f.add(format!(
            "(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNIT_ASSIGNED_CONTEXT(({unit},#10,#3))\
             REPRESENTATION_CONTEXT('',''))"
        ));
        for context in [4, context] {
            let rep = f.add(format!("SHAPE_REPRESENTATION('',(#{plane}),#{context})"));
            f.aspect(t, "base surface", rep);
        }
        let c = f.composites();
        assert_eq!(c.table(t).unwrap().base_surface.is_some(), one);
        assert_eq!(said(&c, t, &UnreadKind::BaseSurface), !one);
    }
}

/// A relationship that places an occurrence, with no transformation, does not make the shape of
/// the assembly it is in the ply's.
#[test]
fn an_occurrences_placement_joins_no_shapes() {
    for placed in [true, false] {
        let mut p = plate("PLY_LAMINATE", &FOUR[..1], 0.0);
        let f = &mut p.file;
        let o = f.point([1.0, 2.0, 3.0]);
        let [laid, other] = [0; 2].map(|_| {
            let own = f.point([4.0, 5.0, 6.0]);
            f.add(format!("SHAPE_REPRESENTATION('',(#{o},#{own}),#4)"))
        });
        f.aspect(p.plies[0], "outer edge", laid);
        let link = f.add(format!(
            "SHAPE_REPRESENTATION_RELATIONSHIP('','',#{laid},#{other})"
        ));
        if placed {
            let (_, wing) = f.product("wing", "part");
            let of = f.uses(wing, p.plies[0]);
            let pds = f.add(format!("PRODUCT_DEFINITION_SHAPE('','',#{of})"));
            f.add(format!(
                "CONTEXT_DEPENDENT_SHAPE_REPRESENTATION(#{link},#{pds})"
            ));
        }
        let c = f.composites();
        let points = c.plies[0].shapes[1].points.len();
        assert_eq!(points, if placed { 2 } else { 3 });
    }
}

/// One surface listed in two units is two, whatever it is and wherever it lies: a plane through
/// the origin too. In two contexts of the same units it is one.
#[test]
fn a_surface_is_told_by_its_units_and_not_by_its_shape() {
    for (unit, one) in [("#1", true), ("#13", false)] {
        let mut p = plate("PLY_LAMINATE", &FOUR[..1], 0.0);
        let f = &mut p.file;
        f.text
            .push_str("#13=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.CENTI.,.METRE.));\n");
        let t = f.definition("PLY_LAMINATE_TABLE", "", "", p.formation);
        let plane = f.plane("base_surface", 0.0);
        let context = f.add(format!(
            "(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNIT_ASSIGNED_CONTEXT(({unit},#10,#3))\
             REPRESENTATION_CONTEXT('',''))"
        ));
        for context in [4, context] {
            let rep = f.add(format!("SHAPE_REPRESENTATION('',(#{plane}),#{context})"));
            f.aspect(t, "base surface", rep);
        }
        let c = f.composites();
        assert_eq!(c.table(t).unwrap().base_surface.is_some(), one);
        assert_eq!(said(&c, t, &UnreadKind::BaseSurface), !one);
    }
}

/// A curve on two surfaces that are each swept along the curve below, and that curve itself: met
/// by shape, the long line at its end is met as often as two to the power of the depth, for each
/// context. By its entity and units it is told at once.
#[test]
fn a_deep_base_surface_is_told_at_once() {
    let mut p = plate("PLY_LAMINATE", &FOUR[..1], 0.0);
    let f = &mut p.file;
    let t = f.definition("PLY_LAMINATE_TABLE", "", "", p.formation);
    let (a, b) = (f.point([0.0; 3]), f.point([1.0, 0.0, 0.0]));
    let up = f.direction([0.0, 0.0, 1.0]);
    let up = f.add(format!("VECTOR('',#{up},1.)"));
    let line = vec![format!("#{a},#{b}"); 25_000].join(",");
    let mut curve = f.add(format!("POLYLINE('',({line}))"));
    let swept = |f: &mut File, curve: u64| {
        f.add(format!(
            "SURFACE_OF_LINEAR_EXTRUSION('base_surface',#{curve},#{up})"
        ))
    };
    // The reader follows geometry to a depth of 12.
    let mut below = curve;
    for _ in 0..10 {
        let on = swept(f, below);
        below = curve;
        curve = f.add(format!(
            "SURFACE_CURVE('',#{curve},(#{on},#{on}),.CURVE_3D.)"
        ));
    }
    let surface = swept(f, curve);
    for _ in 0..15 {
        let context = f.add(
            "(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNIT_ASSIGNED_CONTEXT((#1,#10,#3))\
             REPRESENTATION_CONTEXT('',''))",
        );
        let rep = f.add(format!("SHAPE_REPRESENTATION('',(#{surface}),#{context})"));
        f.aspect(t, "base surface", rep);
    }
    let c = f.composites();
    let t = c.table(t).unwrap();
    let base = t.base_surface.as_ref().unwrap();
    assert_eq!(base.entity, surface, "{:?}", c.unread);
    // One reading for all the contexts, so nothing is there to compare.
    let others: Vec<_> = t.shapes.iter().flat_map(|s| &s.surfaces).collect();
    assert_eq!(others.len(), 14);
    assert!(others.iter().all(|s| Arc::ptr_eq(&s.1, &base.surface)));
}

/// Two directions of one sense and different lengths are one side, given as the first is written.
#[test]
fn a_side_is_a_direction_of_any_length() {
    for (second, one) in [
        ([0.0, 0.0, 2.0], true),
        ([0.0, 0.0, 1e-200], true),
        ([0.0, 0.0, -1.0], false),
        ([0.0, 0.1, 1.0], false),
    ] {
        let mut p = plate("PLY_LAMINATE", &FOUR[..1], 0.0);
        let f = &mut p.file;
        let t = f.definition("PLY_LAMINATE_TABLE", "", "", p.formation);
        let plane = f.plane("", 0.0);
        let (a, b) = (f.direction([0.0, 0.0, 3.0]), f.direction(second));
        let rep = f.add(format!("SHAPE_REPRESENTATION('',(#{plane},#{a},#{b}),#4)"));
        f.aspect(t, "base surface", rep);
        let c = f.composites();
        let base = c.table(t).unwrap().base_surface.as_ref().unwrap();
        assert_eq!(base.side, one.then_some([0.0, 0.0, 3.0]));
        assert_eq!(said(&c, rep, &UnreadKind::Side), !one);
    }
}

/// A long name that much of a file lists or shares is looked at once for each list, and copied
/// up to a limit, past which that is said: each of these files would take gigabytes else.
#[test]
fn a_long_shared_name_costs_no_square() {
    let long = "x".repeat(400_000);
    let mut p = plate("PLY_LAMINATE", &FOUR[..1], 0.0);
    let f = &mut p.file;
    let many = |id: u64| vec![format!("#{id}"); 60_000].join(",");
    let measure = f.add(format!(
        "MEASURE_REPRESENTATION_ITEM('{long}',LENGTH_MEASURE(1.),#1)"
    ));
    let rep = f.add(format!("REPRESENTATION('',({}),#4)", many(measure)));
    f.property("", p.plies[0], rep);
    let product = f.add("PRODUCT('','','',(#6))");
    f.add(format!(
        "PRODUCT_RELATED_PRODUCT_CATEGORY('{long}','',({}))",
        many(product)
    ));
    let c = f.composites();
    assert_eq!(c.plies[0].thickness, Some(0.125));
    let mut p = plate("PLY_LAMINATE", &FOUR[..1], 0.0);
    let f = &mut p.file;
    let o = f.point([0.0; 3]);
    let rep = f.add(format!("SHAPE_REPRESENTATION('{long}',(#{o}),#4)"));
    for _ in 0..5_000 {
        f.shape(p.plies[0], rep);
    }
    let c = f.composites();
    let named = c.plies[0]
        .shapes
        .iter()
        .filter(|s| s.name.len() == long.len());
    assert_eq!(named.count(), 100_000_000 / long.len());
    assert_eq!(c.plies[0].shapes.len(), 5_001);
    assert!(said(&c, rep, &UnreadKind::TooMany));
}

/// Layers whose thicknesses add up to no finite number give their table none.
#[test]
fn a_sum_that_is_not_finite_is_no_thickness() {
    for (thickness, sum) in [(1e308, None), (2.0, Some(4.0))] {
        let mut p = plate("PLY_LAMINATE", &[], 0.0);
        let f = &mut p.file;
        let mut before = p.table;
        for _ in 0..2 {
            let s = f.definition("PLY_LAMINATE_SEQUENCE_DEFINITION", "", "", p.formation);
            f.uses(before, s);
            before = s;
            let (_, d) = f.product("ply", "ply");
            f.uses(s, d);
            f.thickness(d, thickness, 1);
        }
        assert_eq!(f.composites().tables[0].thickness, sum);
    }
}

/// A shape that names a representation that is not in the file, or an entity that is none, is
/// listed, by an aspect and as the whole shape.
#[test]
fn a_shape_without_its_representation_is_said() {
    for whole in [false, true] {
        let shape = |rep: Option<u64>| {
            let mut p = plate("PLY_LAMINATE", &FOUR[..1], 0.0);
            let f = &mut p.file;
            let o = f.point([0.0; 3]);
            let rep = rep.unwrap_or(o);
            if whole {
                f.shape(p.plies[0], rep);
            } else {
                f.aspect(p.plies[0], "outer edge", rep);
            }
            let c = f.composites();
            assert_eq!(c.plies[0].shapes.len(), 1);
            let [said] = &c.unread[..] else {
                panic!("{:?}", c.unread)
            };
            assert_eq!(said.entity, rep);
            let UnreadKind::Malformed(why) = &said.what else {
                panic!("{:?}", said.what)
            };
            why.name()
        };
        // One that is not there, and a point.
        assert_eq!(shape(Some(999_999)), "missing");
        assert_eq!(shape(None), "wrong_type");
    }
}

/// The representation of an aspect given to it directly: a `PROPERTY_DEFINITION_REPRESENTATION`
/// may, a `SHAPE_DEFINITION_REPRESENTATION` needs a property between, and what it means is as
/// plain without. The shape is the ply's, and its body no part's.
#[test]
fn a_representation_given_to_an_aspect_is_its_shape() {
    for record in [
        "PROPERTY_DEFINITION_REPRESENTATION",
        "SHAPE_DEFINITION_REPRESENTATION",
    ] {
        let mut p = plate("PLY_LAMINATE", &FOUR[..1], 0.0);
        let f = &mut p.file;
        let model = f.sheet([10.0, 10.0], 1.0);
        let rep = f.laid(model);
        let pds = f.add(format!("PRODUCT_DEFINITION_SHAPE('','',#{})", p.plies[0]));
        let aspect = f.add(format!("SHAPE_ASPECT('laid ply shape','',#{pds},.T.)"));
        f.add(format!("{record}(#{aspect},#{rep})"));
        let c = f.composites();
        assert_eq!(c.unread, []);
        let shape = c.plies[0].shapes.iter().find(|s| s.aspect == Some(aspect));
        assert_eq!(shape.map(|s| s.bodies[0].entity), Some(model), "{record}");
        let read = f.imported();
        assert!(read.bodies.iter().all(|b| b.entity != model));
        assert!(read.layers.iter().any(|b| b.entity == model));
    }
}

/// A representation related to a shape's that is not in the file, or is none, is listed, and the
/// shape is not whole.
#[test]
fn a_related_representation_that_is_none_is_said() {
    for missing in [true, false] {
        let mut p = plate("PLY_LAMINATE", &FOUR[..1], 0.0);
        let f = &mut p.file;
        let o = f.point([0.0; 3]);
        let rep = f.add(format!("SHAPE_REPRESENTATION('',(#{o}),#4)"));
        let other = if missing { 999_999 } else { o };
        f.add(format!(
            "SHAPE_REPRESENTATION_RELATIONSHIP('','',#{rep},#{other})"
        ));
        f.aspect(p.plies[0], "outer edge", rep);
        let c = f.composites();
        let shape = &c.plies[0].shapes[1];
        assert_eq!((shape.points.len(), shape.whole), (1, false));
        let [said] = &c.unread[..] else {
            panic!("{:?}", c.unread)
        };
        assert_eq!(said.entity, other);
        assert!(matches!(said.what, UnreadKind::Malformed(_)));
    }
}

/// An occurrence that names its parent and no child is a layer the file does not say: the table
/// is a fault, not one with a layer less. One of a ply is a piece that is not said.
#[test]
fn an_occurrence_with_no_child_is_a_fault_of_its_table() {
    let none = |f: &mut File, parent: u64, zone: &str| {
        f.add(format!(
            "NEXT_ASSEMBLY_USAGE_OCCURRENCE('x','','{zone}',#{parent},$,$)"
        ))
    };
    let mut p = plate("PLY_LAMINATE", &FOUR, 0.0);
    let f = &mut p.file;
    let of_sequence = none(f, p.sequences[1], "");
    let mut faults = vec![(p.table, of_sequence)];
    let zone = f.definition("THICKNESS_LAMINATE_TABLE", "", "z", p.formation);
    f.uses_in(zone, p.plies[0], "z");
    faults.push((zone, none(f, p.plies[0], "z")));
    let shares = f.definition("PERCENTAGE_LAMINATE_TABLE", "", "", p.formation);
    faults.push((shares, none(f, shares, "")));
    let whole = f.definition("THICKNESS_LAMINATE_TABLE", "", "w", p.formation);
    f.uses_in(whole, p.plies[1], "w");
    let piece = none(f, p.plies[1], "");
    let c = f.composites();
    let found: Vec<_> = c.faults.iter().map(|x| (x.table, x.why)).collect();
    let expected = faults
        .iter()
        .map(|&(t, occurrence)| (t, Fault::Missing { occurrence }));
    assert_eq!(found, expected.collect::<Vec<_>>());
    let tables: Vec<_> = c.tables.iter().map(|t| (t.entity, t.thickness)).collect();
    assert_eq!(tables, [(whole, Some(0.125))]);
    let of_piece = c.unread.iter().find(|u| u.entity == piece);
    assert!(matches!(
        of_piece.map(|u| &u.what),
        Some(UnreadKind::Malformed(_))
    ));
}

/// Many bodies of one shell, and a body that lists one shell many times, each have a plan of all
/// its faces: a shell used again is charged for them before the plan is made.
#[test]
fn the_faces_of_a_shared_shell_are_counted() {
    for one_body in [false, true] {
        let mut p = plate("PLY_LAMINATE", &FOUR[..1], 0.0);
        let f = &mut p.file;
        // The record before a sheet's shell is its face.
        let face = f.sheet([1.0, 1.0], 0.0) - 2;
        let faces = vec![format!("#{face}"); 1_500].join(",");
        let shell = f.add(format!("OPEN_SHELL('',({faces}))"));
        let models: Vec<String> = if one_body {
            let shells = vec![format!("#{shell}"); 1_500].join(",");
            let model = f.add(format!("SHELL_BASED_SURFACE_MODEL('',({shells}))"));
            vec![format!("#{model}")]
        } else {
            (0..1_500)
                .map(|_| {
                    let model = f.add(format!("SHELL_BASED_SURFACE_MODEL('',(#{shell}))"));
                    format!("#{model}")
                })
                .collect()
        };
        let rep = f.add(format!(
            "SHAPE_REPRESENTATION('',({}),#4)",
            models.join(",")
        ));
        f.aspect(p.plies[0], "outer edge", rep);
        let c = f.composites();
        let shape = &c.plies[0].shapes[1];
        let shells = shape.bodies.iter().flat_map(|b| &b.shells);
        let planned: usize = shells.map(|s| s.faces.len()).sum();
        assert!(planned <= 1_001_500, "{planned}");
        assert_eq!(planned == 0, one_body);
        assert!(!shape.whole);
        assert!(c.unread.iter().any(|u| u.what == UnreadKind::TooMany));
    }
}

/// A ply's shape given by its construction, by itself or as a tree, is read as any other body, and
/// one of no size is said to be none.
#[test]
fn a_ply_can_be_a_block() {
    for (height, tree, bodies) in [
        ("0.25", false, 1),
        ("0.", false, 0),
        ("0.25", true, 1),
        ("0.", true, 0),
    ] {
        let mut p = plate("PLY_LAMINATE", &FOUR[..1], 0.0);
        let f = &mut p.file;
        let o = f.point([1.0, 2.0, 3.0]);
        let at = f.add(format!("AXIS2_PLACEMENT_3D('',#{o},$,$)"));
        let mut block = f.add(format!("BLOCK('laid',#{at},100.,50.,{height})"));
        if tree {
            block = f.add(format!("CSG_SOLID('laid',#{block})"));
        }
        let rep = f.add(format!("SHAPE_REPRESENTATION('',(#{block}),#4)"));
        let (_, d) = f.product("solid", "ply");
        f.uses(p.sequences[0], d);
        f.aspect(d, "laid ply shape", rep);
        let c = f.composites();
        assert_eq!(c.unread.len(), 1 - bodies, "{:?}", c.unread);
        let of: Vec<_> = c.plies[1].shapes.iter().flat_map(|s| &s.bodies).collect();
        assert_eq!(of.len(), bodies);
        for b in of {
            assert_eq!((b.entity, &b.name[..]), (block, "laid"));
            let made = build(
                &f.exchange(),
                b,
                &mut PlainCx::new().cx(&Document::default()),
            );
            assert_eq!(made.unwrap().body.faces().count(), 6);
        }
    }
}
