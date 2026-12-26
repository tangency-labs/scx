// Written for solidcorex. Apache-2.0.
//! The construction geometry of a file (scx issue 427, step 2): a list of its own for each
//! part, with the numbers its bodies had. The files are written by hand from a few squares, so
//! every place and size is known; the NIST files are counted.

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
use scx_num::math::Affine;
use scx_num::vector3d::Point3;
use scx_p21::product::MAX_VISITS;
use scx_p21::units::{MissingUnits, UnitsFault};
use scx_p21::{Exchange, parse};
use scx_step::pmi::{FileItem, Item, on_bodies, read as read_pmi};
use scx_step::tessellated::NotPart;
use scx_step::write::{Body, WriteOptions, write_bodies};
use scx_step::{
    ConstructionItem, ConstructionKind, Import, ImportWarning, Imported, MAX_CONSTRUCTION,
    MAX_PLACED, ReadOptions, Unplaced, World, import, read,
};

fn run<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// A file with `records` in its DATA section: millimetres in context #14, inches in #19, no
/// units at all in #13, one part `p` (definition #7, shape #8) whose representation is #20.
fn file(records: &str) -> Exchange {
    let text = format!(
        "ISO-10303-21;
HEADER;
FILE_DESCRIPTION((''),'2;1');
FILE_NAME('part','2026-01-01T00:00:00',(''),(''),'','','');
FILE_SCHEMA(('AUTOMOTIVE_DESIGN {{ 1 0 10303 214 1 1 1 1 }}'));
ENDSEC;
DATA;
#1=APPLICATION_CONTEXT('automotive design');
#3=PRODUCT_CONTEXT('',#1,'mechanical');
#4=PRODUCT_DEFINITION_CONTEXT('part definition',#1,'design');
#5=PRODUCT('p','p','',(#3));
#6=PRODUCT_DEFINITION_FORMATION('','',#5);
#7=PRODUCT_DEFINITION('design','',#6,#4);
#8=PRODUCT_DEFINITION_SHAPE('','',#7);
#9=SHAPE_DEFINITION_REPRESENTATION(#8,#20);
#10=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));
#11=(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.));
#13=(GEOMETRIC_REPRESENTATION_CONTEXT(3)REPRESENTATION_CONTEXT('',''));
#14=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNIT_ASSIGNED_CONTEXT((#10,#11))\
REPRESENTATION_CONTEXT('',''));
#16=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#10);
#17=DIMENSIONAL_EXPONENTS(1.,0.,0.,0.,0.,0.,0.);
#18=(CONVERSION_BASED_UNIT('INCH',#16)LENGTH_UNIT()NAMED_UNIT(#17));
#19=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNIT_ASSIGNED_CONTEXT((#18,#11))\
REPRESENTATION_CONTEXT('',''));
{records}
ENDSEC;
END-ISO-10303-21;
"
    );
    parse(&text).unwrap().exchange
}

/// The surface model `#id` of one square of side 10 at height `z`, its records after `#id`: the
/// face is `#id+1`, the plane `#id+3`, its placement `#id+4`.
fn square(id: usize, z: f64) -> String {
    let n = |k: usize| id + k;
    let mut s = format!(
        "#{id}=SHELL_BASED_SURFACE_MODEL('s{id}',(#{}));
#{}=ADVANCED_FACE('',(#{}),#{},.T.);
#{}=OPEN_SHELL('',(#{}));
#{}=PLANE('',#{});
#{}=AXIS2_PLACEMENT_3D('',#{},#{},#{});
#{}=DIRECTION('',(0.,0.,1.));
#{}=DIRECTION('',(1.,0.,0.));
#{}=FACE_OUTER_BOUND('',#{},.T.);
",
        n(2),
        n(1),
        n(7),
        n(3),
        n(2),
        n(1),
        n(3),
        n(4),
        n(4),
        n(10),
        n(5),
        n(6),
        n(5),
        n(6),
        n(7),
        n(8),
    );
    let corners = [[0, 0], [10, 0], [10, 10], [0, 10]];
    let along = [[1, 0], [0, 1], [-1, 0], [0, -1]];
    for k in 0..4 {
        let ([x, y], [u, v]) = (corners[k], along[k]);
        // Point, vertex, direction, vector, line, edge, oriented edge.
        let (p, a) = (n(10 + 10 * k), n(10 + 10 * ((k + 1) % 4)));
        s += &format!(
            "#{p}=CARTESIAN_POINT('',({x}.,{y}.,{z:?}));
#{}=VERTEX_POINT('',#{p});
#{}=DIRECTION('',({u}.,{v}.,0.));
#{}=VECTOR('',#{},1.);
#{}=LINE('',#{p},#{});
#{}=EDGE_CURVE('',#{},#{},#{},.T.);
#{}=ORIENTED_EDGE('',*,*,#{},.T.);
",
            p + 1,
            p + 2,
            p + 3,
            p + 2,
            p + 4,
            p + 3,
            p + 5,
            p + 1,
            a + 1,
            p + 4,
            p + 6,
            p + 5,
        );
    }
    let edges: Vec<String> = (0..4).map(|k| format!("#{}", n(16 + 10 * k))).collect();
    s + &format!("#{}=EDGE_LOOP('',({}));\n", n(8), edges.join(","))
}

fn read_in(ex: &Exchange) -> Imported {
    read(ex, &ReadOptions::default()).unwrap()
}

fn imported(ex: &Exchange) -> Import {
    run(|cx| import(ex, &ReadOptions::default(), cx)).unwrap()
}

/// Each body's entity and number.
fn numbers(bodies: &[scx_step::ImportedBody]) -> Vec<(u64, usize)> {
    bodies.iter().map(|b| (b.entity, b.number)).collect()
}

fn entities(items: &[ConstructionItem]) -> Vec<u64> {
    items.iter().map(|i| i.entity).collect()
}

/// Whether a read says something is unused as construction geometry.
fn unused(got: &Imported) -> Vec<String> {
    got.report
        .warnings
        .iter()
        .filter(|w| matches!(w, ImportWarning::Unused { .. }))
        .map(ToString::to_string)
        .collect()
}

/// Where `world` takes `p`.
fn taken(world: &World, p: [f64; 3]) -> [f64; 3] {
    let p = world.placed().unwrap().apply(Point3::new(p[0], p[1], p[2]));
    [p.x, p.y, p.z]
}

/// The corners of the one face of `b`: its smallest and largest.
fn extent(b: &Brep) -> [[f64; 3]; 2] {
    let points: Vec<[f64; 3]> = b
        .vertices()
        .map(|v| v.point())
        .map(|p| [p.x, p.y, p.z])
        .collect();
    let of = |f: fn(f64, f64) -> f64, from: f64| {
        [0, 1, 2].map(|k| points.iter().fold(from, |m, p| f(m, p[k])))
    };
    [of(f64::min, f64::MAX), of(f64::max, f64::MIN)]
}

const SHAPE: &str = "SHAPE_REPRESENTATION";
const SKETCH: &str = "CONSTRUCTIVE_GEOMETRY_REPRESENTATION";
const TIE: &str = "CONSTRUCTIVE_GEOMETRY_REPRESENTATION_RELATIONSHIP";
const PLAIN: &str = "SHAPE_REPRESENTATION_RELATIONSHIP";

/// Two squares of the part and one of its construction geometry, before, between and after them
/// in the file: the part has two bodies, which keep the numbers they had, and the third is found
/// by its own. Where the third representation is a plain one, all three are bodies as they were.
#[test]
fn product_bodies_keep_their_numbers_wherever_a_construction_surface_stands() {
    let squares = square(100, 0.0) + &square(200, 1.0) + &square(300, 2.0);
    for (at, reps) in [[21, 22, 23], [22, 21, 23], [23, 21, 22]]
        .iter()
        .enumerate()
    {
        let [sketch, first, second] = reps;
        let text = |kind: &str, tie: &str| {
            format!(
                "{squares}
#20=SHAPE_REPRESENTATION('',(#104),#14);
#{first}=SHAPE_REPRESENTATION('',(#100),#14);
#{second}=SHAPE_REPRESENTATION('',(#200),#14);
#{sketch}={kind}('supplemental geometry',(#300),#14);
#31=SHAPE_REPRESENTATION_RELATIONSHIP('','',#20,#{first});
#32=SHAPE_REPRESENTATION_RELATIONSHIP('','',#20,#{second});
#33={tie}('','',#20,#{sketch});"
            )
        };
        let before = imported(&file(&text(SHAPE, PLAIN)));
        let all: Vec<u64> = before.built.iter().map(|b| b.entity).collect();
        let mut want = vec![100, 200];
        want.insert(at, 300);
        assert_eq!(all, want);
        assert_eq!(before.read.construction, []);
        for tie in [TIE, PLAIN] {
            let got = imported(&file(&text(SKETCH, tie)));
            let others: Vec<(u64, usize)> = want.iter().copied().zip(0..).collect();
            let of = |construction: bool| -> Vec<(u64, usize)> {
                let of = others.iter().filter(|(e, _)| (*e == 300) == construction);
                of.copied().collect()
            };
            assert_eq!(numbers(&got.read.bodies), of(false), "{at} {tie}");
            assert_eq!(numbers(&got.read.construction), of(true), "{at} {tie}");
            for (n, entity) in want.iter().enumerate() {
                assert_eq!(got.read.numbered(n).unwrap().entity, *entity);
            }
            assert_eq!(got.read.numbered(3), None);
            assert_eq!((got.built.len(), got.construction.len()), (2, 1));
            let built: Vec<u64> = got.all_built().iter().map(|b| b.entity).collect();
            assert_eq!(built, want);
            let [item] = &got.read.products.construction[..] else {
                panic!("{:?}", got.read.products.construction)
            };
            assert_eq!((item.entity, &item.numbers[..]), (300, &[at][..]));
            assert!(matches!(item.kind, ConstructionKind::Body(_)));
            assert_eq!((item.part, item.representation), (Some(0), *sketch as u64));
            assert_eq!(unused(&got.read), Vec::<String>::new());
            // The placed ones: a plain relationship made the third a body of the part, the
            // relationship of construction geometry never did.
            let products = &got.read.products;
            let placed = |of: &[scx_step::PlacedBody]| -> Vec<(u64, usize)> {
                of.iter().map(|p| (p.body, p.number)).collect()
            };
            let was = placed(&before.read.products.placed);
            if tie == PLAIN {
                let mut both = placed(&products.placed);
                both.extend(placed(&products.placed_construction));
                both.sort_by_key(|p| p.1);
                assert_eq!(both, was);
                assert_eq!(products.placed_construction.len(), 1);
            } else {
                assert_eq!(placed(&products.placed), [(100, 0), (200, 1)]);
                assert_eq!(products.placed_construction, []);
            }
        }
    }
}

/// What the part's own representation lists too stays a body, with the number and the place it
/// had and in the units of the part's own representation, whichever of the two stands first. It
/// is an item of the construction geometry as well.
#[test]
fn what_the_product_lists_too_stays_a_body() {
    for (own, sketch) in [(20, 21), (21, 20)] {
        for (tie, context) in [(TIE, 14), (PLAIN, 14), (TIE, 19), (PLAIN, 19)] {
            let ex = file(
                &(square(100, 0.0)
                    + &square(200, 1.0)
                    + &format!(
                        "#30=SHAPE_DEFINITION_REPRESENTATION(#8,#{own});
#{own}=SHAPE_REPRESENTATION('',(#100,#200),#14);
#{sketch}={SKETCH}('',(#200),#{context});
#33={tie}('','',#{own},#{sketch});"
                    )),
            );
            // #9 names #20 as the part's shape, so where that is the sketch it is the part's own.
            let ex = if own == 21 { without(&ex, 9) } else { ex };
            let got = imported(&ex);
            let numbered = if own == 20 {
                vec![(100, 0), (200, 1)]
            } else {
                vec![(200, 0), (100, 1)]
            };
            assert_eq!(numbers(&got.read.bodies), numbered, "{own} {tie} {context}");
            assert_eq!(got.read.construction, []);
            for b in &got.read.bodies {
                assert_eq!(b.representation, Some(own));
            }
            for b in &got.built {
                assert_eq!(extent(&b.body)[1][0], 10.0);
            }
            assert_eq!(got.read.products.placed.len(), 2);
            for p in &got.read.products.placed {
                assert_eq!(p.representation, own);
                assert_eq!(taken(&p.world, [1.0; 3]), [1.0; 3]);
            }
            let [item] = &got.read.products.construction[..] else {
                panic!()
            };
            assert_eq!((item.entity, item.read_in), (200, own));
            assert_eq!(item.representation, sketch);
            assert_eq!(
                item.numbers[..],
                [numbered.iter().find(|n| n.0 == 200).unwrap().1]
            );
            // The sketch in inches has the same numbers 25.4 times as large.
            let scale = if context == 19 { 25.4 } else { 1.0 };
            assert_eq!(taken(&item.placement, [1.0; 3]), [scale; 3]);
        }
    }
}

/// `ex` without the instance `id`.
fn without(ex: &Exchange, id: u64) -> Exchange {
    let text = scx_p21::write(ex).unwrap();
    let start = format!("#{id}=");
    let lines: Vec<&str> = text.lines().filter(|l| !l.starts_with(&start)).collect();
    parse(&lines.join("\n")).unwrap().exchange
}

/// A part used twice: `p` holds two of `q`, one moved by (100, 0, 0), one turned a quarter about
/// z and lifted by 50. The construction geometry of `q` is in each where `q` is, itself moved by
/// a mapped item (0, 0, 5) or by its relationship (0, 7, 0).
#[test]
fn construction_geometry_is_placed_with_its_part() {
    let ex = file(
        &(square(100, 0.0)
            + &square(200, 1.0)
            + "#20=SHAPE_REPRESENTATION('',(#24,#25,#26),#14);
#21=CARTESIAN_POINT('',(0.,0.,0.));
#22=DIRECTION('',(0.,0.,1.));
#23=DIRECTION('',(1.,0.,0.));
#24=AXIS2_PLACEMENT_3D('',#21,#22,#23);
#25=AXIS2_PLACEMENT_3D('',#27,#22,#23);
#26=AXIS2_PLACEMENT_3D('',#28,#22,#29);
#27=CARTESIAN_POINT('',(100.,0.,0.));
#28=CARTESIAN_POINT('',(0.,0.,50.));
#29=DIRECTION('',(0.,1.,0.));
#40=PRODUCT('q','q','',(#3));
#41=PRODUCT_DEFINITION_FORMATION('','',#40);
#42=PRODUCT_DEFINITION('design','',#41,#4);
#43=PRODUCT_DEFINITION_SHAPE('','',#42);
#44=SHAPE_DEFINITION_REPRESENTATION(#43,#45);
#45=SHAPE_REPRESENTATION('',(#24,#71,#100),#14);
#50=NEXT_ASSEMBLY_USAGE_OCCURRENCE('1','','',#7,#42,$);
#51=PRODUCT_DEFINITION_SHAPE('','',#50);
#52=ITEM_DEFINED_TRANSFORMATION('','',#24,#25);
#53=(REPRESENTATION_RELATIONSHIP('','',#45,#20)\
REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION(#52)SHAPE_REPRESENTATION_RELATIONSHIP());
#54=CONTEXT_DEPENDENT_SHAPE_REPRESENTATION(#53,#51);
#55=NEXT_ASSEMBLY_USAGE_OCCURRENCE('2','','',#7,#42,$);
#56=PRODUCT_DEFINITION_SHAPE('','',#55);
#57=ITEM_DEFINED_TRANSFORMATION('','',#24,#26);
#58=(REPRESENTATION_RELATIONSHIP('','',#45,#20)\
REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION(#57)SHAPE_REPRESENTATION_RELATIONSHIP());
#59=CONTEXT_DEPENDENT_SHAPE_REPRESENTATION(#58,#56);
#60=CONSTRUCTIVE_GEOMETRY_REPRESENTATION('',(#203,#61),#14);
#61=MAPPED_ITEM('',#62,#63);
#62=REPRESENTATION_MAP(#24,#64);
#63=AXIS2_PLACEMENT_3D('',#65,#22,#23);
#64=SHAPE_REPRESENTATION('',(#200),#14);
#65=CARTESIAN_POINT('',(0.,0.,5.));
#66=CONSTRUCTIVE_GEOMETRY_REPRESENTATION_RELATIONSHIP('','',#45,#60);
#70=CONSTRUCTIVE_GEOMETRY_REPRESENTATION('',(#103),#14);
#71=AXIS2_PLACEMENT_3D('',#72,#22,#23);
#72=CARTESIAN_POINT('',(0.,7.,0.));
#73=ITEM_DEFINED_TRANSFORMATION('','',#71,#24);
#74=(REPRESENTATION_RELATIONSHIP('','',#45,#70)\
REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION(#73)SHAPE_REPRESENTATION_RELATIONSHIP());"),
    );
    let got = read_in(&ex);
    assert_eq!(numbers(&got.bodies), [(100, 0)]);
    assert_eq!(numbers(&got.construction), [(200, 1)]);
    let products = &got.products;
    // Once for the part, however often it is used.
    assert_eq!(entities(&products.construction), [203, 200, 103]);
    assert!(products.construction.iter().all(|i| i.part == Some(1)));
    assert_eq!(products.construction[1].mapped_by, [61]);
    let at = |instance: usize| -> Vec<[f64; 3]> {
        let of = products.construction_of(instance);
        of.map(|(_, world)| taken(&world, [1.0, 0.0, 0.0]))
            .collect()
    };
    assert_eq!(products.instances.len(), 3);
    assert_eq!(at(0), Vec::<[f64; 3]>::new());
    assert_eq!(
        at(1),
        [[101.0, 0.0, 0.0], [101.0, 0.0, 5.0], [101.0, 7.0, 0.0]]
    );
    // Turned, x is y and y is -x.
    assert_eq!(
        at(2),
        [[0.0, 1.0, 50.0], [0.0, 1.0, 55.0], [-7.0, 1.0, 50.0]]
    );
    assert_eq!(unused(&got), Vec::<String>::new());
}

/// PMI on a construction plane names an item of the list; PMI on the face of a construction
/// surface is carried onto that surface where the caller gives it, and is left out with the
/// face's id where not.
#[test]
fn pmi_finds_the_construction_geometry_it_points_at() {
    let datum = |k: usize, letter: &str, item: usize| {
        format!(
            "#{k}=DATUM_FEATURE('',$,#8,.T.);
#{}=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#{k},#21,#{item});
#{}=DATUM('',$,#8,.F.,'{letter}');
#{}=SHAPE_ASPECT_RELATIONSHIP('',$,#{k},#{});",
            k + 1,
            k + 2,
            k + 3,
            k + 2
        )
    };
    let ex = file(&format!(
        "{}{}#20=SHAPE_REPRESENTATION('',(#200),#14);
#21=CONSTRUCTIVE_GEOMETRY_REPRESENTATION('',(#100,#30),#14);
#22=CONSTRUCTIVE_GEOMETRY_REPRESENTATION_RELATIONSHIP('','',#20,#21);
#30=PLANE('middle',#104);
{}\n{}",
        square(100, 0.0),
        square(200, 3.0),
        datum(40, "A", 30),
        datum(50, "B", 101)
    ));
    let pmi = read_pmi(&ex);
    assert_eq!(pmi.skipped, vec![]);
    let datums = &pmi.parts[0].pmi.datums;
    assert_eq!(datums[0].items, [FileItem::Geometry(30)]);
    assert_eq!(datums[1].items, [FileItem::Face(101)]);
    let got = imported(&ex);
    let items = &got.read.products.construction;
    let plane = items.iter().find(|i| i.entity == 30).unwrap();
    assert_eq!(plane.name, "middle");
    assert_eq!(plane.kind, ConstructionKind::Surface);

    let first = |on: scx_step::pmi::OnBodies| on.parts.into_iter().next().unwrap();
    let part = first(on_bodies(&pmi, got.all_built()));
    let named: Vec<FileItem> = part.left.iter().map(|l| l.1.clone()).collect();
    assert_eq!(named, [FileItem::Geometry(30)]);
    let [b] = &part.pmi.datums[..] else {
        panic!("{part:?}")
    };
    // The construction surface has its old place among all that were built.
    assert_eq!((b.letters.as_str(), b.items[0].body), ("B", 1));
    let face = got.construction[0].body.faces().next().unwrap().id();
    assert_eq!(b.items[0].item, Item::Face(face));
    let part = first(on_bodies(&pmi, &got.built));
    let named: Vec<FileItem> = part.left.iter().map(|l| l.1.clone()).collect();
    assert_eq!(named, [FileItem::Geometry(30), FileItem::Face(101)]);
}

/// Construction geometry in a context of its own is read in that context's units: a surface of 10
/// by 10 in is 254 by 254 mm. An item two representations list in two units is read in the
/// first's, and its placement in the other part has the ratio.
#[test]
fn construction_geometry_has_the_units_of_its_representation() {
    let ex = file(
        &(square(100, 0.0)
            + &square(200, 1.0)
            + "#20=SHAPE_REPRESENTATION('',(#100),#14);
#21=CONSTRUCTIVE_GEOMETRY_REPRESENTATION('',(#200,#203),#19);
#22=CONSTRUCTIVE_GEOMETRY_REPRESENTATION_RELATIONSHIP('','',#20,#21);
#40=PRODUCT('q','q','',(#3));
#41=PRODUCT_DEFINITION_FORMATION('','',#40);
#42=PRODUCT_DEFINITION('design','',#41,#4);
#43=PRODUCT_DEFINITION_SHAPE('','',#42);
#44=SHAPE_DEFINITION_REPRESENTATION(#43,#45);
#45=SHAPE_REPRESENTATION('',(#104),#14);
#46=CONSTRUCTIVE_GEOMETRY_REPRESENTATION('',(#203),#14);
#47=CONSTRUCTIVE_GEOMETRY_REPRESENTATION_RELATIONSHIP('','',#45,#46);"),
    );
    let got = imported(&ex);
    assert_eq!(numbers(&got.read.construction), [(200, 1)]);
    let [_, max] = extent(&got.construction[0].body);
    for (got, want) in max.iter().zip([254.0, 254.0, 25.4]) {
        assert!((got - want).abs() < 1e-9, "{max:?}");
    }
    assert_eq!(extent(&got.built[0].body)[1], [10.0, 10.0, 0.0]);
    let items = &got.read.products.construction;
    let of: Vec<_> = items
        .iter()
        .map(|i| (i.entity, i.part, i.representation, i.read_in))
        .collect();
    assert_eq!(
        of,
        [
            (200, Some(0), 21, 21),
            (203, Some(0), 21, 21),
            (203, Some(1), 46, 21)
        ]
    );
    assert_eq!(taken(&items[1].placement, [1.0; 3]), [1.0; 3]);
    let there = taken(&items[2].placement, [25.4; 3]);
    assert!(there.iter().all(|x| (x - 1.0).abs() < 1e-12), "{there:?}");
}

/// A sketch whose context names no units does not refuse the part beside it: a surface in it is
/// skipped with that cause, a plane is listed. A part's own representation still needs them.
#[test]
fn a_sketch_without_units_does_not_refuse_the_part() {
    let text = |own: usize, sketch: usize| {
        square(100, 0.0)
            + &square(200, 1.0)
            + &format!(
                "#20=SHAPE_REPRESENTATION('',(#100),#{own});
#21=CONSTRUCTIVE_GEOMETRY_REPRESENTATION('',(#200,#203),#{sketch});
#22=CONSTRUCTIVE_GEOMETRY_REPRESENTATION_RELATIONSHIP('','',#20,#21);"
            )
    };
    let got = read_in(&file(&text(14, 13)));
    assert_eq!(numbers(&got.bodies), [(100, 0)]);
    assert_eq!(got.construction, []);
    let skipped: Vec<u64> = got.skipped.iter().map(|s| s.entity).collect();
    assert_eq!(skipped, [200]);
    assert_eq!(entities(&got.products.construction), [200, 203]);
    assert_eq!(got.products.construction[0].numbers.len(), 0);
    assert!(read(&file(&text(13, 14)), &ReadOptions::default()).is_err());
}

/// A surface the part's own representation and a sketch both list is read in the sketch's units
/// where the part's own do not read, whichever stands first; without the sketch the part's own
/// are needed.
#[test]
fn a_part_without_units_is_read_in_a_sketch_that_lists_its_body() {
    for (own, sketch) in [(20, 21), (21, 20)] {
        let ex = file(&format!(
            "{}#30=SHAPE_DEFINITION_REPRESENTATION(#8,#{own});
#{own}={SHAPE}('',(#100),#13);
#{sketch}={SKETCH}('',(#100),#19);
#33={TIE}('','',#{own},#{sketch});",
            square(100, 0.0)
        ));
        let ex = if own == 21 { without(&ex, 9) } else { ex };
        let got = imported(&ex);
        assert_eq!(numbers(&got.read.bodies), [(100, 0)]);
        assert_eq!(got.read.bodies[0].representation, Some(sketch));
        assert_eq!(extent(&got.built[0].body)[1][0], 254.0);
        assert_eq!(got.read.construction, []);
    }
}

/// A part whose own representation names no length unit is placed in the one unit its sketches
/// name, as the body is read in it; where they name two, the size is not known and the place is
/// not either. How the sketch is tied, and whether it lists the body, makes no difference.
#[test]
fn a_part_without_units_is_placed_in_the_one_unit_its_sketches_name() {
    let complex = |a: usize, b: usize| {
        format!(
            "(CONSTRUCTIVE_GEOMETRY_REPRESENTATION_RELATIONSHIP()\
REPRESENTATION_RELATIONSHIP('','',#{a},#{b})SHAPE_REPRESENTATION_RELATIONSHIP())"
        )
    };
    let simple = |a: usize, b: usize| format!("{TIE}('','',#{a},#{b})");
    let plain = |a: usize, b: usize| format!("{PLAIN}('','',#{a},#{b})");
    let at = |first: String, second: String, other: &str, other_unit: usize| {
        let got = imported(&file(&format!(
            "{}#20={SHAPE}('',(#100),#13);
#21={SKETCH}('',(#100),#19);
#22={SKETCH}('',({other}),#{other_unit});
#33={first};
#34={second};",
            square(100, 0.0)
        )));
        assert_eq!(numbers(&got.read.bodies), [(100, 0)]);
        assert_eq!(extent(&got.built[0].body)[1][0], 254.0);
        let placed = &got.read.products.placed;
        assert_eq!(placed.len(), 1);
        assert_eq!((placed[0].body, placed[0].representation), (100, 20));
        let said = got.read.report.warnings.iter().find_map(|w| match w {
            ImportWarning::LengthUnitsDiffer { .. } => Some(w.to_string()),
            _ => None,
        });
        (placed[0].world, said)
    };
    let here = (World::Placed(Affine::IDENTITY), None);
    // As in the made files 02571 (tied as the same shape) and 02847 (a complex tie).
    assert_eq!(at(plain(20, 21), plain(20, 22), "", 13), here);
    assert_eq!(at(complex(20, 21), complex(20, 22), "#100", 19), here);
    assert_eq!(at(simple(20, 21), simple(20, 22), "#103", 19), here);
    // As in 00510: inches in one sketch, millimetres in the other.
    let unknown = World::Unplaced(Unplaced::Units {
        representation: 20,
        fault: UnitsFault::Missing(MissingUnits {
            length: true,
            angle: true,
        }),
    });
    // The one that is nearest is named first.
    let says = |(world, said): (World, Option<String>)| {
        assert_eq!(world, unknown);
        let said = said.unwrap();
        for part in ["#20 ", "#21 has 25.4 mm", "#22 has 1 mm", "#100"] {
            assert!(said.contains(part), "{said}");
        }
    };
    says(at(plain(20, 21), plain(20, 22), "#100", 14));
    says(at(complex(20, 21), complex(20, 22), "#100", 14));
    says(at(simple(20, 21), simple(20, 22), "#103", 14));
}

/// The units of a part are looked for along the whole chain of its sketches, as these are listed:
/// one that names another unit is found behind the first, whichever way the relationships are
/// written and also where they come round again. A shape of another part behind a sketch says
/// nothing of this one.
#[test]
fn the_units_of_a_sketch_behind_a_sketch_count() {
    let at = |ties: &[(usize, usize)], last: usize| {
        let ties = ties.iter().enumerate();
        let ties: String = ties
            .map(|(k, (a, b))| format!("#{}={TIE}('','',#{a},#{b});\n", 31 + k))
            .collect();
        let got = imported(&file(&format!(
            "{}#20={SHAPE}('',(#100),#13);
#21={SKETCH}('',(#100),#19);
#22={SKETCH}('',(#100),#{last});
#23={SKETCH}('',(),#13);
#24={SHAPE}('',(#200),#14);
#90=PRODUCT_DEFINITION('other','',#6,#4);
#91=PRODUCT_DEFINITION_SHAPE('','',#90);
#92=SHAPE_DEFINITION_REPRESENTATION(#91,#24);
{ties}",
            square(100, 0.0) + &square(200, 1.0)
        )));
        let placed = got.read.products.placed.iter().find(|p| p.body == 100);
        let warnings = got.read.report.warnings.iter();
        let differ = warnings.filter_map(|w| match w {
            ImportWarning::LengthUnitsDiffer {
                representation,
                bodies,
                named,
            } => Some((*representation, bodies.clone(), named.map(|n| n.1))),
            _ => None,
        });
        (placed.unwrap().world, differ.collect::<Vec<_>>())
    };
    let unknown = World::Unplaced(Unplaced::Units {
        representation: 20,
        fault: UnitsFault::Missing(MissingUnits {
            length: true,
            angle: true,
        }),
    });
    let two: [&[(usize, usize)]; 6] = [
        &[(20, 21), (20, 22)],
        &[(20, 21), (21, 22)],
        &[(20, 21), (22, 21)],
        &[(20, 21), (21, 23), (23, 22)],
        &[(20, 21), (21, 22), (22, 23), (23, 21)],
        &[(20, 23), (23, 21), (21, 22), (22, 23)],
    ];
    for ties in two {
        let (world, differ) = at(ties, 14);
        assert_eq!(world, unknown, "{ties:?}");
        let [(20, bodies, mut named)] = <[_; 1]>::try_from(differ).unwrap() else {
            panic!("{ties:?}")
        };
        named.sort_by(f64::total_cmp);
        assert_eq!((&bodies[..], named), (&[100][..], [1.0, 25.4]), "{ties:?}");
    }
    let here = (World::Placed(Affine::IDENTITY), vec![]);
    // One unit all along, in a loop too; and the millimetres of the other part's shape #24.
    assert_eq!(at(two[1], 19), here);
    assert_eq!(at(two[4], 19), here);
    assert_eq!(at(&[(20, 21), (24, 21)], 14), here);
}

/// `#a` and the sketch `#b` tied by a complex instance, which was read as a plain relationship.
fn complex_tie(id: usize, a: usize, b: usize) -> String {
    format!(
        "#{id}=(CONSTRUCTIVE_GEOMETRY_REPRESENTATION_RELATIONSHIP()\
REPRESENTATION_RELATIONSHIP('','',#{a},#{b})SHAPE_REPRESENTATION_RELATIONSHIP());\n"
    )
}

/// A mesh of a sketch keeps its place among the meshes and says what places it; one the part's
/// own shape lists too is the part's, whichever of the two is met first.
#[test]
fn a_mesh_only_a_sketch_places_says_so() {
    let at = |own: &str, sketch: usize| {
        let got = imported(&file(&format!(
            "{}{}#20={SHAPE}('',({own}),#14);
#{sketch}={SKETCH}('',(#40),#14);
#40=COMPLEX_TRIANGULATED_SURFACE_SET('',#41,3,(),(),((1,2,3)),());
#41=COORDINATES_LIST('',3,((0.,0.,0.),(1.,0.,0.),(0.,1.,0.)));",
            square(100, 0.0),
            complex_tie(31, 20, sketch),
        )));
        assert_eq!(got.meshes.len(), 1);
        // The flat lists say it too.
        let of = (!own.contains("#40")).then_some(NotPart::Construction);
        assert_eq!((got.meshes[0].of, got.read.meshes[0].of), (of, of));
        let tree = &got.read.products;
        let kinds = tree.construction.iter().map(|i| (i.entity, i.kind));
        let kinds: Vec<_> = kinds.collect();
        assert_eq!(kinds, [(40, ConstructionKind::Tessellated)]);
        let meshes = tree.meshes.iter();
        let placed = meshes.map(|m| (m.mesh, m.representation, m.construction));
        placed.collect::<Vec<_>>()
    };
    for sketch in [15, 21] {
        assert_eq!(at("#100", sketch), [(40, sketch as u64, true)]);
        assert_eq!(at("#100,#40", sketch), [(40, 20, false)]);
    }
}

/// A face the part lists is the part's, also where a shell of a sketch has it: the shell stands
/// beside it as construction geometry. The other way round the part's shell stands for the face.
/// The same of a shape that a mapped item places, whichever is met first.
#[test]
fn a_shell_of_a_sketch_does_not_stand_for_a_face_of_the_part() {
    let shapes = |own: &str, listed: &str, shape: usize, sketch: usize| {
        format!(
            "{}{}#{shape}={SHAPE}('',(#100,{own}),#14);
#{sketch}={SKETCH}('',({listed}),#14);
#40=TRIANGULATED_FACE('',#41,3,(),$,(),((1,2,3)));
#41=COORDINATES_LIST('',3,((0.,0.,0.),(1.,0.,0.),(0.,1.,0.)));
#42=TESSELLATED_SHELL('',(#40),$);",
            square(100, 0.0),
            complex_tie(31, shape, sketch),
        )
    };
    let placed = |records: &str| {
        let got = imported(&file(records));
        let meshes = got.read.products.meshes.iter();
        let mut placed: Vec<_> = meshes
            .map(|m| (m.mesh, m.representation, m.construction))
            .collect();
        placed.sort_unstable();
        placed
    };
    for sketch in [15, 21] {
        let by = sketch as u64;
        let face = placed(&shapes("#40", "#42", 20, sketch));
        assert_eq!(face, [(40, 20, false), (42, by, true)]);
        let shell = placed(&shapes("#42", "#40", 20, sketch));
        assert_eq!(shell, [(42, 20, false)]);
        let both = placed(&shapes("#40", "#40,#42", 20, sketch));
        assert_eq!(both, [(40, 20, false), (42, by, true)]);
    }
    // The part maps the shape #25 twice.
    let maps = "#20=SHAPE_REPRESENTATION('',(#51,#52),#14);
#51=MAPPED_ITEM('',#53,#54);
#52=MAPPED_ITEM('',#53,#104);
#53=REPRESENTATION_MAP(#104,#25);
#54=AXIS2_PLACEMENT_3D('',#55,$,$);
#55=CARTESIAN_POINT('',(0.,0.,7.));\n";
    for sketch in [15, 26] {
        let by = sketch as u64;
        let face = placed(&(maps.to_owned() + &shapes("#40", "#42", 25, sketch)));
        let [one, other] = [(40, 25, false), (42, by, true)];
        assert_eq!(face, [one, one, other, other]);
        let shell = placed(&(maps.to_owned() + &shapes("#42", "#40", 25, sketch)));
        assert_eq!(shell, [(42, 25, false); 2]);
    }
}

/// A face left out for a shell is within two comparisons of a shell that is placed, also where
/// the listing it was left out for is a sketch's: the part's own shell is placed first, so none
/// that is placed gives way to it. How the sketches are numbered makes no difference.
#[test]
fn a_face_of_a_sketch_is_near_a_shell_that_is_placed() {
    let unit = |context: usize, mm: &str| {
        let [measure, of] = [context + 1, context + 2];
        format!(
            "#{context}=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNIT_ASSIGNED_CONTEXT((#{of},#11))\
REPRESENTATION_CONTEXT('',''));
#{measure}=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE({mm}),#10);
#{of}=(CONVERSION_BASED_UNIT('U',#{measure})LENGTH_UNIT()NAMED_UNIT(#17));\n"
        )
    };
    let at = |near: usize, listed: &str| {
        let got = imported(&file(&format!(
            "{}{}{}{}{}{}{}#12={SKETCH}('',(#42),#70);
#{near}={SKETCH}('',({listed}),#73);
#20={SHAPE}('',(#100,#42),#76);
#22={SKETCH}('',(#40),#14);
#40=TRIANGULATED_FACE('',#41,3,(),$,(),((1,2,3)));
#41=COORDINATES_LIST('',3,((0.,0.,0.),(1.,0.,0.),(0.,1.,0.)));
#42=TESSELLATED_SHELL('',(#40),$);",
            square(100, 0.0),
            unit(70, "1.0000000000018"),
            unit(73, "1.0000000000009"),
            unit(76, "1.0000000000027"),
            complex_tie(31, 20, 12),
            complex_tie(32, 20, near),
            complex_tie(33, 20, 22),
        )));
        let meshes = got.read.products.meshes.iter();
        let placed = meshes.map(|m| (m.mesh, m.representation, m.construction));
        placed.collect::<Vec<_>>()
    };
    for near in [15, 25] {
        let shells = [(42, 20, false), (42, near as u64, true)];
        assert_eq!(at(near, "#42"), shells);
        // Without the shell at #22's unit the face stands for itself.
        assert_eq!(at(near, ""), [(42, 20, false), (40, 22, true)]);
    }
}

/// A mesh that very many sketches list, each in a unit of its own, is compared with each of those
/// placed: the walk ends at its bound among them too, and says so once. Here the second part comes
/// near the bound. Its own mesh is placed, and of its sketches' those before the bound.
#[test]
fn the_sketches_that_list_one_mesh_are_looked_at_up_to_the_bound() {
    const MANY: usize = 3_500;
    let mut text = square(100, 0.0)
        + &format!(
            "#20={SHAPE}('',(#100,#40),#14);
#21={SHAPE}('',(#40),#14);
#40=TRIANGULATED_FACE('',#41,3,(),$,(),((1,2,3)));
#41=COORDINATES_LIST('',3,((0.,0.,0.),(1.,0.,0.),(0.,1.,0.)));
#70=PRODUCT('q','q','',(#3));
#71=PRODUCT_DEFINITION_FORMATION('','',#70);
#72=PRODUCT_DEFINITION('design','',#71,#4);
#73=PRODUCT_DEFINITION_SHAPE('','',#72);
#74=SHAPE_DEFINITION_REPRESENTATION(#73,#21);\n"
        );
    for k in 0..MANY {
        let id = 1_000 + 10 * k;
        let [measure, unit, context, one, other] = [id, id + 1, id + 2, id + 3, id + 4];
        text += &format!(
            "#{measure}=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.{:06}),#10);
#{unit}=(CONVERSION_BASED_UNIT('U',#{measure})LENGTH_UNIT()NAMED_UNIT(#17));
#{context}=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNIT_ASSIGNED_CONTEXT((#{unit},#11))\
REPRESENTATION_CONTEXT('',''));
#{one}={SKETCH}('',(#40),#{context});
#{other}={SKETCH}('',(#40),#{context});\n",
            k + 1
        );
        text += &complex_tie(id + 5, 20, one);
        text += &complex_tie(id + 6, 21, other);
    }
    let got = read_in(&file(&text));
    // The items listed, and a look at each mesh placed before for each sketch of the first part.
    let mut looked_at = 2 * MANY + 3 + MANY * (MANY + 1) / 2;
    let mut placed = 1;
    while looked_at <= 100 * MAX_VISITS {
        looked_at += placed;
        placed += 1;
    }
    assert!((2..MANY).contains(&placed));
    let of = |instance: usize| {
        let meshes = got.products.meshes.iter();
        let meshes = meshes.filter(move |m| m.instance == instance);
        meshes.map(|m| m.construction).collect::<Vec<_>>()
    };
    let [first, second] = [of(0), of(1)];
    assert_eq!([first.len(), second.len()], [MANY + 1, placed]);
    for part in [first, second] {
        assert!(!part[0] && part[1..].iter().all(|by_sketch| *by_sketch));
    }
    let warnings = got.report.warnings.iter();
    let left = warnings.filter(|w| matches!(w, ImportWarning::AssemblyLeftOut(_)));
    assert_eq!(left.count(), 1);
}

/// A shell that does not read has the file read once more, for the faces it stood for: the bodies
/// of the part and of its sketch are the same as where it reads, with the same numbers.
#[test]
fn a_shell_that_does_not_read_moves_no_body() {
    let of = |sketch: usize, corner: usize| {
        let got = imported(&file(&format!(
            "{}{}{}#20={SHAPE}('',(#100,#42,#40),#14);
#{sketch}={SKETCH}('',(#200),#14);
#40=TRIANGULATED_FACE('',#41,3,(),$,(),((1,2,3)));
#41=COORDINATES_LIST('',3,((0.,0.,0.),(1.,0.,0.),(0.,1.,0.)));
#42=TESSELLATED_SHELL('',(#40,#43),$);
#43=TRIANGULATED_FACE('',#41,3,(),$,(),((1,2,{corner})));",
            square(100, 0.0),
            square(200, 5.0),
            complex_tie(31, 20, sketch),
        )));
        let numbered = |n: usize| got.read.numbered(n).map(|b| b.entity);
        let built = |of: &[scx_step::Built]| {
            let each = of.iter().map(|b| (b.entity, b.number));
            each.collect::<Vec<_>>()
        };
        let bodies = (
            [0, 1, 2].map(numbered),
            [built(&got.built), built(&got.construction)],
            [numbers(&got.read.bodies), numbers(&got.read.construction)],
        );
        let meshes = got.meshes.iter().map(|m| (m.entity, m.mesh.is_ok()));
        (bodies, meshes.collect::<Vec<_>>())
    };
    for sketch in [15, 21] {
        let ((bodies, whole), (same, without)) = (of(sketch, 3), of(sketch, 9));
        assert_eq!(whole, [(42, true)]);
        assert_eq!(without, [(40, true), (42, false)]);
        assert_eq!(bodies.1.each_ref().map(Vec::len), [1, 1]);
        assert_eq!(bodies, same);
    }
}

/// The bodies of a sketch are no bodies of an alternative shape either. All have the places of the
/// one list they once stood in, by representation, and no two are one. A main shape that has a
/// sketch's surface alone has no body: the first alternative that has one is the main shape.
#[test]
fn a_sketch_beside_an_alternative_shape_is_no_body_of_it() {
    let at = |main: &str| {
        let got = imported(&file(&format!(
            "{}{}{}{}#20={SHAPE}('',({main}),#14);
#22={SHAPE}('coarse',(#200),#14);
#23={SKETCH}('',(#400),#14);
#24={SKETCH}('',(#300),#14);
#81=SHAPE_DEFINITION_REPRESENTATION(#8,#22);
#82=NAME_ATTRIBUTE('alternative shape representation',#81);
{}{}",
            square(100, 0.0),
            square(200, 1.0),
            square(300, 2.0),
            square(400, 3.0),
            complex_tie(31, 20, 23),
            complex_tie(32, 22, 24),
        )));
        let tree = got.read.products;
        [tree.placed, tree.alternatives, tree.placed_construction]
            .map(|list| list.iter().map(|p| (p.body, p.number)).collect::<Vec<_>>())
    };
    let all = [vec![(100, 0)], vec![(200, 1)], vec![(400, 2), (300, 3)]];
    assert_eq!(at("#100"), all);
    let promoted = [vec![(200, 0)], vec![], vec![(400, 1), (300, 2)]];
    assert_eq!(at(""), promoted);
}

/// Two parts tied to one sketch are not one shape by it: the placement of one in the other is
/// read as without the sketch, though its two items stand in representations of their own.
#[test]
fn a_sketch_two_parts_share_does_not_join_them() {
    let text = |ties: &str| {
        format!(
            "{}#20={SHAPE}('',(),#14);
#21={SHAPE}('',(#50),#14);
#31={PLAIN}('','',#20,#21);
#40={SHAPE}('',(),#14);
#41={SHAPE}('',(#100,#60),#14);
#42={PLAIN}('','',#40,#41);
#22={SKETCH}('',(#103),#14);
{ties}
#50=AXIS2_PLACEMENT_3D('',#51,$,$);
#51=CARTESIAN_POINT('',(100.,0.,0.));
#60=AXIS2_PLACEMENT_3D('',#61,$,$);
#61=CARTESIAN_POINT('',(1.,0.,0.));
#70=PRODUCT('q','q','',(#3));
#71=PRODUCT_DEFINITION_FORMATION('','',#70);
#72=PRODUCT_DEFINITION('design','',#71,#4);
#73=PRODUCT_DEFINITION_SHAPE('','',#72);
#74=SHAPE_DEFINITION_REPRESENTATION(#73,#40);
#80=NEXT_ASSEMBLY_USAGE_OCCURRENCE('u','','',#7,#72,$);
#81=PRODUCT_DEFINITION_SHAPE('','',#80);
#82=ITEM_DEFINED_TRANSFORMATION('','',#60,#50);
#83=(REPRESENTATION_RELATIONSHIP('','',#40,#20)\
REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION(#82)SHAPE_REPRESENTATION_RELATIONSHIP());
#84=CONTEXT_DEPENDENT_SHAPE_REPRESENTATION(#83,#81);",
            square(100, 0.0)
        )
    };
    let tied = format!("#90={TIE}('','',#20,#22);\n#91={TIE}('','',#40,#22);");
    for ties in ["", &tied] {
        let got = read_in(&file(&text(ties)));
        let placed = &got.products.placed;
        assert_eq!(placed.len(), 1, "{:?}", got.report.warnings);
        assert_eq!(taken(&placed[0].world, [1.0, 0.0, 0.0]), [100.0, 0.0, 0.0]);
    }
}

/// The surfaces of construction geometry are said, as they are bodies of no part, whether or not
/// the part has others. What is written of the import is the part's bodies: they are read again
/// as they were, and nothing is said.
#[test]
fn construction_surfaces_are_said_and_the_parts_bodies_come_back() {
    for (own, bodies) in [("", 0), ("#100", 1), ("#100,#200", 2)] {
        let got = imported(&file(&format!(
            "{}{}{}#20={SHAPE}('',({own}),#14);
#21={SKETCH}('',(#300,#103),#14);
#22={TIE}('','',#20,#21);",
            square(100, 0.0),
            square(200, 1.0),
            square(300, 2.0)
        )));
        let warnings = &got.read.report.warnings;
        assert!(warnings.contains(&ImportWarning::ConstructionBodies { bodies: 1 }));
        let none = warnings.contains(&ImportWarning::NoBodies);
        assert_eq!((got.built.len(), none), (bodies, bodies == 0));
        if bodies == 0 {
            continue;
        }
        let write = |cx: &mut Cx<'_>| {
            let of: Vec<_> = got.built.iter().map(|b| Body::new("", &b.body)).collect();
            write_bodies("p", &of, &WriteOptions::default(), cx)
        };
        let again = imported(
            &parse(&run(write).unwrap().into_parts().0.text)
                .unwrap()
                .exchange,
        );
        assert_eq!(again.read.report.warnings, []);
        assert_eq!(again.read.products.construction, []);
        let extents = |i: &Import| -> Vec<_> { i.built.iter().map(|b| extent(&b.body)).collect() };
        assert_eq!(extents(&again), extents(&got));
    }
}

/// The records as complex instances, the relationship the other way round, one representation
/// tied to another in turn, and one tied to nothing: all are construction geometry, in the order
/// they are tied. A sketch a file gives as the part's own shape is the part's shape.
#[test]
fn construction_geometry_is_told_in_every_form() {
    let sketch = "#21=CONSTRUCTIVE_GEOMETRY_REPRESENTATION('',(#200,#203),#14);";
    let tie = "#22=CONSTRUCTIVE_GEOMETRY_REPRESENTATION_RELATIONSHIP('','',#20,#21);";
    let complex = "#21=(CHARACTERIZED_OBJECT('','')CONSTRUCTIVE_GEOMETRY_REPRESENTATION()\
REPRESENTATION('',(#200,#203),#14)SHAPE_REPRESENTATION());";
    let complex_tie = "#22=(CONSTRUCTIVE_GEOMETRY_REPRESENTATION_RELATIONSHIP()\
REPRESENTATION_RELATIONSHIP('','',#20,#21)SHAPE_REPRESENTATION_RELATIONSHIP());";
    let shape = "#21=SHAPE_REPRESENTATION('',(#200,#203),#14);";
    let turned = "#22=CONSTRUCTIVE_GEOMETRY_REPRESENTATION_RELATIONSHIP('','',#21,#20);";
    let read_with = |records: &str| {
        let own = "#20=SHAPE_REPRESENTATION('',(#100),#14);\n";
        read_in(&file(
            &(square(100, 0.0) + &square(200, 1.0) + own + records),
        ))
    };
    for (sketch, tie, part) in [
        (sketch, tie, Some(0)),
        (complex, tie, Some(0)),
        (sketch, complex_tie, Some(0)),
        (complex, complex_tie, Some(0)),
        // Of another kind, but tied as construction geometry.
        (shape, tie, Some(0)),
        (shape, complex_tie, Some(0)),
        (sketch, turned, Some(0)),
        (sketch, "", None),
    ] {
        let got = read_with(&format!("{sketch}\n{tie}"));
        assert_eq!(numbers(&got.bodies), [(100, 0)], "{sketch} {tie}");
        assert_eq!(numbers(&got.construction), [(200, 1)], "{sketch} {tie}");
        let items = &got.products.construction;
        assert_eq!(entities(items), [200, 203], "{sketch} {tie}");
        assert!(items.iter().all(|i| i.part == part), "{sketch} {tie}");
        assert_eq!(got.products.placed.len(), 1);
        assert_eq!(unused(&got), Vec::<String>::new(), "{sketch} {tie}");
    }
    // A plain shape tied to nothing is no construction geometry.
    let got = read_with(shape);
    assert_eq!(numbers(&got.bodies), [(100, 0), (200, 1)]);
    assert_eq!(got.products.construction, []);

    // #21 on the part, #24 on #21, #23 on the part after #21.
    let got = read_with(&format!(
        "{sketch}\n{tie}
#23=CONSTRUCTIVE_GEOMETRY_REPRESENTATION('',(#30,#203),#14);
#24=CONSTRUCTIVE_GEOMETRY_REPRESENTATION('',(#104),#14);
#25=CONSTRUCTIVE_GEOMETRY_REPRESENTATION_RELATIONSHIP('','',#20,#23);
#26=CONSTRUCTIVE_GEOMETRY_REPRESENTATION_RELATIONSHIP('','',#21,#24);
#27=CONSTRUCTIVE_GEOMETRY_REPRESENTATION_RELATIONSHIP('','',#24,#21);
#30=CARTESIAN_POINT('corner',(1.,2.,3.));"
    ));
    let items = &got.products.construction;
    assert_eq!(entities(items), [200, 203, 104, 30]);
    let kinds: Vec<ConstructionKind> = items.iter().skip(1).map(|i| i.kind).collect();
    use ConstructionKind::{Placement, Point, Surface};
    assert_eq!(kinds, [Surface, Placement, Point]);

    let got = read_in(&file(
        &(square(200, 1.0) + "#20=CONSTRUCTIVE_GEOMETRY_REPRESENTATION('',(#200),#14);"),
    ));
    assert_eq!(numbers(&got.bodies), [(200, 0)]);
    assert_eq!(got.products.construction, []);
    assert_eq!(got.products.placed.len(), 1);
}

/// A plain representation that a relationship of construction geometry names after another of
/// it, or after one that is the part's own shape though of that kind, is construction geometry
/// too, and its missing units do not refuse the part. The part's own shape named so is not.
#[test]
fn a_chain_of_construction_geometry_goes_through_any_kind() {
    let last = |context: usize| {
        square(200, 1.0)
            + &format!(
                "#22={SHAPE}('',(#200,#203),#{context});
#24={TIE}('','',#21,#22);\n"
            )
    };
    let through = square(100, 0.0)
        + &format!(
            "#20={SHAPE}('',(#100),#14);
#21={SKETCH}('',(#103),#14);
#23={TIE}('','',#20,#21);
#25={TIE}('','',#21,#20);\n"
        );
    let got = read_in(&file(&(through.clone() + &last(14))));
    assert_eq!(numbers(&got.bodies), [(100, 0)]);
    assert_eq!(numbers(&got.construction), [(200, 1)]);
    let items = &got.products.construction;
    assert_eq!(entities(items), [103, 200, 203]);
    assert!(items.iter().all(|i| i.part == Some(0)));
    let got = read_in(&file(&(through + &last(13))));
    assert_eq!(numbers(&got.bodies), [(100, 0)]);
    assert_eq!(got.skipped[0].entity, 200);

    let own = square(100, 0.0) + &format!("#20={SKETCH}('',(#100),#14);\n");
    let tie = format!("#24={TIE}('','',#20,#22);\n");
    let last = square(200, 1.0) + &format!("#22={SHAPE}('',(#200),#14);\n");
    let got = read_in(&file(&(own + &last + &tie)));
    assert_eq!(numbers(&got.bodies), [(100, 0)]);
    assert_eq!(numbers(&got.construction), [(200, 1)]);
}

/// Free geometry a part's own representation lists is read in its units, as a body is, whichever
/// representation stands first, and the sketch that lists it too places it by the ratio: also
/// one that maps the own shape of a part. Where the own representation has no units, the
/// sketch's are taken.
#[test]
fn free_geometry_of_a_part_is_read_in_the_parts_units() {
    for (own, sketch) in [(20, 21), (21, 20)] {
        let text = |own_units: usize| {
            format!(
                "#30=SHAPE_DEFINITION_REPRESENTATION(#8,#{own});
#100=CARTESIAN_POINT('',(0.,0.,0.));
#103=PLANE('',#104);
#104=AXIS2_PLACEMENT_3D('',#100,$,$);
#{own}={SHAPE}('',(#103),#{own_units});
#{sketch}={SKETCH}('',(#103),#14);
#22={TIE}('','',#{own},#{sketch});"
            )
        };
        let read_with = |units: usize| {
            let ex = file(&text(units));
            let got = read_in(&if own == 21 { without(&ex, 9) } else { ex });
            let [item] = &got.products.construction[..] else {
                panic!("{got:?}")
            };
            item.clone()
        };
        let item = read_with(19);
        assert_eq!((item.representation, item.read_in), (sketch, own));
        let there = taken(&item.placement, [25.4; 3]);
        assert!(there.iter().all(|x| (x - 1.0).abs() < 1e-12), "{there:?}");
        let item = read_with(13);
        assert_eq!((item.representation, item.read_in), (sketch, sketch));
        assert_eq!(taken(&item.placement, [1.0; 3]), [1.0; 3]);
    }

    // `q`'s own shape #45, in millimetres, lists only the point #30. A sketch in inches lists the
    // point, and one of `p` maps #45.
    let ex = file(&format!(
        "#20={SHAPE}('',(),#14);
#30=CARTESIAN_POINT('',(1.,0.,0.));
#31={SKETCH}('',(#30),#19);
#32={SKETCH}('',(#33),#14);
#33=MAPPED_ITEM('',#34,#35);
#34=REPRESENTATION_MAP(#35,#45);
#35=AXIS2_PLACEMENT_3D('',#36,$,$);
#36=CARTESIAN_POINT('',(0.,0.,0.));
#37={TIE}('','',#20,#31);
#38={TIE}('','',#20,#32);
#42=PRODUCT_DEFINITION('design','',#6,#4);
#43=PRODUCT_DEFINITION_SHAPE('','',#42);
#44=SHAPE_DEFINITION_REPRESENTATION(#43,#45);
#45={SHAPE}('',(#30),#14);"
    ));
    let got = read_in(&ex);
    let [inches, mapped] = &got.products.construction[..] else {
        panic!("{:?}", got.products.construction)
    };
    assert_eq!((inches.read_in, mapped.read_in), (45, 45));
    assert_eq!(mapped.mapped_by, [33]);
    // The point is 1 mm where it is mapped, and 1 in in the sketch.
    assert_eq!(taken(&mapped.placement, [1.0, 0.0, 0.0]), [1.0, 0.0, 0.0]);
    assert_eq!(taken(&inches.placement, [1.0, 0.0, 0.0]), [25.4, 0.0, 0.0]);
}

/// The part `p` with its square and the sketch #21, which maps #22 by the map #31 and its item
/// #30 from the origin #32.
fn mapping_sketch() -> String {
    square(100, 0.0)
        + &format!(
            "#20={SHAPE}('',(#100),#14);
#21={SKETCH}('',(#30),#14);
#23={TIE}('','',#20,#21);
#30=MAPPED_ITEM('',#31,#32);
#31=REPRESENTATION_MAP(#32,#22);
#32=AXIS2_PLACEMENT_3D('',#33,$,$);
#33=CARTESIAN_POINT('',(0.,0.,0.));\n"
        )
}

/// What a sketch maps, or a relationship of construction geometry names, is construction
/// geometry also where its placement cannot be read, for want of units here: it is no body of the
/// part, and does not refuse it.
#[test]
fn construction_geometry_whose_placement_does_not_read_is_no_body() {
    let target = |context: usize| square(200, 1.0) + &format!("#22={SHAPE}('',(#200),#{context});");
    let mapped = |context: usize| mapping_sketch() + &target(context);
    let tied = |context: usize| {
        square(100, 0.0)
            + &format!(
                "#20={SHAPE}('',(#100),#14);
#24=(REPRESENTATION_RELATIONSHIP('','',#20,#22)\
REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION(#25){TIE}()SHAPE_REPRESENTATION_RELATIONSHIP());
#25=ITEM_DEFINED_TRANSFORMATION('','',#32,#32);
#32=AXIS2_PLACEMENT_3D('',#33,$,$);
#33=CARTESIAN_POINT('',(0.,0.,0.));\n"
            )
            + &target(context)
    };
    for text in [&mapped as &dyn Fn(usize) -> String, &tied] {
        let got = read_in(&file(&text(14)));
        assert_eq!(numbers(&got.bodies), [(100, 0)]);
        assert_eq!(numbers(&got.construction), [(200, 1)]);
        let got = read_in(&file(&text(13)));
        assert_eq!(numbers(&got.bodies), [(100, 0)]);
        assert_eq!(got.construction, []);
        assert_eq!(got.skipped.len(), 1);
        assert_eq!(got.skipped[0].entity, 200);
    }
}

/// What a plain relationship says is the same as what a sketch maps is construction geometry
/// too, and its missing units do not refuse the part; a part's own shape is not.
#[test]
fn construction_geometry_goes_through_plain_relationships() {
    let text = |context: usize| {
        mapping_sketch()
            + &square(200, 1.0)
            + &format!(
                "#22={SHAPE}('',(),#14);
#26={SHAPE}('',(#200),#{context});
#27={PLAIN}('','',#22,#26);\n"
            )
    };
    let got = read_in(&file(&text(14)));
    assert_eq!(numbers(&got.bodies), [(100, 0)]);
    assert_eq!(numbers(&got.construction), [(200, 1)]);
    let [item] = &got.products.construction[..] else {
        panic!("{:?}", got.products.construction)
    };
    assert_eq!(
        (item.entity, item.part, &item.mapped_by[..]),
        (200, Some(0), &[30][..])
    );
    let got = read_in(&file(&text(13)));
    assert_eq!(numbers(&got.bodies), [(100, 0)]);
    assert_eq!(got.skipped[0].entity, 200);

    let own = text(14)
        + "#42=PRODUCT_DEFINITION('design','',#6,#4);
#43=PRODUCT_DEFINITION_SHAPE('','',#42);
#44=SHAPE_DEFINITION_REPRESENTATION(#43,#26);";
    let got = read_in(&file(&own));
    assert_eq!(numbers(&got.bodies), [(100, 0), (200, 1)]);
    assert_eq!(got.construction, []);
    assert_eq!(entities(&got.products.construction), [200]);
}

/// The copy a sketch maps of another part's own shape is the sketch's, though a plain
/// relationship ties the sketch to its part: that part has no body by it, and the other part is
/// still one of the file, not a template.
#[test]
fn a_part_that_a_sketch_maps_is_no_body_of_the_sketchs_part() {
    let ex = file(
        &(mapping_sketch()
            .replace(TIE, PLAIN)
            .replace("(#100),#14", "(),#14")
            + &square(200, 1.0)
            + &format!(
                "#22={SHAPE}('',(#200),#14);
#42=PRODUCT_DEFINITION('design','',#6,#4);
#43=PRODUCT_DEFINITION_SHAPE('','',#42);
#44=SHAPE_DEFINITION_REPRESENTATION(#43,#22);\n"
            )),
    );
    let got = read_in(&ex);
    // The copy was a body of the part once: that it is none now is said.
    let said = ImportWarning::ConstructionBodies { bodies: 1 };
    assert!(got.report.warnings.contains(&said));
    let products = got.products;
    let placed = |list: &[scx_step::PlacedBody]| -> Vec<(u64, usize, Vec<u64>)> {
        let of = |p: &scx_step::PlacedBody| {
            (
                p.body,
                products.instances[p.instance].part,
                p.mapped_by.clone(),
            )
        };
        list.iter().map(of).collect()
    };
    assert_eq!(placed(&products.placed), [(200, 1, vec![])]);
    assert_eq!(placed(&products.placed_construction), [(200, 0, vec![30])]);
    assert_eq!(entities(&products.construction), [200]);
}

/// A surface model that two sketches list is read by the one whose units read, whichever stands
/// first, and its item says the same one.
#[test]
fn a_surface_two_sketches_list_is_read_by_the_one_with_units() {
    for (first, second, by) in [(13, 14, 22), (14, 13, 21), (14, 14, 21)] {
        let got = read_in(&file(
            &(square(100, 0.0)
                + &square(200, 1.0)
                + &format!(
                    "#20={SHAPE}('',(#100),#14);
#21={SKETCH}('',(#200),#{first});
#22={SKETCH}('',(#200),#{second});
#23={TIE}('','',#20,#21);
#24={TIE}('','',#20,#22);"
                )),
        ));
        assert_eq!(got.skipped, []);
        assert_eq!(numbers(&got.construction), [(200, 1)]);
        assert_eq!(got.construction[0].representation, Some(by));
        for item in &got.products.construction {
            assert_eq!((item.read_in, &item.numbers[..]), (by, &[1][..]));
        }
    }
}

/// A context that names a length unit but no plane angle unit still says how long a length is:
/// the part's own representation in it gives free geometry its units, and the ratio.
#[test]
fn a_length_unit_counts_without_an_angle_unit() {
    let ex = file(&format!(
        "#15=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNIT_ASSIGNED_CONTEXT((#18))\
REPRESENTATION_CONTEXT('',''));
#20={SHAPE}('',(#30),#15);
#21={SKETCH}('',(#30),#14);
#22={TIE}('','',#20,#21);
#30=CARTESIAN_POINT('',(1.,0.,0.));"
    ));
    let got = read_in(&ex);
    let [item] = &got.products.construction[..] else {
        panic!("{:?}", got.products.construction)
    };
    assert_eq!((item.representation, item.read_in), (21, 20));
    let [x, ..] = taken(&item.placement, [25.4, 0.0, 0.0]);
    assert!((x - 1.0).abs() < 1e-12, "{x}");
}

/// Two relationships that tie one sketch to a part at two places give each of its items twice,
/// and what is tied to it in turn; two that say the same place give them once, and the way back
/// along a relationship gives nothing more.
#[test]
fn a_sketch_tied_at_two_places_is_at_both() {
    let text = |second: usize| {
        let tie = |id: usize, reps: &str, by: usize| {
            format!(
                "#{id}=(REPRESENTATION_RELATIONSHIP('','',{reps})\
REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION(#{by}){TIE}()SHAPE_REPRESENTATION_RELATIONSHIP());\n"
            )
        };
        tie(24, "#20,#21", 50)
            + &tie(25, "#20,#21", second)
            + &tie(26, "#21,#22", 50)
            + &format!(
                "#20={SHAPE}('',(),#14);
#21={SKETCH}('',(#30),#14);
#22={SKETCH}('',(#31),#14);
#30=CARTESIAN_POINT('',(0.,0.,0.));
#31=CARTESIAN_POINT('',(0.,1.,0.));
#40=AXIS2_PLACEMENT_3D('',#30,$,$);
#41=AXIS2_PLACEMENT_3D('',#43,$,$);
#42=AXIS2_PLACEMENT_3D('',#44,$,$);
#43=CARTESIAN_POINT('',(5.,0.,0.));
#44=CARTESIAN_POINT('',(7.,0.,0.));
#50=ITEM_DEFINED_TRANSFORMATION('','',#41,#40);
#51=ITEM_DEFINED_TRANSFORMATION('','',#42,#40);
#52=ITEM_DEFINED_TRANSFORMATION('','',#41,#40);"
            )
    };
    let at = |second: usize| -> Vec<(u64, f64)> {
        let got = read_in(&file(&text(second)));
        assert!(
            !got.report
                .warnings
                .iter()
                .any(|w| matches!(w, ImportWarning::AssemblyLeftOut(_)))
        );
        let items = got.products.construction.iter();
        items
            .map(|i| (i.entity, taken(&i.placement, [0.0; 3])[0]))
            .collect()
    };
    assert_eq!(at(51), [(30, 5.0), (31, 10.0), (30, 7.0), (31, 12.0)]);
    assert_eq!(at(52), [(30, 5.0), (31, 10.0)]);
}

/// A plain relationship from a sketch of the part to a representation of any kind makes that one
/// construction geometry too, and its missing units do not refuse the part. Where nothing leads
/// from a part's shape to the sketch, the other may be the shape itself, and stays one.
#[test]
fn what_is_plainly_the_same_as_a_sketch_is_construction_geometry() {
    let text = |context: usize| {
        square(100, 0.0)
            + &square(200, 1.0)
            + &format!(
                "#20={SHAPE}('',(#100),#14);
#21={SKETCH}('',(#103),#14);
#22={SHAPE}('',(#200),#{context});
#23={TIE}('','',#20,#21);
#24={PLAIN}('','',#21,#22);\n"
            )
    };
    let got = read_in(&file(&text(14)));
    assert_eq!(numbers(&got.bodies), [(100, 0)]);
    assert_eq!(numbers(&got.construction), [(200, 1)]);
    let items = &got.products.construction;
    assert_eq!(entities(items), [103, 200]);
    assert!(items.iter().all(|i| i.part == Some(0)));
    let got = read_in(&file(&text(13)));
    assert_eq!(numbers(&got.bodies), [(100, 0)]);
    assert_eq!(got.skipped[0].entity, 200);

    // Without the product's shape #9, no representation is known to be one.
    let got = read_in(&without(&file(&text(14)), 9));
    assert_eq!(numbers(&got.bodies), [(100, 0), (200, 1)]);
}

/// A relationship whose transformation is not in the file still leads from a part's shape to a
/// sketch: what is plainly the same as the sketch is construction geometry, not a body, and its
/// missing units do not refuse the part.
#[test]
fn a_relationship_that_does_not_read_leads_to_a_sketch() {
    for context in [14, 13] {
        let got = read_in(&file(
            &(square(100, 0.0)
                + &square(200, 1.0)
                + &format!(
                    "#20={SHAPE}('',(#100),#14);
#21={SKETCH}('',(#103),#14);
#22={SHAPE}('',(#200),#{context});
#23=(REPRESENTATION_RELATIONSHIP('','',#20,#21)\
REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION(#999){PLAIN}());
#24={PLAIN}('','',#21,#22);"
                )),
        ));
        assert_eq!(numbers(&got.bodies), [(100, 0)]);
        let items = &got.products.construction;
        assert_eq!(entities(items), [103, 200]);
        let nowhere = World::Unplaced(Unplaced::Unread { entity: 23 });
        for item in items {
            assert_eq!((item.part, item.placement), (Some(0), nowhere));
        }
        assert_eq!(got.construction.len(), usize::from(context == 14));
        assert_eq!(got.skipped.len(), usize::from(context == 13));
    }
}

/// A point that a sketch in millimetres and one in inches both list is at two places, and at
/// one where both are in millimetres.
#[test]
fn an_item_in_two_units_is_listed_in_both() {
    let at = |second: usize| -> Vec<f64> {
        let got = read_in(&file(&format!(
            "#20={SHAPE}('',(),#14);
#21={SKETCH}('',(#30),#14);
#22={SKETCH}('',(#30),#{second});
#23={TIE}('','',#20,#21);
#24={TIE}('','',#20,#22);
#30=CARTESIAN_POINT('',(1.,0.,0.));"
        )));
        let items = got.products.construction.iter();
        items
            .map(|i| taken(&i.placement, [1.0, 0.0, 0.0])[0])
            .collect()
    };
    assert_eq!(at(19), [1.0, 25.4]);
    assert_eq!(at(14), [1.0]);
}

/// A part that only a sketch copies was no part of the file's tree once. It is now, and its
/// body's placement is numbered after those there were.
#[test]
fn the_bodies_of_a_part_only_a_sketch_copies_are_numbered_last() {
    let part = |id: usize, rep: usize| {
        format!(
            "#{id}=PRODUCT_DEFINITION('design','',#6,#4);
#{}=PRODUCT_DEFINITION_SHAPE('','',#{id});
#{}=SHAPE_DEFINITION_REPRESENTATION(#{},#{rep});\n",
            id + 1,
            id + 2,
            id + 1
        )
    };
    let ex = file(
        &(mapping_sketch().replace(TIE, PLAIN)
            + &square(200, 1.0)
            + &square(300, 2.0)
            + &format!("#22={SHAPE}('',(#200),#14);\n#29={SHAPE}('',(#300),#14);\n")
            + &part(42, 22)
            + &part(52, 29)),
    );
    let products = read_in(&ex).products;
    let of = |list: &[scx_step::PlacedBody]| -> Vec<(u64, usize)> {
        list.iter().map(|p| (p.body, p.number)).collect()
    };
    assert_eq!(of(&products.placed), [(100, 0), (200, 3), (300, 2)]);
    assert_eq!(of(&products.placed_construction), [(200, 1)]);
}

/// Nor does it take the place of another part's body where the file has more than are placed: the
/// body it copies is the one left out.
#[test]
fn a_part_only_a_sketch_copies_displaces_no_body() {
    let uses = MAX_PLACED - 2;
    let maps: String = (0..uses)
        .map(|k| format!("#{}=MAPPED_ITEM('',#31,#104);\n", 10_000 + k))
        .collect();
    let listed: Vec<String> = (0..uses).map(|k| format!("#{}", 10_000 + k)).collect();
    let part = |id: usize, rep: usize| {
        format!(
            "#{id}=PRODUCT_DEFINITION('design','',#6,#4);
#{}=PRODUCT_DEFINITION_SHAPE('','',#{id});
#{}=SHAPE_DEFINITION_REPRESENTATION(#{},#{rep});\n",
            id + 1,
            id + 2,
            id + 1
        )
    };
    let got = read_in(&file(&format!(
        "{}{}{}{maps}#20={SHAPE}('',(#40),#14);
#21={SHAPE}('',(#200),#14);
#22={SHAPE}('',(#300),#14);
#23={SKETCH}('',({},#33),#14);
#24={PLAIN}('','',#20,#23);
#25={SHAPE}('',(#100),#14);
#31=REPRESENTATION_MAP(#104,#25);
#32=REPRESENTATION_MAP(#104,#21);
#33=MAPPED_ITEM('',#32,#104);
#40=CARTESIAN_POINT('',(0.,0.,0.));
{}{}",
        square(100, 0.0),
        square(200, 1.0),
        square(300, 2.0),
        listed.join(","),
        part(50, 21),
        part(60, 22),
    )));
    let limit = MAX_PLACED;
    let left = ImportWarning::BodiesLeftOut { limit };
    assert!(got.report.warnings.contains(&left));
    let placed = &got.products.placed;
    let placed: Vec<_> = placed.iter().map(|p| (p.body, p.number)).collect();
    assert_eq!(placed, [(300, MAX_PLACED - 1)]);
    assert_eq!(got.products.placed_construction.len(), MAX_PLACED - 1);
}

/// Where the placement of a sketch cannot be read, it is still the part's, and not placed: by a
/// relationship whose transformation is not in the file, and by a mapped item whose target is
/// not.
#[test]
fn a_sketch_whose_placement_does_not_read_is_still_the_parts() {
    let tied = format!(
        "#20={SHAPE}('',(),#14);
#22={SHAPE}('',(#200),#14);
#24=(REPRESENTATION_RELATIONSHIP('','',#20,#22)\
REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION(#999){TIE}()SHAPE_REPRESENTATION_RELATIONSHIP());\n"
    );
    let mapped = mapping_sketch().replace("('',#31,#32)", "('',#31,#999)")
        + &format!("#22={SHAPE}('',(#200),#14);\n");
    for (text, entity, via) in [(tied, 24, &[][..]), (mapped, 30, &[30][..])] {
        let got = read_in(&file(&(text + &square(200, 1.0))));
        let [item] = &got.products.construction[..] else {
            panic!("{:?}", got.products.construction)
        };
        assert_eq!((item.entity, item.part), (200, Some(0)));
        assert_eq!(item.mapped_by, via);
        let nowhere = World::Unplaced(Unplaced::Unread { entity });
        assert_eq!(item.placement, nowhere);
        let said = |w: &&ImportWarning| match w {
            ImportWarning::RecordLeftOut(e) => e.id() == Some(entity),
            ImportWarning::MappedItemLeftOut { item, .. } => *item == entity,
            _ => false,
        };
        assert_eq!(got.report.warnings.iter().filter(said).count(), 1);
        let of: Vec<_> = got.products.construction_of(0).collect();
        assert_eq!(of.len(), 1);
        assert_eq!(of[0].1, nowhere);
    }
}

/// Past the bound of the walk nothing more is looked at, and that is said once: a chain of
/// sketches, each left with a way back.
#[test]
fn the_bound_of_the_walk_is_said_once() {
    const MANY: usize = 40_000;
    let mut text = format!("#20={SHAPE}('',(),#14);\n#21=CARTESIAN_POINT('',(0.,0.,0.));\n");
    text += &format!("#99999={TIE}('','',#20,#100000);\n");
    for k in 0..MANY {
        let (rep, tie) = (100_000 + k, 200_000 + MANY - k);
        text += &format!("#{rep}={SKETCH}('',(#21),#14);\n");
        if k + 1 < MANY {
            text += &format!("#{tie}={TIE}('','',#{rep},#{});\n", rep + 1);
        }
    }
    let got = read_in(&file(&text));
    let warnings = got.report.warnings.iter();
    let left = warnings.filter(|w| matches!(w, ImportWarning::AssemblyLeftOut(_)));
    assert_eq!(left.count(), 1);
    assert_eq!(entities(&got.products.construction), [21]);
}

/// A sketch that maps a long chain of representations said to be the same lists all of them, in
/// the order of the chain, in a moment.
#[test]
fn a_long_chain_of_the_same_shape_is_followed() {
    const MANY: usize = 30_000;
    let mut text = mapping_sketch() + &format!("#22={SHAPE}('',(),#14);\n");
    for k in 0..MANY {
        let (rep, before) = (100_000 + k, if k == 0 { 22 } else { 99_999 + k });
        text += &format!(
            "#{rep}={SHAPE}('',(#{}),#14);
#{}={PLAIN}('','',#{before},#{rep});
#{}=CARTESIAN_POINT('',(0.,0.,0.));\n",
            300_000 + k,
            200_000 + k,
            300_000 + k
        );
    }
    let got = read_in(&file(&text));
    let expected: Vec<u64> = (300_000..).take(MANY).collect();
    assert_eq!(entities(&got.products.construction), expected);
}

/// Two parts that share a sketch are not one shape, though complex relationships tie each to it:
/// each keeps its own body, and the other's is no body of it. An occurrence of one in the other
/// is still placed.
#[test]
fn parts_that_share_a_sketch_keep_their_own_shapes() {
    let tie = |id: usize, rep: usize| {
        format!(
            "#{id}=(REPRESENTATION_RELATIONSHIP('','',#{rep},#21){TIE}()\
SHAPE_REPRESENTATION_RELATIONSHIP());\n"
        )
    };
    let text = square(100, 0.0)
        + &square(200, 1.0)
        + &tie(24, 20)
        + &tie(25, 22)
        + &format!(
            "#20={SHAPE}('',(#100,#32),#14);
#21={SKETCH}('',(#33),#14);
#22={SHAPE}('',(#200),#14);
#32=AXIS2_PLACEMENT_3D('',#33,$,$);
#33=CARTESIAN_POINT('',(0.,0.,0.));
#42=PRODUCT_DEFINITION('design','',#6,#4);
#43=PRODUCT_DEFINITION_SHAPE('','',#42);
#44=SHAPE_DEFINITION_REPRESENTATION(#43,#22);\n"
        );
    let assembly = "#50=NEXT_ASSEMBLY_USAGE_OCCURRENCE('1','','',#7,#42,$);
#51=PRODUCT_DEFINITION_SHAPE('','',#50);
#52=CONTEXT_DEPENDENT_SHAPE_REPRESENTATION(#53,#51);
#53=(REPRESENTATION_RELATIONSHIP('','',#22,#20)REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION(#54)\
SHAPE_REPRESENTATION_RELATIONSHIP());
#54=ITEM_DEFINED_TRANSFORMATION('','',#32,#32);";
    for text in [text.clone(), text + assembly] {
        let products = read_in(&file(&text)).products;
        let of = |p: &scx_step::PlacedBody| (p.body, products.instances[p.instance].part);
        assert_eq!(
            products.placed.iter().map(of).collect::<Vec<_>>(),
            [(100, 0), (200, 1)]
        );
        assert!(products.placed.iter().all(|p| p.world.placed().is_some()));
        // Their numbers are those of the walk that took both for one shape.
        assert_eq!(products.placed_construction.len(), 2);
        let parts: Vec<_> = products
            .construction
            .iter()
            .map(|i| (i.entity, i.part))
            .collect();
        assert_eq!(parts, [(33, Some(0)), (33, Some(1))]);
    }
}

/// A sketch at the end of more mapped items than are followed is left out and said to be, and so
/// is what is tied to it: neither is geometry of no part at a place of its own.
#[test]
fn a_sketch_past_the_depth_is_left_out() {
    let mut text = square(100, 0.0)
        + &format!(
            "#20={SHAPE}('',(#100),#14);
#21={TIE}('','',#20,#1000);
#22=AXIS2_PLACEMENT_3D('',#23,$,$);
#23=CARTESIAN_POINT('',(0.,0.,0.));
#24={TIE}('','',#1034,#25);
#25={SKETCH}('',(#23),#14);\n"
        );
    for level in 0..34 {
        let (rep, map, item) = (1000 + level, 1100 + level, 1200 + level);
        text += &format!(
            "#{rep}={SKETCH}('',(#{item}),#14);
#{map}=REPRESENTATION_MAP(#22,#{});
#{item}=MAPPED_ITEM('',#{map},#22);\n",
            rep + 1
        );
    }
    text += &format!("#1034={SKETCH}('',(#23),#14);\n");
    let got = read_in(&file(&text));
    assert_eq!(got.products.construction, []);
    let left = |w: &&ImportWarning| matches!(w, ImportWarning::AssemblyLeftOut(_));
    assert_eq!(got.report.warnings.iter().filter(left).count(), 1);
    assert_eq!(unused(&got), [""; 0]);
}

/// Once the bound of the walk is met, the shapes of the parts still to come are not gone
/// through: three thousand parts that share three thousand representations are read in a moment.
#[test]
fn the_bound_of_the_walk_ends_it_for_every_part() {
    const MANY: usize = 3_000;
    let mut text = format!(
        "#20={SHAPE}('',(),#14);
#21={SKETCH}('',(#22),#14);
#22=CARTESIAN_POINT('',(0.,0.,0.));
#23={TIE}('','',#20,#21);\n"
    );
    for k in 0..MANY {
        let (rep, before) = (100_000 + k, if k == 0 { 20 } else { 99_999 + k });
        let id = 200_000 + 10 * k;
        text += &format!(
            "#{rep}={SHAPE}('',(),#14);
#{}={PLAIN}('','',#{before},#{rep});
#{id}=PRODUCT_DEFINITION('design','',#6,#4);
#{}=PRODUCT_DEFINITION_SHAPE('','',#{id});
#{}=SHAPE_DEFINITION_REPRESENTATION(#{},#20);\n",
            id + 3,
            id + 1,
            id + 2,
            id + 1
        );
    }
    let got = read_in(&file(&text));
    assert_eq!(got.products.instances.len(), MANY + 1);
    assert!((20..60).contains(&got.products.construction.len()));
}

/// A surface model in a sketch that many parts share, read as a body for each of its closed and
/// open shells, has one list of their numbers, not one for each part.
#[test]
fn the_uses_of_a_surface_share_its_numbers() {
    let mut text = square(100, 0.0)
        + &square(200, 1.0)
        + &format!(
            "#20={SHAPE}('',(),#14);
#21={SKETCH}('',(#30),#14);
#22={TIE}('','',#20,#21);
#30=SHELL_BASED_SURFACE_MODEL('',(#102,#202,#31));
#31=CLOSED_SHELL('',(#101));\n"
        );
    for id in (1000..1100).step_by(10) {
        text += &format!(
            "#{id}=PRODUCT_DEFINITION('design','',#6,#4);
#{}=PRODUCT_DEFINITION_SHAPE('','',#{id});
#{}=SHAPE_DEFINITION_REPRESENTATION(#{},#20);\n",
            id + 1,
            id + 2,
            id + 1
        );
    }
    let items = read_in(&file(&text)).products.construction;
    assert_eq!(items.len(), 11);
    for item in &items {
        assert_eq!(item.numbers[..], [0, 1, 2]);
        assert!(std::sync::Arc::ptr_eq(&item.numbers, &items[0].numbers));
    }
}

/// A sketch of no part that another one maps is listed where that puts it, and not by itself
/// too, whichever stands first in the file, and with what is tied to it. Sketches that map one
/// another in a ring are still listed.
#[test]
fn a_loose_sketch_another_maps_is_listed_there_alone() {
    let at = |text: &str| -> Vec<(u64, Option<usize>, f64)> {
        let got = read_in(&file(&format!(
            "#20={SHAPE}('',(),#14);
#50=CARTESIAN_POINT('',(1.,0.,0.));
#51=CARTESIAN_POINT('',(2.,0.,0.));
#52=CARTESIAN_POINT('',(0.,0.,0.));
#53=AXIS2_PLACEMENT_3D('',#52,$,$);
#54=AXIS2_PLACEMENT_3D('',#55,$,$);
#55=CARTESIAN_POINT('',(5.,0.,0.));
{text}"
        )));
        let items = got.products.construction.iter();
        items
            .map(|i| {
                (
                    i.representation,
                    i.part,
                    taken(&i.placement, [1.0, 0.0, 0.0])[0],
                )
            })
            .collect()
    };
    for (from, to) in [(40, 30), (30, 40)] {
        let map = format!(
            "#{from}={SKETCH}('',(#60),#14);
#{to}={SKETCH}('',(#50),#14);
#60=MAPPED_ITEM('',#61,#54);
#61=REPRESENTATION_MAP(#53,#{to});\n"
        );
        assert_eq!(at(&map), [(to, None, 6.0)]);
        let tied = format!("{map}#25={SKETCH}('',(#51),#14);\n#62={TIE}('','',#{to},#25);\n");
        assert_eq!(at(&tied), [(to, None, 6.0), (25, None, 6.0)]);
    }
    let ring = at(&format!(
        "#30={SKETCH}('',(#50,#60),#14);
#60=MAPPED_ITEM('',#61,#54);
#61=REPRESENTATION_MAP(#53,#31);
#31={SKETCH}('',(#51,#62),#14);
#62=MAPPED_ITEM('',#63,#53);
#63=REPRESENTATION_MAP(#53,#30);"
    ));
    assert_eq!(
        ring[..3],
        [(30, None, 1.0), (31, None, 6.0), (30, None, 6.0)]
    );
}

/// What the contexts give cause to say stands in the order of the representations, though a
/// part's own are read before a sketch.
#[test]
fn unit_warnings_stand_in_the_order_of_the_representations() {
    let ex = file(
        &(square(100, 0.0)
            + &square(200, 1.0)
            + "#40=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-3),#10,'a','');
#41=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-2),#10,'b','');
#42=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#40,#41))\
GLOBAL_UNIT_ASSIGNED_CONTEXT((#10,#11))REPRESENTATION_CONTEXT('',''));
#20=SHAPE_REPRESENTATION('',(),#14);
#21=CONSTRUCTIVE_GEOMETRY_REPRESENTATION('',(#200),#42);
#22=SHAPE_REPRESENTATION('',(#100),#42);
#23=SHAPE_REPRESENTATION_RELATIONSHIP('','',#20,#22);
#24=CONSTRUCTIVE_GEOMETRY_REPRESENTATION_RELATIONSHIP('','',#20,#21);"),
    );
    let got = read_in(&ex);
    let several: Vec<Option<u64>> = got
        .report
        .warnings
        .iter()
        .filter_map(|w| match w {
            ImportWarning::SeveralUncertainties { representation } => Some(*representation),
            _ => None,
        })
        .collect();
    assert_eq!(several, [Some(21), Some(22)]);
}

/// A part whose only surface is one of its construction geometry has no body, and the read says
/// so, whether that surface is read or skipped; the skip keeps its cause. A body of the part
/// that is skipped is said by its skip alone.
#[test]
fn a_skipped_construction_surface_is_no_body_of_the_part() {
    let none = |got: &Imported| got.report.warnings.contains(&ImportWarning::NoBodies);
    let sketch = |item: usize, context: usize| {
        read_in(&file(&format!(
            "{}#20={SHAPE}('',(),#14);
#21={SKETCH}('',(#{item}),#{context});
#22={TIE}('','',#20,#21);
#30=SHELL_BASED_SURFACE_MODEL('',(#99));",
            square(100, 0.0)
        )))
    };
    for (item, context, skipped) in [(100, 14, 0), (100, 13, 1), (30, 14, 1)] {
        let got = sketch(item, context);
        assert_eq!(got.bodies, []);
        assert_eq!(got.skipped.len(), skipped, "#{item} in #{context}");
        assert!(none(&got), "#{item} in #{context}");
    }
    let got = read_in(&file(&format!(
        "#20={SHAPE}('',(#30),#14);\n#30=SHELL_BASED_SURFACE_MODEL('',(#99));"
    )));
    assert_eq!((got.skipped.len(), none(&got)), (1, false));
}

/// A context without an angle unit and with many uncertainties is read once, not for each of the
/// many surfaces of a sketch, nor for each of many sketches that share it: this file is read in
/// a moment, and took more than 8 GB of memory else.
#[test]
fn a_context_that_does_not_read_is_read_once() {
    const MANY: usize = 20_000;
    let ids = |from: usize| -> String {
        let ids: Vec<String> = (from..from + MANY).map(|k| format!("#{k}")).collect();
        ids.join(",")
    };
    let mut text = format!(
        "#20={SHAPE}('',(),#14);
#21=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT(({}))\
GLOBAL_UNIT_ASSIGNED_CONTEXT((#10))REPRESENTATION_CONTEXT('',''));
#22={SKETCH}('',({}),#21);\n",
        ids(100_000),
        ids(200_000)
    );
    text += &square(1000, 0.0);
    for k in 0..MANY {
        text += &format!(
            "#{}=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-3),#10,'','');
#{}=SHELL_BASED_SURFACE_MODEL('',(#1002));
#{}={SKETCH}('',(#{}),#21);\n",
            100_000 + k,
            200_000 + k,
            300_000 + k,
            200_000 + k,
        );
    }
    let got = read_in(&file(&text));
    assert_eq!(got.skipped.len(), MANY);
    assert_eq!(got.construction, []);
}

/// Ways that go too deep count against the bound of the walk, and are not kept: 2048 ways lead to
/// a representation at the greatest depth, which maps another 200 times.
#[test]
fn ways_that_are_too_deep_are_bounded() {
    let mut text = format!(
        "#20={SHAPE}('',(),#14);
#21={TIE}('','',#20,#1000);
#22=AXIS2_PLACEMENT_3D('',#23,$,$);
#23=CARTESIAN_POINT('',(0.,0.,0.));\n"
    );
    for level in 0..=33 {
        let maps = match level {
            0..11 => 2,
            32 => 200,
            33 => 0,
            _ => 1,
        };
        let (rep, map) = (1000 + level, 1100 + level);
        let items: Vec<String> = (0..maps)
            .map(|k| format!("#{}", 2000 + 1000 * level + k))
            .collect();
        text += &format!(
            "#{rep}={}('',({}),#14);
#{map}=REPRESENTATION_MAP(#22,#{});\n",
            if level == 0 { SKETCH } else { SHAPE },
            items.join(","),
            rep.min(1032) + 1
        );
        for item in items {
            text += &format!("{item}=MAPPED_ITEM('',#{map},#22);\n");
        }
    }
    let got = read_in(&file(&text));
    let left: Vec<String> = got
        .report
        .warnings
        .iter()
        .filter(|w| matches!(w, ImportWarning::AssemblyLeftOut(_)))
        .map(ToString::to_string)
        .collect();
    // Too deep once, for the one representation; then the bound of the walk.
    assert_eq!(left.len(), 2, "{left:?}");
    assert!(
        left[0].contains("#1033") && left[1].contains("100000"),
        "{left:?}"
    );
}

/// Parts that share one representation of construction geometry each list it, up to the bound;
/// what is past it is said, and what no part lists is reported as unused. A long chain of
/// representations, and one that ties back to its start, are gone through once.
#[test]
fn what_parts_share_is_listed_up_to_a_bound() {
    const POINTS: usize = 1000;
    let points: Vec<String> = (0..POINTS).map(|k| format!("#{}", 1000 + k)).collect();
    let mut text: String = points
        .iter()
        .map(|p| format!("{p}=CARTESIAN_POINT('',(1.,2.,3.));\n"))
        .collect();
    text += &format!(
        "#20=SHAPE_REPRESENTATION('',(),#14);
#30=CONSTRUCTIVE_GEOMETRY_REPRESENTATION('',({}),#14);
#31=CONSTRUCTIVE_GEOMETRY_REPRESENTATION('',(#32),#14);
#32=CARTESIAN_POINT('',(1.,2.,3.));\n",
        points.join(",")
    );
    let parts = MAX_CONSTRUCTION / POINTS + 1;
    for k in 0..parts {
        let id = 10_000 + 10 * k;
        text += &format!(
            "#{id}=PRODUCT_DEFINITION('design','',#6,#4);
#{}=PRODUCT_DEFINITION_SHAPE('','',#{id});
#{}=SHAPE_REPRESENTATION('',(),#14);
#{}=SHAPE_DEFINITION_REPRESENTATION(#{},#{});
#{}=CONSTRUCTIVE_GEOMETRY_REPRESENTATION_RELATIONSHIP('','',#{},#30);\n",
            id + 1,
            id + 2,
            id + 3,
            id + 1,
            id + 2,
            id + 4,
            id + 2
        );
    }
    let got = read_in(&file(&text));
    assert_eq!(got.products.construction.len(), MAX_CONSTRUCTION);
    let limit = MAX_CONSTRUCTION;
    let left = ImportWarning::ConstructionLeftOut { limit };
    assert!(got.report.warnings.contains(&left));
    // That is said once: what is past the bound is not called unused too.
    assert_eq!(unused(&got), [""; 0]);

    let chain: String = (0..30_000)
        .map(|k| {
            let (rep, tie) = (1000 + k, 50_000 + k);
            let next = if k == 29_999 { 1000 } else { rep + 1 };
            format!(
                "#{rep}=CONSTRUCTIVE_GEOMETRY_REPRESENTATION('',(#32),#14);
#{tie}=CONSTRUCTIVE_GEOMETRY_REPRESENTATION_RELATIONSHIP('','',#{rep},#{next});\n"
            )
        })
        .collect();
    let got = read_in(&file(&format!(
        "#20=SHAPE_REPRESENTATION('',(),#14);
#32=CARTESIAN_POINT('',(1.,2.,3.));
#33=CONSTRUCTIVE_GEOMETRY_REPRESENTATION_RELATIONSHIP('','',#20,#1000);\n{chain}"
    )));
    assert_eq!(entities(&got.products.construction), [32]);

    // One relationship written a thousand times over a shape that three hundred parts share.
    let mut text = String::from(
        "#20=SHAPE_REPRESENTATION('',(),#14);
#31=CONSTRUCTIVE_GEOMETRY_REPRESENTATION('',(#32),#14);
#32=CARTESIAN_POINT('',(1.,2.,3.));\n",
    );
    for k in 0..1000 {
        text += &format!(
            "#{}=CONSTRUCTIVE_GEOMETRY_REPRESENTATION_RELATIONSHIP('','',#20,#31);\n",
            1000 + k
        );
    }
    for id in (10_000..13_000).step_by(10) {
        text += &format!(
            "#{id}=PRODUCT_DEFINITION('design','',#6,#4);
#{}=PRODUCT_DEFINITION_SHAPE('','',#{id});
#{}=SHAPE_DEFINITION_REPRESENTATION(#{},#20);\n",
            id + 1,
            id + 2,
            id + 1
        );
    }
    let got = read_in(&file(&text));
    let left = |w: &ImportWarning| matches!(w, ImportWarning::AssemblyLeftOut(_));
    assert_eq!(got.report.warnings.iter().filter(|w| left(w)).count(), 1);
    let parts = got.products.construction.len();
    assert!((50..300).contains(&parts), "{parts}");
}

/// Each NIST file by name: the bodies it had before construction geometry was told apart, their
/// faces, and its items of construction geometry (counted from its representations' lists).
const NIST: [(&str, usize, usize, usize); 33] = [
    ("ctc_01_asme1_rd", 1, 139, 0),
    ("ctc_02_asme1_rc", 2, 664, 0),
    ("ctc_03_asme1_rc", 1, 139, 0),
    ("ctc_04_asme1_rd", 4, 520, 27),
    ("ctc_05_asme1_rd", 2, 209, 0),
    ("ftc_06_asme1_rd", 1, 144, 0),
    ("ftc_07_asme1_rd", 1, 269, 0),
    ("ftc_08_asme1_rc", 1, 270, 2),
    ("ftc_09_asme1_rd", 1, 158, 0),
    ("ftc_10_asme1_rb", 1, 214, 0),
    ("ftc_11_asme1_rb", 1, 6, 0),
    ("ctc_01_asme1_ap203", 1, 139, 2),
    ("ctc_02_asme1_ap203", 1, 487, 5),
    ("ctc_03_asme1_ap203", 1, 139, 5),
    ("ctc_04_asme1_ap203", 2, 406, 5),
    ("ctc_05_asme1_ap203", 1, 156, 1),
    ("ctc_01_asme1_ap242-e1", 1, 117, 0),
    ("ctc_02_asme1_ap242-e2", 3, 637, 2),
    ("ctc_03_asme1_ap242-e2", 1, 120, 2),
    ("ctc_04_asme1_ap242-e1", 2, 484, 59),
    ("ctc_05_asme1_ap242-e1", 1, 156, 0),
    ("ftc_06_asme1_ap242-e2", 1, 187, 22),
    ("ftc_07_asme1_ap242-e2", 3, 306, 16),
    ("ftc_08_asme1_ap242-e1-tg", 0, 0, 3),
    ("ftc_08_asme1_ap242-e2", 1, 247, 7),
    ("ftc_09_asme1_ap242-e1", 6, 163, 0),
    ("ftc_10_asme1_ap242-e2", 13, 282, 42),
    ("ftc_11_asme1_ap242-e2", 1, 42, 1),
    ("stc_06_asme1_ap242-e3", 1, 144, 107),
    ("stc_07_asme1_ap242-e3", 3, 306, 41),
    ("stc_08_asme1_ap242-e3", 2, 271, 12),
    ("stc_09_asme1_ap242-e3", 1, 125, 0),
    ("stc_10_asme1_ap242-e2", 1, 256, 20),
];

/// The 33 STEP files of the NIST PMI corpus (US Government work, fetched by `cargo xtask corpus
/// fetch nist-pmi`, never committed) have the bodies they had, but for `nist_ctc_04_asme1_rd`:
/// the solid of 517 faces and the sheet of its part are bodies 0 and 1, and its two
/// construction surfaces, which were 2 and 3, are none. Without `SCX_CORPUS_CACHE` (or the files) the
/// test says so and passes.
#[test]
fn the_nist_files_keep_their_bodies() {
    let Some(dir) = std::env::var_os("SCX_CORPUS_CACHE").map(std::path::PathBuf::from) else {
        eprintln!("SCX_CORPUS_CACHE not set: the NIST PMI files are not read");
        return;
    };
    let dir = dir.join("nist-pmi/NIST-PMI-STEP-Files");
    for (name, bodies, faces, items) in NIST {
        let folder = ["", "AP203 geometry only", "AP203 with PMI"].map(|f| dir.join(f));
        let file = folder.map(|f| f.join(format!("nist_{name}.stp")));
        let Some(file) = file.iter().find(|f| f.is_file()) else {
            eprintln!("no {name}: not read");
            continue;
        };
        let text = String::from_utf8_lossy(&std::fs::read(file).unwrap()).into_owned();
        let ex = parse(&text).unwrap().exchange;
        let got = read_in(&ex);
        assert_eq!(got.products.construction.len(), items, "{name}");
        assert!(got.products.construction.iter().all(|i| i.part == Some(0)));
        assert_eq!(got.bodies.len() + got.construction.len(), bodies, "{name}");
        let shells = got
            .bodies
            .iter()
            .chain(&got.construction)
            .flat_map(|b| &b.shells);
        assert_eq!(
            shells.map(|s| s.faces.len()).sum::<usize>(),
            faces,
            "{name}"
        );
        if name != "ctc_04_asme1_rd" {
            assert_eq!(got.construction, [], "{name}");
            continue;
        }
        assert_eq!(numbers(&got.bodies), [(24, 0), (14152, 1)]);
        assert_eq!(numbers(&got.construction), [(14574, 2), (14624, 3)]);
        assert_eq!(got.bodies[0].shells[0].faces.len(), 517);
        let got = imported(&ex);
        assert_eq!((got.built.len(), got.construction.len()), (2, 2));
    }
}
