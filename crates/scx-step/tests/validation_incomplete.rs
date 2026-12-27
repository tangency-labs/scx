// Written for solidcorex. Apache-2.0.
//! Values of what is not all there ([`scx_step::validation::compare`]): a part whose shape has
//! something that did not read, or that a limit left out, and an assembly whose uses are not all
//! in the product tree. What is there is not the total the file states, so neither a match nor a
//! difference says anything: the value is not checked, with the reason.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use std::fmt::Write as _;

use scx_step::UseFault;
use scx_step::validation::{Answer, Kind, On, Outcome, PartItem, Report, Unchecked, Value, Why};
use scx_step::write::{Body, Child, Part, WriteOptions};

mod validation_files;

use validation_files::{at, block, file, open, sheet};

/// The outcome for the value of `kind` of `on` that the file states.
#[track_caller]
fn outcome(report: &Report, on: On, kind: Kind) -> Outcome {
    let of: Vec<Outcome> = report
        .answers
        .iter()
        .filter(|a| a.on == on && a.kind == kind)
        .map(|a| a.outcome)
        .collect();
    let [only] = of[..] else {
        panic!("{on:?} {kind:?}: {report:#?}")
    };
    only
}

/// `text` with `entities` at its end.
fn and(text: &str, entities: &str) -> String {
    let end = text.rfind("ENDSEC;").unwrap();
    format!("{}{entities}{}", &text[..end], &text[end..])
}

/// The number of the entity that `text` has once and whose text starts with `start`.
#[track_caller]
fn id(text: &str, start: &str) -> u64 {
    let lines: Vec<&str> = text.lines().filter(|l| l.contains(start)).collect();
    let [line] = lines[..] else {
        panic!("{start}: {lines:?}")
    };
    line[1..line.find('=').unwrap()].parse().unwrap()
}

/// `text` with item #`item` in the list of the one representation that has the solid.
fn listing(text: &str, item: u64) -> String {
    let solid = format!("#{}", id(text, "=MANIFOLD_SOLID_BREP("));
    let line = text
        .lines()
        .find(|l| l.contains("SHAPE_REPRESENTATION(") && l.contains(&solid))
        .unwrap();
    let more = line.replacen("),", &format!(",#{item}),"), 1);
    assert_ne!(line, more);
    text.replace(line, &more)
}

const fn not(why: Why) -> Outcome {
    Outcome::NotChecked { why }
}

/// A file of the part 'block', 10 x 20 x 30 mm, with a sheet of 4 x 5 mm where `open`, and the
/// values the writer states of it.
fn one(open: bool) -> String {
    let (body, open_body) = (
        block([10.0, 20.0, 30.0]),
        sheet(&at([0.0, 0.0, 50.0]), [4.0, 5.0]),
    );
    let mut bodies = vec![Body::new("block", &body)];
    if open {
        bodies.push(Body::new("sheet", &open_body));
    }
    let part = Part {
        name: "block",
        bodies,
        ..Part::default()
    };
    file(&[part], &WriteOptions::default())
}

/// The values the writer states of a part's solids.
const OF_SOLIDS: [Kind; 3] = [Kind::Volume, Kind::Area, Kind::Centre];
/// Those of its surface models.
const OF_SHEETS: [Kind; 2] = [Kind::SheetArea, Kind::SheetCentre];

/// `text` with item #9000 in the shape of its solid, and `entities`. Among these can be used: the
/// placement #9010, the point #9011, #9012 whose axis has no length, so that nothing is placed by
/// it, and the representations of a solid (#9020), of a surface model (#9021), of a placement
/// (#9022) and of a mesh (#9023).
fn lacking(text: &str, entities: &str) -> String {
    let solid = id(text, "=MANIFOLD_SOLID_BREP(");
    let context = id(text, "GEOMETRIC_REPRESENTATION_CONTEXT");
    let face = id(text, "=CLOSED_SHELL(");
    and(
        &listing(text, 9000),
        &format!(
            "{entities}#9010=AXIS2_PLACEMENT_3D('',#9011,$,$);\n#9011=CARTESIAN_POINT('',(0.,0.,0.));\n\
             #9012=AXIS2_PLACEMENT_3D('',#9011,#9013,#9013);\n#9013=DIRECTION('',(0.,0.,1.));\n\
             #9020=SHAPE_REPRESENTATION('',(#{solid}),#{context});\n\
             #9021=SHAPE_REPRESENTATION('',(#9024),#{context});\n\
             #9022=SHAPE_REPRESENTATION('',(#9010),#{context});\n\
             #9023=TESSELLATED_SHAPE_REPRESENTATION('',(#9025),#{context});\n\
             #9024=SHELL_BASED_SURFACE_MODEL('',(#{face}));\n\
             #9025=TESSELLATED_CURVE_SET('',#9026,((1,2)));\n\
             #9026=COORDINATES_LIST('',2,((0.,0.,0.),(1.,0.,0.)));\n"
        ),
    )
}

/// The outcomes of the values `kinds` of the one part of `text`.
#[track_caller]
fn of_part<const N: usize>(text: &str, kinds: [Kind; N]) -> [Outcome; N] {
    let part = On::Part(id(text, "=PRODUCT_DEFINITION("));
    let report = open(text).compare();
    kinds.map(|kind| outcome(&report, part, kind))
}

/// The outcome of `kind` of the part, or first use of one, that is named `name`.
#[track_caller]
fn named(report: &Report, name: &str, kind: Kind) -> Outcome {
    let of = |a: &&Answer| &*a.name == name && a.kind == kind;
    report.answers.iter().find(of).unwrap().outcome
}

/// The mapped item #9000 of representation #`of`, at `target`.
fn mapped(of: u64, target: u64) -> String {
    format!("#9000=MAPPED_ITEM('',#9001,#{target});\n#9001=REPRESENTATION_MAP(#9010,#{of});\n")
}

/// A mapped item whose target is a point does not read, so its copy of the block is missing:
/// whether the file states the volume of one block or of two, the one that is there is not all.
/// The same where the copy has no finite place, and where the file does not have the map, so that
/// the copy may be of anything.
#[test]
fn a_part_that_lacks_an_item_has_its_values_unchecked() {
    let text = one(false);
    let report = open(&text).compare();
    assert_eq!(report.outcome(), Outcome::Matches, "{report:#?}");
    let twice = text.replacen("VOLUME_MEASURE(6000.", "VOLUME_MEASURE(12000.", 1);
    assert_ne!(text, twice);
    let left_out = not(Why::LeftOut { item: 9000 });
    let nothing = "#9000=MAPPED_ITEM('',#9999,#9010);\n";
    for lacks in [&mapped(9020, 9011), &mapped(9020, 9012), nothing] {
        for text in [&text, &twice] {
            let text = lacking(text, lacks);
            assert_eq!(of_part(&text, OF_SOLIDS), [left_out; 3], "{lacks}");
            assert_eq!(of_part(&text, [Kind::BoundingBox]), [left_out], "{lacks}");
        }
    }
    // The same where nothing else is read of the part.
    let (text, _) = without(
        &lacking(&text, &mapped(9020, 9011)),
        "=MANIFOLD_SOLID_BREP(",
    );
    assert_eq!(of_part(&text, OF_SOLIDS), [left_out; 3]);
    assert_eq!(of_part(&text, [Kind::BoundingBox]), [left_out]);
}

/// A tree that is skipped leaves its part without a body: whether the file states the volume of the
/// block that is there or of both, nothing is said of it. One that is read is part of the total.
#[test]
fn a_part_that_lacks_the_solid_of_a_tree_has_its_values_unchecked() {
    let text = one(false);
    let of = |volume: &str| {
        let stated = text.replacen(
            "VOLUME_MEASURE(6000.",
            &format!("VOLUME_MEASURE({volume}"),
            1,
        );
        assert!(stated.contains(&format!("VOLUME_MEASURE({volume}")));
        stated
    };
    let (other, sphere) = (
        "#9031=ELLIPSOID('',#9010,1.,2.,3.);\n",
        "#9032=SPHERE('',1.,#9011);\n",
    );
    let left_out = not(Why::Bodies {
        why: Unchecked::NotImported,
        item: 9000,
    });
    for tree in [
        format!("#9000=CSG_SOLID('',#9031);\n{other}"),
        format!(
            "#9000=CSG_SOLID('',#9030);\n#9030=BOOLEAN_RESULT('',.UNION.,#9032,#9031);\n{other}{sphere}"
        ),
    ] {
        for volume in ["6000.", "7000."] {
            let text = lacking(&of(volume), &tree);
            assert_eq!(of_part(&text, [Kind::Volume]), [left_out], "{tree}");
        }
    }
    let tree = "#9000=CSG_SOLID('',#9030);\n#9030=BLOCK('',#9010,10.,10.,10.);\n";
    let got = of_part(&lacking(&of("7000."), tree), [Kind::Volume]);
    assert_eq!(got, [Outcome::Matches]);
    let got = of_part(&lacking(&of("6000."), tree), [Kind::Volume]);
    assert!(matches!(got, [Outcome::Differs { .. }]), "{got:?}");
}

/// So does one that a mapped item copies into the part, for a caller that lists the copies among the
/// part's bodies, as [`PartBodies::items`] asks: here a tree with an operation that is skipped for
/// one operand, and the same with one that is read, a block of 10 less a corner of 5.
#[test]
fn a_part_that_lacks_a_mapped_copy_of_a_tree_has_its_values_unchecked() {
    let of = |operand: &str, stated: &str| {
        let text = one(false).replacen("VOLUME_MEASURE(6000.", stated, 1);
        assert!(text.contains(stated));
        let context = id(&text, "GEOMETRIC_REPRESENTATION_CONTEXT");
        let tree = format!(
            "{}#9040=SHAPE_REPRESENTATION('',(#9041),#{context});\n#9041=CSG_SOLID('',#9042);\n\
             #9042=BOOLEAN_RESULT('',.DIFFERENCE.,#9043,#9044);\n\
             #9043=BLOCK('',#9010,10.,10.,10.);\n#9044={operand};\n",
            mapped(9040, 9010)
        );
        let mut read = open(&lacking(&text, &tree));
        let (built, tree) = (&read.import.built, &read.import.read.products);
        let copies = tree.placed.iter().filter(|p| !p.mapped_by.is_empty());
        let mut there = 0;
        for p in copies {
            let body = built.iter().position(|b| b.entity == p.body);
            let item = p.body;
            read.parts[p.instance].items.push(PartItem { item, body });
            there += 1;
        }
        assert_eq!(there, 1);
        let skipped: Vec<_> = read.import.read.skipped.iter().map(|s| s.entity).collect();
        let part = On::Part(id(&text, "=PRODUCT_DEFINITION("));
        (skipped, outcome(&read.compare(), part, Kind::Volume))
    };
    let not_there = not(Why::Bodies {
        why: Unchecked::NotImported,
        item: 9041,
    });
    // The volume of the block that is there, and that of both.
    let (own, both) = ("VOLUME_MEASURE(6000.", "VOLUME_MEASURE(6875.");
    for stated in [own, both] {
        let got = of("ELLIPSOID('',#9010,1.,2.,3.)", stated);
        assert_eq!(got, (vec![9041], not_there), "{stated}");
    }
    let corner = "BLOCK('',#9010,5.,5.,5.)";
    assert_eq!(of(corner, both), (vec![], Outcome::Matches));
    let (skipped, got) = of(corner, own);
    assert!(
        skipped.is_empty() && matches!(got, Outcome::Differs { .. }),
        "{got:?}"
    );
}

/// An item the file does not have may have been anything. A value that is that of the bodies read
/// says that none of them is gone, and is compared as it was; one that is not may be right.
#[test]
fn a_part_that_lists_what_is_not_in_the_file_has_no_value_that_differs() {
    let gone = not(Why::Dangling { item: 9000 });
    let text = lacking(&one(true), "");
    assert_eq!(of_part(&text, OF_SOLIDS), [Outcome::Matches; 3]);
    assert_eq!(of_part(&text, OF_SHEETS), [Outcome::Matches; 2]);
    assert_eq!(of_part(&text, [Kind::BoundingBox]), [Outcome::Matches]);
    let twice = text.replacen("VOLUME_MEASURE(6000.", "VOLUME_MEASURE(12000.", 1);
    assert_eq!(of_part(&twice, [Kind::Volume]), [gone]);
}

/// `text` without its entity `gone`, and the reason a value has that lacks it.
fn without(text: &str, gone: &str) -> (String, Outcome) {
    let item = id(text, gone);
    let start = format!("#{item}=");
    let lines: Vec<&str> = text.lines().filter(|l| !l.starts_with(&start)).collect();
    (lines.join("\n"), not(Why::Dangling { item }))
}

/// The surface model of a part gone from the file, its box is one of less; its solid is all
/// there. One solid of two gone, the values of both are not said to differ, nor is the centre of
/// the part where it is placed.
#[test]
fn a_part_whose_body_is_not_in_the_file_has_no_value_that_differs() {
    let (text, gone) = without(&one(true), "=SHELL_BASED_SURFACE_MODEL(");
    assert_eq!(of_part(&text, OF_SOLIDS), [Outcome::Matches; 3]);
    assert_eq!(of_part(&text, OF_SHEETS), [not(Why::NoBodies); 2]);
    assert_eq!(of_part(&text, [Kind::BoundingBox]), [gone]);

    let (small, large) = (block([1.0; 3]), block([2.0; 3]));
    let parts = [
        Part {
            name: "pair",
            bodies: vec![Body::new("one", &small), Body::new("two", &large)],
            ..Part::default()
        },
        Part {
            name: "top",
            children: vec![Child {
                name: "use",
                ..Child::new(0, at([5.0, 0.0, 0.0]))
            }],
            ..Part::default()
        },
    ];
    let (text, gone) = without(
        &file(&parts, &WriteOptions::default()),
        "=MANIFOLD_SOLID_BREP('two'",
    );
    let report = open(&text).compare();
    for kind in OF_SOLIDS {
        assert_eq!(named(&report, "pair", kind), gone, "{kind:?}");
    }
    assert_eq!(named(&report, "use", Kind::Centre), gone);
}

/// What is left out has no body, as far as the file says, or none of the kind the value is of: the
/// value is compared as it was. A copy that is read is no reason either.
#[test]
fn a_part_that_lacks_nothing_of_a_value_is_compared() {
    let text = one(true);
    let (right, left_out) = (Outcome::Matches, not(Why::LeftOut { item: 9000 }));
    for of in [9022, 9023] {
        for target in [9011, 9012] {
            let text = lacking(&text, &mapped(of, target));
            assert_eq!(of_part(&text, OF_SOLIDS), [right; 3], "{of}");
            assert_eq!(of_part(&text, OF_SHEETS), [right; 2], "{of}");
            assert_eq!(of_part(&text, [Kind::BoundingBox]), [right], "{of}");
        }
    }
    let text = |of| lacking(&text, &mapped(of, 9011));
    assert_eq!(of_part(&text(9021), OF_SOLIDS), [right; 3]);
    assert_eq!(of_part(&text(9021), OF_SHEETS), [left_out; 2]);
    assert_eq!(of_part(&text(9021), [Kind::BoundingBox]), [left_out]);
    assert_eq!(of_part(&text(9020), OF_SOLIDS), [left_out; 3]);
    assert_eq!(of_part(&text(9020), OF_SHEETS), [right; 2]);
}

/// Representations that copy each other in a ring, one of them the solid too, bring it to the item
/// left out that copies any of them; a ring of placements brings nothing. What an alternative of
/// the part lacks says nothing of its main shape.
#[test]
fn a_ring_of_copies_brings_what_one_of_them_has() {
    let text = one(false);
    let context = id(&text, "GEOMETRIC_REPRESENTATION_CONTEXT");
    let ring = |last: u64| {
        let copy = |at: u64, of: u64, also: u64| {
            format!(
                "#{at}=SHAPE_REPRESENTATION('',(#{},#{also}),#{context});\n\
                 #{}=MAPPED_ITEM('',#{},#9010);\n#{}=REPRESENTATION_MAP(#9010,#{of});\n",
                at + 1,
                at + 1,
                at + 2,
                at + 2,
            )
        };
        mapped(9100, 9011)
            + &copy(9100, 9110, 9010)
            + &copy(9110, 9120, 9010)
            + &copy(9120, 9100, last)
    };
    let solid = id(&text, "=MANIFOLD_SOLID_BREP(");
    let left_out = not(Why::LeftOut { item: 9000 });
    let with = |last| of_part(&lacking(&text, &ring(last)), OF_SOLIDS);
    assert_eq!(with(solid), [left_out; 3]);
    assert_eq!(with(9010), [Outcome::Matches; 3]);

    let shape = id(&text, "=PRODUCT_DEFINITION_SHAPE(");
    let alternative = format!(
        "#9200=SHAPE_REPRESENTATION('LOD',(#9000,#9999),#{context});\n\
         #9201=SHAPE_DEFINITION_REPRESENTATION(#{shape},#9200);\n\
         #9202=NAME_ATTRIBUTE('alternative shape representation',#9201);\n\
         #9010=AXIS2_PLACEMENT_3D('',#9011,$,$);\n#9011=CARTESIAN_POINT('',(0.,0.,0.));\n\
         #9020=SHAPE_REPRESENTATION('',(#{solid}),#{context});\n"
    );
    let twice = text.replacen("VOLUME_MEASURE(6000.", "VOLUME_MEASURE(12000.", 1);
    let of = |text: &str| {
        of_part(
            &and(text, &(alternative.clone() + &mapped(9020, 9011))),
            OF_SOLIDS,
        )
    };
    assert_eq!(of(&text), [Outcome::Matches; 3]);
    assert!(matches!(of(&twice)[0], Outcome::Differs { .. }));
}

/// The only body of a part gone from the file, the part has none to have a value: no limit ended
/// anything, and nothing differs.
#[test]
fn a_part_whose_only_body_is_not_in_the_file_has_none() {
    let (text, _) = without(&one(false), "=MANIFOLD_SOLID_BREP(");
    assert_eq!(of_part(&text, OF_SOLIDS), [not(Why::NoBodies); 3]);
    assert_eq!(of_part(&text, [Kind::BoundingBox]), [not(Why::NoBodies)]);
}

/// What only construction geometry leads to is no body of the part: a sketch that lacks a copy of
/// the solid, or lists what is not in the file, takes nothing from the part's values. What
/// the shape's own items copy is the part's, though, also where that is a sketch.
#[test]
fn what_a_sketch_lacks_is_not_missing_from_its_part() {
    let text = one(false);
    let solid = id(&text, "=MANIFOLD_SOLID_BREP(");
    let context = id(&text, "GEOMETRIC_REPRESENTATION_CONTEXT");
    let shape = id(&text, "=ADVANCED_BREP_SHAPE_REPRESENTATION(");
    let sketch = |items: &str| {
        format!(
            "#9030=CONSTRUCTIVE_GEOMETRY_REPRESENTATION('',({items}),#{context});\n\
             #9031=CONSTRUCTIVE_GEOMETRY_REPRESENTATION_RELATIONSHIP('','',#{shape},#9030);\n"
        )
    };
    // The item left out copies the solid; #9000, which the shape lists, is a placement.
    let copy = "#9040=MAPPED_ITEM('',#9001,#9011);\n#9001=REPRESENTATION_MAP(#9010,#9020);\n";
    let placement = "#9000=AXIS2_PLACEMENT_3D('',#9011,$,$);\n";
    for items in ["#9040", "#9040,#9999"] {
        let text = lacking(&text, &format!("{placement}{copy}{}", sketch(items)));
        assert_eq!(of_part(&text, OF_SOLIDS), [Outcome::Matches; 3], "{items}");
    }
    let of_sketch = mapped(9030, 9011) + &sketch(&format!("#{solid}"));
    let text_of = lacking(&text, &of_sketch);
    let left_out = not(Why::LeftOut { item: 9000 });
    assert_eq!(of_part(&text_of, OF_SOLIDS), [left_out; 3]);
}

/// Copies of copies are followed 32 deep. The solid 33 deep is left out by the item that has it,
/// and nothing is where the 33rd is a copy of a placement alone.
#[test]
fn a_copy_too_deep_leaves_the_values_of_its_part_unchecked() {
    let text = one(false);
    let context = id(&text, "GEOMETRIC_REPRESENTATION_CONTEXT");
    let chain = |last: u64| {
        let mut data = mapped(9100, 9010);
        for k in 1..33 {
            let (at, next) = (
                9100 + 3 * (k - 1),
                if k == 32 { last } else { 9100 + 3 * k },
            );
            writeln!(
                data,
                "#{at}=SHAPE_REPRESENTATION('',(#{}),#{context});\n\
                 #{}=MAPPED_ITEM('',#{},#9010);\n#{}=REPRESENTATION_MAP(#9010,#{next});",
                at + 1,
                at + 1,
                at + 2,
                at + 2,
            )
            .unwrap();
        }
        lacking(&text, &data)
    };
    let last = 9100 + 3 * 31 + 1;
    let left_out = not(Why::LeftOut { item: last });
    assert_eq!(of_part(&chain(9020), OF_SOLIDS), [left_out; 3]);
    assert_eq!(of_part(&chain(9022), OF_SOLIDS), [Outcome::Matches; 3]);
}

/// 10,000 bodies are placed. A block used 9,999 times leaves room for one of the two solids of the
/// part after it, and one used 10,000 times for none: its values are not checked. Those of the
/// block are, which has its solid where it is first used.
#[test]
fn a_part_with_bodies_past_the_limit_has_its_values_unchecked() {
    let (small, large) = (block([1.0; 3]), block([2.0; 3]));
    let part = |name, bodies: &[&'static str]| {
        let of =
            |&name: &&'static str| Body::new(name, if name == "one" { &small } else { &large });
        Part {
            name,
            bodies: bodies.iter().map(of).collect(),
            ..Part::default()
        }
    };
    let child = |part, name| Child {
        name,
        ..Child::new(part, at([0.0; 3]))
    };
    for (uses, pair) in [
        (9_998, Outcome::Matches),
        (9_999, not(Why::TooMany)),
        (10_000, not(Why::TooMany)),
    ] {
        let mut children = vec![child(0, "use"); uses];
        children.push(child(1, "last"));
        let parts = [
            part("block", &["one"]),
            part("pair", &["one", "two"]),
            Part {
                name: "top",
                children,
                ..Part::default()
            },
        ];
        let text = file(&parts, &WriteOptions::default());
        let report = open(&text).compare();
        for kind in OF_SOLIDS {
            assert_eq!(named(&report, "block", kind), Outcome::Matches);
            assert_eq!(named(&report, "pair", kind), pair, "{uses} {kind:?}");
        }
        assert_eq!(named(&report, "last", Kind::Centre), pair, "{uses}");
    }
}

/// The start of a file of assemblies with no geometry; #5 is a context in millimetres.
const START: &str = "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\n\
    FILE_NAME('t','',(''),(''),'','','');\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN'));\nENDSEC;\nDATA;\n\
    #1=( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.) );\n\
    #5=( GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNIT_ASSIGNED_CONTEXT((#1)) REPRESENTATION_CONTEXT('','3D') );\n\
    #6=AXIS2_PLACEMENT_3D('',#7,$,$);\n#7=CARTESIAN_POINT('',(0.,0.,0.));\n";

/// The definition of part `k`, which has no geometry.
const fn definition(k: u64) -> u64 {
    1000 * (k + 1)
}

/// Part `k`, which places the parts `children`, each at the origin, and states `stated` children.
fn assembly(k: u64, children: &[u64], stated: Option<usize>) -> String {
    let d = definition(k);
    let mut out = format!(
        "#{}=PRODUCT('p{k}','p{k}','',());\n#{}=PRODUCT_DEFINITION_FORMATION('','',#{});\n\
         #{d}=PRODUCT_DEFINITION('design','',#{},$);\n#{}=PRODUCT_DEFINITION_SHAPE('','',#{d});\n\
         #{}=SHAPE_REPRESENTATION('',(#6),#5);\n#{}=SHAPE_DEFINITION_REPRESENTATION(#{},#{});\n",
        d + 1,
        d + 2,
        d + 1,
        d + 2,
        d + 3,
        d + 4,
        d + 5,
        d + 3,
        d + 4,
    );
    for (n, &child) in (d + 100..).step_by(10).zip(children) {
        let c = definition(child);
        writeln!(
            out,
            "#{n}=NEXT_ASSEMBLY_USAGE_OCCURRENCE('{n}','','',#{d},#{c},$);\n\
             #{}=PRODUCT_DEFINITION_SHAPE('','',#{n});\n\
             #{}=CONTEXT_DEPENDENT_SHAPE_REPRESENTATION(#{},#{});\n\
             #{}=( REPRESENTATION_RELATIONSHIP('','',#{},#{}) REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION(#{}) SHAPE_REPRESENTATION_RELATIONSHIP() );\n\
             #{}=ITEM_DEFINED_TRANSFORMATION('','',#6,#6);",
            n + 1,
            n + 2,
            n + 3,
            n + 1,
            n + 3,
            c + 4,
            d + 4,
            n + 4,
            n + 4,
        )
        .unwrap();
    }
    if let Some(stated) = stated {
        writeln!(
            out,
            "#{}=PROPERTY_DEFINITION('assembly validation property','',#{d});\n\
             #{}=REPRESENTATION('number of children',(#{}),#5);\n\
             #{}=INTEGER_REPRESENTATION_ITEM('number of children',{stated}.);\n\
             #{}=PROPERTY_DEFINITION_REPRESENTATION(#{},#{});",
            d + 10,
            d + 11,
            d + 12,
            d + 12,
            d + 13,
            d + 10,
            d + 11,
        )
        .unwrap();
    }
    out
}

/// The outcomes for the number of children of the parts `of`, in the file of `parts`.
fn children<const N: usize>(parts: &[String], of: [u64; N]) -> [Outcome; N] {
    let text = format!("{START}{}ENDSEC;\nEND-ISO-10303-21;\n", parts.concat());
    let report = open(&text).compare();
    of.map(|k| outcome(&report, On::Part(definition(k)), Kind::Children))
}

const fn differs(stated: u64, found: u64) -> Outcome {
    Outcome::Differs {
        stated: Value::Count(stated),
        found: Value::Count(found),
    }
}

/// Part 0 places part 1, which places part 2 and part 3, which places part 1 again and part 2.
/// That use of part 1 in itself is not in the tree, so part 3 has one child there and two in the
/// file. Part 1 has both of its own there, and not the three the file states.
#[test]
fn an_assembly_with_a_use_in_itself_has_its_children_unchecked() {
    let parts = [
        assembly(0, &[1], Some(1)),
        assembly(1, &[2, 3], Some(3)),
        assembly(2, &[], None),
        assembly(3, &[1, 2], Some(2)),
    ];
    let left_out = Why::UseLeftOut {
        occurrence: definition(3) + 100,
        why: UseFault::Cyclic,
    };
    assert_eq!(
        children(&parts, [0, 1, 3]),
        [Outcome::Matches, differs(3, 2), not(left_out)]
    );
}

/// Forty parts, each placed in the one before. The tree goes 32 below the first.
#[test]
fn an_assembly_with_uses_too_deep_has_its_children_unchecked() {
    let mut parts: Vec<String> = (0..39).map(|k| assembly(k, &[k + 1], Some(1))).collect();
    parts.push(assembly(39, &[], None));
    let left_out = Why::UseLeftOut {
        occurrence: definition(32) + 100,
        why: UseFault::TooDeep,
    };
    assert_eq!(
        children(&parts, [31, 32, 33]),
        [Outcome::Matches, not(left_out), not(Why::NotRead)]
    );
    // A wrong count is said to differ to the last level that is all there, and no further.
    for (k, was) in [
        (31, differs(2, 1)),
        (32, not(left_out)),
        (33, not(Why::NotRead)),
    ] {
        let mut parts = parts.clone();
        parts[k] = assembly(k as u64, &[k as u64 + 1], Some(2));
        assert_eq!(children(&parts, [k as u64]), [was], "{k}");
    }
}

/// Part 0 places part 1 and part 18. Parts 1 to 17 each place the next twice, so that the tree
/// would have 2^18 instances: it ends at 100,000, before part 0's second child.
#[test]
fn an_assembly_the_tree_ends_in_has_its_children_unchecked() {
    let mut parts = vec![assembly(0, &[1, 18], Some(2))];
    parts.extend((1..18).map(|k| assembly(k, &[k + 1; 2], Some(2))));
    parts.push(assembly(18, &[], None));
    let left_out = Why::UseLeftOut {
        occurrence: definition(0) + 110,
        why: UseFault::TooMany,
    };
    assert_eq!(children(&parts, [0, 17]), [not(left_out), Outcome::Matches]);
}

/// The centre of what is placed is that of all of it. The row 'outer' has a block beside the
/// assembly 'inner', which places a block of its own. Where 'inner' places 'outer' too, what is in
/// either is not all in the tree. Where it places a part that has no body and places itself,
/// nothing with a body is missing.
#[test]
fn a_placed_assembly_with_a_use_in_itself_has_its_values_unchecked() {
    let body = block([10.0, 20.0, 30.0]);
    let child = |part, name| Child {
        name,
        ..Child::new(part, at([100.0, 0.0, 0.0]))
    };
    let assembly = |name, children| Part {
        name,
        children,
        ..Part::default()
    };
    let parts = [
        Part {
            name: "block",
            bodies: vec![Body::new("block", &body)],
            ..Part::default()
        },
        assembly("inner", vec![child(0, "own")]),
        assembly("outer", vec![child(1, "in"), child(0, "lone")]),
        assembly("top", vec![child(2, "out")]),
    ];
    let text = file(&parts, &WriteOptions::default());
    assert_eq!(open(&text).compare().outcome(), Outcome::Matches);
    let [[inside, outer, inner], [lone, ..], [own, ..], [out, ..]] =
        ["in", "lone", "own", "out"].map(|name| used(&text, name));
    let centres = |entities: &str| {
        let report = open(&and(&text, entities)).compare();
        [lone, own, inside, out].map(|o| outcome(&report, On::Occurrence(o), Kind::Centre))
    };
    let right = Outcome::Matches;
    let left_out = not(Why::UseLeftOut {
        occurrence: 90000,
        why: UseFault::Cyclic,
    });
    let used = format!("#90000=NEXT_ASSEMBLY_USAGE_OCCURRENCE('','','',#{inner},#{outer},$);\n");
    assert_eq!(centres(&used), [right, right, left_out, left_out]);
    let bodiless = format!(
        "#90000=NEXT_ASSEMBLY_USAGE_OCCURRENCE('','','',#90003,#90003,$);\n\
         #90001=PRODUCT('frame','frame','',());\n\
         #90002=PRODUCT_DEFINITION_FORMATION('','',#90001);\n\
         #90003=PRODUCT_DEFINITION('design','',#90002,$);\n\
         #90004=NEXT_ASSEMBLY_USAGE_OCCURRENCE('','','',#{inner},#90003,$);\n"
    );
    assert_eq!(centres(&bodiless), [right; 4]);
    // A use beside that one that did not read, of a part the file does not have, may have a body.
    let unread = "#90005=NEXT_ASSEMBLY_USAGE_OCCURRENCE('','','',#90003,#99999,$);\n";
    let incomplete = not(Why::Incomplete { definition: 90003 });
    assert_eq!(
        centres(&(bodiless + unread)),
        [right, right, incomplete, incomplete]
    );
}

/// The numbers of the use named `name`, of the assembly it is in and of the part it places.
fn used(text: &str, name: &str) -> [u64; 3] {
    let start = format!("=NEXT_ASSEMBLY_USAGE_OCCURRENCE('{name}");
    let line = text.lines().find(|l| l.contains(&start)).unwrap();
    let ids: Vec<u64> = line
        .split('#')
        .skip(1)
        .map(|t| t[..t.find(|c: char| !c.is_ascii_digit()).unwrap()].parse())
        .collect::<Result<_, _>>()
        .unwrap();
    ids[..3].try_into().unwrap()
}

/// What an alternative of a part has is in no total. A frame used in itself has a sheet in its
/// main shape, and the solid only in an alternative, which a relationship may say is the same
/// shape: the use left out is one of a sheet, and the solids of the assembly the frame is in are
/// all there. With the solid in the main shape they are not.
#[test]
fn a_use_left_out_brings_what_its_main_shape_has() {
    let body = block([10.0, 20.0, 30.0]);
    let assembly = |name, part, used| Part {
        name,
        children: vec![Child {
            name: used,
            ..Child::new(part, at([100.0, 0.0, 0.0]))
        }],
        ..Part::default()
    };
    let parts = [
        Part {
            name: "block",
            bodies: vec![Body::new("block", &body)],
            ..Part::default()
        },
        assembly("inner", 0, "own"),
        assembly("top", 1, "in"),
    ];
    let text = file(&parts, &WriteOptions::default());
    let [inside, _, inner] = used(&text, "in");
    let solid = id(&text, "=MANIFOLD_SOLID_BREP(");
    let shell = id(&text, "=CLOSED_SHELL(");
    let context = text
        .lines()
        .find(|l| l.contains("GEOMETRIC_REPRESENTATION_CONTEXT"));
    let context = &context.unwrap()[..context.unwrap().find('=').unwrap()];
    let frame = format!(
        "#90000=NEXT_ASSEMBLY_USAGE_OCCURRENCE('','','',#90003,#90003,$);\n\
         #90001=PRODUCT('frame','frame','',());\n\
         #90002=PRODUCT_DEFINITION_FORMATION('','',#90001);\n\
         #90003=PRODUCT_DEFINITION('design','',#90002,$);\n\
         #90004=NEXT_ASSEMBLY_USAGE_OCCURRENCE('','','',#{inner},#90003,$);\n\
         #90005=PRODUCT_DEFINITION_SHAPE('','',#90003);\n\
         #90010=SHAPE_REPRESENTATION('',(#90011),{context});\n\
         #90011=SHELL_BASED_SURFACE_MODEL('',(#{shell}));\n\
         #90012=SHAPE_DEFINITION_REPRESENTATION(#90005,#90010);\n\
         #90020=SHAPE_REPRESENTATION('LOD',(#{solid}),{context});\n\
         #90022=SHAPE_DEFINITION_REPRESENTATION(#90005,#90020);\n"
    );
    let alternative = "#90023=NAME_ATTRIBUTE('alternative shape representation',#90022);\n";
    let related = "#90024=SHAPE_REPRESENTATION_RELATIONSHIP('','',#90010,#90020);\n";
    // The centre of the solids `inner` places, and the uses that lack a solid and a sheet.
    let of = |entities: &str| {
        let o = open(&and(&text, &(frame.clone() + entities)));
        let [lacking] = o.import.read.products.lacking_uses[..] else {
            panic!("{:?}", o.import.read.products.lacking_uses)
        };
        let lacks = [lacking.solids, lacking.sheets].map(|l| l.map(|l| l.occurrence));
        let centre = outcome(&o.compare(), On::Occurrence(inside), Kind::Centre);
        (centre, lacks)
    };
    let all_there = (Outcome::Matches, [None, Some(90000)]);
    assert_eq!(of(alternative), all_there);
    assert_eq!(of(&(alternative.to_owned() + related)), all_there);
    let left_out = not(Why::UseLeftOut {
        occurrence: 90000,
        why: UseFault::Cyclic,
    });
    for main in ["", related] {
        assert_eq!(of(main), (left_out, [Some(90000); 2]));
    }
}

/// A part that places nothing but itself, once more, is an assembly in the file, though the tree
/// has nothing in it: whether its volume is of its own body alone is not said.
#[test]
fn an_assembly_with_nothing_in_the_tree_is_an_assembly() {
    let text = one(false);
    let part = id(&text, "=PRODUCT_DEFINITION(");
    // A part above it, for it to be reached.
    let text = and(
        &text,
        &format!(
            "#90000=NEXT_ASSEMBLY_USAGE_OCCURRENCE('','','',#{part},#{part},$);\n\
             #90001=PRODUCT('top','top','',());\n\
             #90002=PRODUCT_DEFINITION_FORMATION('','',#90001);\n\
             #90003=PRODUCT_DEFINITION('design','',#90002,$);\n\
             #90004=NEXT_ASSEMBLY_USAGE_OCCURRENCE('','','',#90003,#{part},$);\n"
        ),
    );
    let report = open(&text).compare();
    for kind in OF_SOLIDS {
        let outcome = outcome(&report, On::Part(part), kind);
        assert_eq!(outcome, not(Why::Assembly), "{kind:?}");
    }
}
