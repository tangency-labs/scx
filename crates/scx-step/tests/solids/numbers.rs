// Written for solidcorex. Apache-2.0.
//! The numbers of solids by construction and of the bodies beside them, which what was saved of a
//! file names them by. By the rule of 0.8.0 a kind of body that came to be read later changes none
//! of the others; by the file's lists each has its place there.

use scx_step::Numbering;

use super::*;

/// The square 10 x 10 at z = 0 as the `FACE_BASED_SURFACE_MODEL` #200.
const SHEET: &str = "#200=FACE_BASED_SURFACE_MODEL('sheet',(#201));
#201=CONNECTED_FACE_SET('',(#202));
#202=FACE_SURFACE('',(#203),#204,.T.);
#203=FACE_OUTER_BOUND('',#205,.T.);
#204=PLANE('',#206);
#205=POLY_LOOP('',(#207,#208,#209,#210));
#206=AXIS2_PLACEMENT_3D('',#207,$,$);
#207=CARTESIAN_POINT('',(0.,0.,0.));
#208=CARTESIAN_POINT('',(10.,0.,0.));
#209=CARTESIAN_POINT('',(10.,10.,0.));
#210=CARTESIAN_POINT('',(0.,10.,0.));
";

/// The block #40.
const BLOCK: &str = "#40=BLOCK('block',#30,1.,2.,3.);\n";

/// The tree #500 of one block.
const TREE: &str = "#500=CSG_SOLID('tree',#501);\n#501=BLOCK('',#30,1.,2.,3.);\n";

/// Bodies, by name or entity, each with a number.
type Numbered<T> = Vec<(T, usize)>;

/// The import of `text` by the numbers of 0.8.0, whose rule these tests are of, after it is seen
/// that by the file's lists each body has its place in `listed`.
#[track_caller]
fn as_0_8(text: &str, listed: &[u64]) -> Import {
    let now = read(text);
    let all: Vec<_> = now.built.iter().map(|b| (b.entity, b.number)).collect();
    let want: Vec<_> = listed.iter().copied().zip(0..).collect();
    assert_eq!(all, want);
    let old = ReadOptions::default().numbering_by(Numbering::V0_8);
    run(|cx| import(&exchange(text), &old, cx)).unwrap()
}

/// The entities `items` names, in its order.
fn ids(items: &str) -> Vec<u64> {
    let each = items.split(',').map(|i| i.trim_start_matches('#').parse());
    each.collect::<Result<_, _>>().unwrap()
}

/// The bodies of `got` with their numbers, and the bodies placed by the numbers of the places.
fn numbers(got: &Import) -> (Numbered<&str>, Numbered<u64>) {
    let bodies = got.built.iter().map(|b| (&b.name[..], b.number)).collect();
    let tree = &got.read.products;
    let all = tree.placed.iter().chain(&tree.alternatives);
    let mut placed: Vec<_> = all.map(|p| (p.body, p.number)).collect();
    placed.sort_by_key(|(_, number)| *number);
    (bodies, placed)
}

/// A surface model of faces was read before a solid by construction was: it keeps the number it
/// had, of the body and of each of its places, wherever the file lists the solid.
#[test]
fn a_face_based_surface_model_keeps_its_numbers() {
    let records = format!("{}{BLOCK}{SHEET}", PLAIN.records());
    for items in ["#40,#200", "#200,#40"] {
        let alone = as_0_8(&part(Unit::Mm, items, &records), &ids(items));
        let (bodies, placed) = numbers(&alone);
        assert_eq!(bodies, [("sheet", 0), ("block", 1)], "{items}");
        assert_eq!(placed, [(200, 0), (40, 1)], "{items}");
        let twice = as_0_8(
            &part(Unit::Mm, items, &format!("{records}{TWICE}")),
            &ids(items),
        );
        let (bodies, placed) = numbers(&twice);
        assert_eq!(bodies, [("sheet", 0), ("block", 1)], "{items}");
        assert_eq!(placed, [(200, 0), (200, 1), (40, 2), (40, 3)], "{items}");
    }
}

/// So does one of an alternative shape, which stands after those of the main shapes.
#[test]
fn a_face_based_surface_model_of_an_alternative_keeps_its_numbers() {
    let other = SHEET.replace("#2", "#3");
    let records = format!(
        "{}{BLOCK}{SHEET}{other}#400=SHAPE_REPRESENTATION('',(#401,#300),#14);
#401=BLOCK('other',#30,1.,1.,1.);
#402=PRODUCT_DEFINITION_SHAPE('','',#7);
#403=SHAPE_DEFINITION_REPRESENTATION(#402,#400);
#404=NAME_ATTRIBUTE('alternative shape representation',#403);",
        PLAIN.records()
    );
    let got = as_0_8(&part(Unit::Mm, "#40,#200", &records), &[40, 200, 401, 300]);
    let (bodies, placed) = numbers(&got);
    let names = [("sheet", 0), ("sheet", 1), ("block", 2), ("other", 3)];
    assert_eq!(bodies, names);
    assert_eq!(placed, [(200, 0), (300, 1), (40, 2), (401, 3)]);
}

/// The solid of a tree came to be read last: it is numbered after the others by construction, which
/// keep theirs, in each of its places too.
#[test]
fn a_tree_is_numbered_last() {
    let records = format!("{}{BLOCK}{SHEET}{TREE}", PLAIN.records());
    for items in ["#500,#40,#200", "#40,#500,#200", "#200,#40,#500"] {
        let twice = format!("{records}{TWICE}");
        let got = as_0_8(&part(Unit::Mm, items, &twice), &ids(items));
        let (bodies, placed) = numbers(&got);
        assert_eq!(bodies, [("sheet", 0), ("block", 1), ("tree", 2)], "{items}");
        let places = [(200, 0), (200, 1), (40, 2), (40, 3), (500, 4), (500, 5)];
        assert_eq!(placed, places, "{items}");
    }
}

/// The body of a tree with an operation came to be read after that of one that is a primitive alone,
/// and is numbered after it. A tree that was skipped had its places all the same: they are in the
/// file's order.
#[test]
fn a_tree_with_an_operation_is_numbered_after_those_without() {
    let operation = "#600=CSG_SOLID('cut',#601);
#601=BOOLEAN_RESULT('',.UNION.,#501,#602);
#602=SPHERE('',1.,#32);
";
    let records = format!("{}{BLOCK}{SHEET}{TREE}{operation}", PLAIN.records());
    let got = as_0_8(
        &part(Unit::Mm, "#600,#500,#40,#200", &records),
        &[600, 500, 40, 200],
    );
    let (bodies, placed) = numbers(&got);
    let names = [("sheet", 0), ("block", 1), ("tree", 2), ("cut", 3)];
    assert_eq!(bodies, names);
    assert_eq!(placed, [(200, 0), (40, 1), (600, 2), (500, 3)]);
}

/// The copy of a solid came to be read last of all: it is numbered after the others, which keep
/// theirs, in each of its places too, and what it is a copy of is a body only where it is listed.
#[test]
fn a_copy_is_numbered_last() {
    let copy = "#700=SOLID_REPLICA('copy',#40,#701);
#701=CARTESIAN_TRANSFORMATION_OPERATOR_3D('','',$,$,#32,1.,$);
";
    let records = format!("{}{BLOCK}{SHEET}{TREE}{copy}{TWICE}", PLAIN.records());
    for items in ["#700,#500,#40,#200", "#200,#40,#700,#500"] {
        let got = as_0_8(&part(Unit::Mm, items, &records), &ids(items));
        let (bodies, placed) = numbers(&got);
        let names = [("sheet", 0), ("block", 1), ("tree", 2), ("copy", 3)];
        assert_eq!(bodies, names, "{items}");
        let ids: Vec<_> = placed.iter().map(|(body, _)| *body).collect();
        assert_eq!(ids, [200, 200, 40, 40, 500, 500, 700, 700], "{items}");
    }
    let got = as_0_8(&part(Unit::Mm, "#700,#200", &records), &[700, 200]);
    assert_eq!(numbers(&got).0, [("sheet", 0), ("copy", 1)]);
}

/// The swept disc came to be read last of all, and with it the trees and the copies that one stands
/// in, which were skipped before: they are numbered after the others, which keep theirs.
#[test]
fn a_disc_is_numbered_last() {
    let discs = "#700=SOLID_REPLICA('copy',#40,#701);
#701=CARTESIAN_TRANSFORMATION_OPERATOR_3D('','',$,$,#32,1.,$);
#710=SWEPT_DISK_SOLID('disc',#711,1.,$,0.,1.);
#711=POLYLINE('',(#32,#712));
#712=CARTESIAN_POINT('',(0.,0.,9.));
#720=SOLID_REPLICA('copied disc',#710,#701);
#730=CSG_SOLID('cut disc',#731);
#731=BOOLEAN_RESULT('',.DIFFERENCE.,#710,#40);
";
    let records = format!("{}{BLOCK}{SHEET}{TREE}{discs}", PLAIN.records());
    let first = [("sheet", 0), ("block", 1), ("tree", 2), ("copy", 3)];
    for (items, last) in [
        ("#710,#700,#500,#40,#200", &["disc"][..]),
        ("#720,#700,#500,#40,#200", &["copied disc"]),
        ("#730,#700,#500,#40,#200", &["cut disc"]),
        (
            "#200,#730,#40,#720,#500,#710,#700",
            &["cut disc", "copied disc", "disc"],
        ),
    ] {
        let got = as_0_8(&part(Unit::Mm, items, &records), &ids(items));
        let (bodies, _) = numbers(&got);
        let (old, new) = bodies.split_at(first.len());
        assert_eq!(old, first, "{items}");
        let new: Vec<_> = new.iter().map(|(name, _)| *name).collect();
        assert_eq!(new, last, "{items}");
    }
}

/// The places of the one body that `inner` lists, 101 times in each of 100 copies: more than are
/// placed. Records from #100 on.
fn very_many(inner: &str) -> (String, String) {
    let copies = |from: u64, count: u64, map: u64| {
        let ids: Vec<_> = (from..from + count).map(|id| format!("#{id}")).collect();
        let records = (from..from + count).map(|id| format!("#{id}=MAPPED_ITEM('',#{map},#30);\n"));
        (ids.join(","), records.collect::<String>())
    };
    let (row, of_row) = copies(1000, 101, 101);
    let (all, of_all) = copies(2000, 100, 103);
    let records = format!(
        "#100=SHAPE_REPRESENTATION('',({inner}),#14);
#101=REPRESENTATION_MAP(#30,#100);
#102=SHAPE_REPRESENTATION('',({row}),#14);
#103=REPRESENTATION_MAP(#30,#102);
{of_row}{of_all}"
    );
    (all, records)
}

/// More places of a solid by construction than are placed leave out none of a surface model of
/// faces nor of a tree, and so with more of either of these.
#[test]
fn no_kind_takes_the_places_of_another() {
    let records = format!("{}{BLOCK}{SHEET}{TREE}", PLAIN.records());
    for [many, one, other] in [[40, 200, 500], [200, 40, 500], [500, 40, 200]] {
        let (all, copies) = very_many(&format!("#{many}"));
        let items = format!("{all},#{one},#{other}");
        let got = read(&part(Unit::Mm, &items, &format!("{records}{copies}")));
        let tree = &got.read.products;
        let count = |body| tree.placed.iter().filter(|p| p.body == body).count();
        let counts = [count(many), count(one), count(other)];
        assert_eq!(counts, [MAX_PLACED, 1, 1], "{many}");
        let left_out = |w: &&ImportWarning| matches!(w, ImportWarning::BodiesLeftOut { .. });
        assert_eq!(got.read.report.warnings.iter().filter(left_out).count(), 1);
    }
}

/// The shell #190 of the one face of [`SHEET`], a surface model of a kind that was always read.
const SHELL: &str =
    "#190=SHELL_BASED_SURFACE_MODEL('shell',(#191));\n#191=OPEN_SHELL('',(#202));\n";

/// Two more models of the shell #191, an ordinary one and one written as several types, which 0.8.0
/// skipped: its first type is no body's.
const SEVERAL: &str = "#180=SHELL_BASED_SURFACE_MODEL('second',(#191));
#300=(GEOMETRIC_REPRESENTATION_ITEM()REPRESENTATION_ITEM('several')\
SHELL_BASED_SURFACE_MODEL((#191)));
";

/// A body of several types was skipped by 0.8.0 and had no place: it is numbered after all others,
/// also those of the kinds that came to be read later, which keep theirs, wherever it is listed.
#[test]
fn a_body_of_several_types_is_numbered_last() {
    let records = format!("{}{BLOCK}{SHEET}{SHELL}{SEVERAL}{TWICE}", PLAIN.records());
    for items in [
        "#300,#190,#180,#200,#40",
        "#190,#300,#180,#200,#40",
        "#190,#180,#200,#40,#300",
    ] {
        let listed = [190, 180, 200, 40, 300];
        let got = as_0_8(&part(Unit::Mm, items, &records), &listed);
        let (bodies, placed) = numbers(&got);
        let names = ["shell", "second", "sheet", "block", "several"];
        assert_eq!(bodies, names.into_iter().zip(0..).collect::<Vec<_>>());
        let places = [190, 180, 190, 180, 200, 200, 40, 40, 300, 300];
        let places: Vec<_> = places.into_iter().zip(0..).collect();
        assert_eq!(placed, places, "{items}");
    }
}

/// One whose first type is a body's was skipped too, but had a place where it is listed, as every
/// solid that does not read: the places after it stay. One whose first record has all the
/// attributes was read by it, and keeps its number.
#[test]
fn a_body_known_by_its_first_type_keeps_its_place() {
    let own = "#310=(SHELL_BASED_SURFACE_MODEL((#191))GEOMETRIC_REPRESENTATION_ITEM()\
REPRESENTATION_ITEM('own'));
#320=(SHELL_BASED_SURFACE_MODEL('whole',(#191)));
";
    let records = format!("{}{SHEET}{SHELL}{own}", PLAIN.records());
    for (items, names) in [
        ("#310,#190", ["shell", "own"]),
        ("#320,#190", ["whole", "shell"]),
    ] {
        let got = as_0_8(&part(Unit::Mm, items, &records), &ids(items));
        let (bodies, placed) = numbers(&got);
        assert_eq!(bodies, [(names[0], 0), (names[1], 1)], "{items}");
        let places: Vec<_> = ids(items).into_iter().zip(0..).collect();
        assert_eq!(placed, places, "{items}");
    }
}

/// One whose first record has all the attributes, but whose types are not one body, was read by the
/// first and is skipped now: under the rule of 0.8.0 its number stays unused, in the turn of its
/// first type, and so does its place in the tree.
#[test]
fn a_body_left_out_for_its_types_leaves_its_number_unused() {
    let shell = "SHELL_BASED_SURFACE_MODEL('left out',(#191))";
    let faces = "FACE_BASED_SURFACE_MODEL('left out',(#201))";
    for (left_out, items, bodies, places) in [
        // The numbers without a turn of a later kind, and with one.
        (
            format!("{shell}FACE_BASED_SURFACE_MODEL((#201))"),
            "#330,#190",
            vec![("shell", 1)],
            vec![(330, 0), (190, 1)],
        ),
        (
            format!("{shell}FACE_BASED_SURFACE_MODEL((#201))"),
            "#200,#330,#190",
            vec![("shell", 1), ("sheet", 2)],
            vec![(330, 0), (190, 1), (200, 2)],
        ),
        (
            format!("{faces}SHELL_BASED_SURFACE_MODEL((#191))"),
            "#330,#200,#190",
            vec![("shell", 0), ("sheet", 2)],
            vec![(190, 0), (330, 1), (200, 2)],
        ),
        // Refused for what a type beside the first lists, which 0.8.0 did not look at.
        (
            "MANIFOLD_SOLID_BREP('left out',#191)BREP_WITH_VOIDS((#14))".to_owned(),
            "#330,#190",
            vec![("shell", 1)],
            vec![(330, 0), (190, 1)],
        ),
        // Of its own records alone it was not read, and has none.
        (
            "SHELL_BASED_SURFACE_MODEL((#191))FACE_BASED_SURFACE_MODEL((#201))".to_owned(),
            "#330,#190",
            vec![("shell", 0)],
            vec![(330, 0), (190, 1)],
        ),
    ] {
        let records = format!("{}{SHEET}{SHELL}#330=({left_out});\n", PLAIN.records());
        let ex = exchange(&part(Unit::Mm, items, &records));
        let old = ReadOptions::default().numbering_by(Numbering::V0_8);
        let got = run(|cx| import(&ex, &old, cx)).unwrap();
        assert_eq!(numbers(&got), (bodies, places), "{left_out} {items}");
        let skipped: Vec<_> = got.read.skipped.iter().map(|s| s.entity).collect();
        assert_eq!(skipped, [330], "{left_out}");
    }
}

/// Solids by construction beside #40 and #500, three of a kind each but for those: of a primitive, with
/// an operation, and discs.
const THREES: &str = "#510=CSG_SOLID('second',#511);
#511=BLOCK('',#30,1.,2.,4.);
#520=CSG_SOLID('third',#521);
#521=BLOCK('',#30,1.,2.,5.);
#601=BOOLEAN_RESULT('',.UNION.,#501,#602);
#602=SPHERE('',1.,#32);
#610=CSG_SOLID('second cut',#611);
#611=BOOLEAN_RESULT('',.UNION.,#511,#602);
#620=CSG_SOLID('third cut',#621);
#621=BOOLEAN_RESULT('',.UNION.,#521,#602);
#711=POLYLINE('',(#32,#712));
#712=CARTESIAN_POINT('',(0.,0.,9.));
#720=SWEPT_DISK_SOLID('second disc',#711,2.,$,0.,1.);
#730=SWEPT_DISK_SOLID('third disc',#711,3.,$,0.,1.);
#331=BOOLEAN_RESULT('',.UNION.,#332,#602);
";

/// What is left out, #330, as its records before the type that does not go with the first, after that
/// and after all; what the file lists; and the bodies that are left with the numbers 0.8.0 gave them.
type LeftOut = ([&'static str; 2], &'static str, Vec<(&'static str, usize)>);

fn left_out_by_construction() -> Vec<LeftOut> {
    let primitives = "#330,#510,#520,#190,#40";
    let operand = [
        "#330=CSG_SOLID('out',#331);\n#332=(CSG_SOLID('',#501)",
        ");\n",
    ];
    vec![
        (
            ["#330=(CSG_SOLID('out',#501)", ");\n"],
            primitives,
            vec![("shell", 0), ("block", 1), ("second", 3), ("third", 4)],
        ),
        (
            ["#330=(BLOCK('out',#30,1.,2.,3.)", ");\n"],
            "#330,#40,#190,#510",
            vec![("shell", 0), ("block", 2), ("second", 3)],
        ),
        (
            ["#330=(CSG_SOLID('out',#601)", ");\n"],
            "#330,#610,#620,#190,#510",
            vec![
                ("shell", 0),
                ("second", 1),
                ("second cut", 3),
                ("third cut", 4),
            ],
        ),
        (
            ["#330=(CSG_SOLID('out',#501)", ");\n"],
            "#610,#330,#510,#190",
            vec![("shell", 0), ("second", 2), ("second cut", 3)],
        ),
        (
            ["#330=(SWEPT_DISK_SOLID('out',#711,1.,$,0.,1.)", ");\n"],
            "#330,#720,#730,#190,#610",
            vec![
                ("shell", 0),
                ("second cut", 1),
                ("second disc", 3),
                ("third disc", 4),
            ],
        ),
        // One that does not go together below the solid that is listed.
        (
            operand,
            "#330,#610,#620,#190",
            vec![("shell", 0), ("second cut", 2), ("third cut", 3)],
        ),
        // Of a tree that never read none is kept.
        (
            ["#330=(CSG_SOLID('out',#14)", ");\n"],
            primitives,
            vec![("shell", 0), ("block", 1), ("second", 2), ("third", 3)],
        ),
    ]
}

/// A solid by construction that is left out for a type beside its first, or beside the first of one its
/// tree is made of, was read by the first: its number stays unused, in the turn of its own kind, and
/// each that follows keeps the number it has where that type is not there.
#[test]
fn a_solid_by_construction_left_out_for_its_types_leaves_its_number_unused() {
    let old = ReadOptions::default().numbering_by(Numbering::V0_8);
    for ([first, end], items, want) in left_out_by_construction() {
        let of = |beside: &str| {
            let records = format!(
                "{}{BLOCK}{TREE}{SHELL}{SHEET}{THREES}{first}{beside}{end}",
                PLAIN.records()
            );
            let ex = exchange(&part(Unit::Mm, items, &records));
            run(|cx| import(&ex, &old, cx)).unwrap()
        };
        let (left, alone) = (of("MANIFOLD_SOLID_BREP(#191)"), of(""));
        let (bodies, places) = numbers(&left);
        assert_eq!(bodies, want, "{first} {items}");
        let (mut before, places_before) = numbers(&alone);
        before.retain(|(name, _)| *name != "out");
        assert_eq!((bodies, places), (before, places_before), "{first} {items}");
        let skipped: Vec<_> = left.read.skipped.iter().map(|s| s.entity).collect();
        assert_eq!(skipped, [330], "{first}");
    }
}

/// A solid by construction is numbered after all others where it reads only since a solid of several
/// types in its tree does: 0.8.0 skipped both. With an operand that always read it keeps its turn, and
/// with one that never reads it has no number. The two that follow it have the numbers of 0.8.0 each
/// time.
#[test]
fn a_solid_by_construction_that_reads_by_an_operand_of_several_types_is_numbered_last() {
    let shell = faceted("MANIFOLD_SOLID_BREP", 900, PLAIN, [0.0; 3], [3.0; 3]);
    let shell = shell.split_once('\n').unwrap().1;
    let old = ReadOptions::default().numbering_by(Numbering::V0_8);
    let (second, third) = ("second cut", "third cut");
    for (operand, want) in [
        (
            "(GEOMETRIC_REPRESENTATION_ITEM()MANIFOLD_SOLID_BREP(#901)\
REPRESENTATION_ITEM('inner')SOLID_MODEL())",
            vec![("shell", 0), (second, 1), (third, 2), ("outer", 3)],
        ),
        (
            "MANIFOLD_SOLID_BREP('inner',#901)",
            vec![("shell", 0), ("outer", 1), (second, 2), (third, 3)],
        ),
        (
            "(MANIFOLD_SOLID_BREP('inner',#901))",
            vec![("shell", 0), ("outer", 1), (second, 2), (third, 3)],
        ),
        (
            "(GEOMETRIC_REPRESENTATION_ITEM()REPRESENTATION_ITEM('inner'))",
            vec![("shell", 0), (second, 1), (third, 2)],
        ),
    ] {
        let records = format!(
            "{}{SHELL}{SHEET}{TREE}{THREES}{shell}#330=CSG_SOLID('outer',#331);\n#332={operand};\n",
            PLAIN.records()
        );
        for (items, listed) in [
            ("#190,#330,#610,#620", [190, 330, 610, 620]),
            ("#610,#330,#620,#190", [190, 610, 330, 620]),
        ] {
            let ex = exchange(&part(Unit::Mm, items, &records));
            let got = scx_step::read(&ex, &old).unwrap();
            let bodies: Vec<_> = got.bodies.iter().map(|b| (&b.name[..], b.number)).collect();
            let mut want = want.clone();
            if listed[2] == 330 && want[1].0 == "outer" {
                want[1..3].clone_from_slice(&[(second, 1), ("outer", 2)]);
            }
            assert_eq!(bodies, want, "{operand} {items}");
            // It has its place in the tree, read or not.
            let placed = got.products.placed.iter();
            let mut placed: Vec<_> = placed.map(|p| (p.number, p.body)).collect();
            placed.sort_unstable();
            let placed: Vec<_> = placed.into_iter().map(|(_, body)| body).collect();
            assert_eq!(placed, listed, "{operand}");
        }
    }
}

/// A file of `shared` solids #10000 and on, all of one tree of 4,000 nodes, and after them two of trees
/// of their own, #20000 and #21000. `before` is an operand of a solid #330 before them all, done on
/// that one tree. The first to read the tree reads it for the first time, and 250 more read a million
/// nodes again, which is the most.
fn at_the_limit(before: Option<&str>, shared: u64) -> String {
    let mut records = PLAIN.records() + &operations::chain(vec!["UNION"; 3_998], true);
    records += "#51=BLOCK('',#30,10.,10.,10.);\n#52=BLOCK('',#30,9.,9.,9.);\n";
    let mut items = Vec::new();
    if let Some(operand) = before {
        let shell = faceted("MANIFOLD_SOLID_BREP", 30_000, PLAIN, [0.0; 3], [3.0; 3]);
        records += shell.split_once('\n').unwrap().1;
        records += &format!(
            "\n#330=CSG_SOLID('',#331);\n#331=BOOLEAN_RESULT('',.UNION.,#332,#4997);\n#332={operand};\n"
        );
        items.push("#330".to_owned());
    }
    for id in 10_000..10_000 + shared {
        records += &format!("#{id}=CSG_SOLID('',#4997);\n");
        items.push(format!("#{id}"));
    }
    for id in [20_000, 21_000] {
        let (root, a, b) = (id + 1, id + 2, id + 3);
        records += &format!(
            "#{id}=CSG_SOLID('',#{root});\n#{root}=BOOLEAN_RESULT('',.UNION.,#{a},#{b});
#{a}=BLOCK('',#30,1.,2.,3.);\n#{b}=SPHERE('',2.,#32);\n"
        );
        items.push(format!("#{id}"));
    }
    part(Unit::Mm, &items.join(","), &records)
}

/// Past the most that is read again in all of a file's trees a further one is skipped. Whether 0.8.0
/// skipped it hangs on what it had read by then, of trees that it read and of those it did not: one that
/// it read and that is skipped now leaves its number unused, one that it skipped and that reads now is
/// numbered last, and all others keep theirs. The numbers here are those 0.8.0 itself gave.
#[test]
fn a_tree_at_the_limit_of_what_is_read_again_keeps_the_numbers_after_it() {
    // Reads only now, before the shared tree is come to.
    let now = "(GEOMETRIC_REPRESENTATION_ITEM()MANIFOLD_SOLID_BREP(#30001)\
REPRESENTATION_ITEM('')SOLID_MODEL())";
    // Read only then, by its first type.
    let then = "(MANIFOLD_SOLID_BREP('',#30001)SHELL_BASED_SURFACE_MODEL((#30001)))";
    let old = ReadOptions::default().numbering_by(Numbering::V0_8);
    // How many of the shared solids are read, the number of the first, that of #20000, and what is
    // numbered after #21000.
    for (before, shared, read, first, own, last) in [
        (None, 251, 251, 0, 251, None),
        (None, 252, 251, 0, 251, None),
        (None, 253, 251, 0, 251, None),
        (Some(now), 250, 250, 0, 250, Some(330)),
        (Some(now), 251, 250, 0, 251, Some(330)),
        (Some(now), 252, 250, 0, 251, Some(330)),
        (Some(then), 250, 250, 1, 251, None),
        (Some(then), 251, 250, 1, 251, Some(10_250)),
        (Some(then), 252, 250, 1, 251, Some(10_250)),
    ] {
        let got = scx_step::read(&exchange(&at_the_limit(before, shared)), &old).unwrap();
        let bodies: Vec<_> = got.bodies.iter().map(|b| (b.entity, b.number)).collect();
        let mut want: Vec<_> = (10_000..10_000 + read).zip(first..).collect();
        want.extend([(20_000, own), (21_000, own + 1)]);
        want.extend(last.map(|id| (id, own + 2)));
        assert_eq!(bodies, want, "{before:?} {shared}");
    }
}

/// By the file's own numbers one whose first record has all the attributes has as many as that lists,
/// also where it is left out for the type beside it: those after it stay.
#[test]
fn a_body_left_out_for_its_types_keeps_as_many_numbers_as_its_first_type_lists() {
    for (left_out, count) in [
        (
            "FACE_BASED_SURFACE_MODEL('',(#201,#201))SHELL_BASED_SURFACE_MODEL((#191))",
            2,
        ),
        (
            "SHELL_BASED_SURFACE_MODEL('',(#191,#191,#191))MANIFOLD_SOLID_BREP(#191)",
            3,
        ),
        (
            "SHELL_BASED_SURFACE_MODEL((#191,#191))MANIFOLD_SOLID_BREP(#191)",
            1,
        ),
    ] {
        let records = format!("{}{SHEET}{SHELL}#330=({left_out});\n", PLAIN.records());
        let text = part(Unit::Mm, "#330,#190", &records);
        let got = scx_step::read(&exchange(&text), &ReadOptions::default()).unwrap();
        let bodies: Vec<_> = got.bodies.iter().map(|b| (b.entity, b.number)).collect();
        assert_eq!(bodies, [(190, count)], "{left_out}");
    }
}

/// Nor does one in an alternative shape or in construction geometry take a number of the others.
#[test]
fn a_body_of_several_types_beside_the_main_shape_is_numbered_last() {
    let shapes = "#170=SHELL_BASED_SURFACE_MODEL('third',(#191));
#400=SHAPE_REPRESENTATION('',(#300,#180),#14);
#402=PRODUCT_DEFINITION_SHAPE('','',#7);
#403=SHAPE_DEFINITION_REPRESENTATION(#402,#400);
#404=NAME_ATTRIBUTE('alternative shape representation',#403);
#410=CONSTRUCTIVE_GEOMETRY_REPRESENTATION('',(#330,#170),#14);
#411=SHAPE_REPRESENTATION_RELATIONSHIP('','',#20,#410);
#330=(GEOMETRIC_REPRESENTATION_ITEM()REPRESENTATION_ITEM('')SHELL_BASED_SURFACE_MODEL((#191)));
";
    let records = format!("{}{SHEET}{SHELL}{SEVERAL}{shapes}", PLAIN.records());
    let text = part(Unit::Mm, "#190", &records);
    // As 0.8.0 took the two: for no bodies.
    let without = text.replace("(#300,#180)", "(#180)");
    let without = without.replace("(#330,#170)", "(#170)");
    let all = |text: &str| {
        let old = ReadOptions::default().numbering_by(Numbering::V0_8);
        let got = scx_step::read(&exchange(text), &old).unwrap();
        let bodies = got.bodies.iter().chain(&got.construction);
        let mut bodies: Vec<_> = bodies.map(|b| (b.entity, b.number)).collect();
        bodies.sort_by_key(|b| b.1);
        let tree = &got.products;
        let placed = tree.placed.iter().chain(&tree.alternatives);
        let placed = placed.chain(&tree.placed_construction);
        let mut placed: Vec<_> = placed.map(|p| (p.body, p.number)).collect();
        placed.sort_by_key(|p| p.1);
        (bodies, placed)
    };
    let (bodies, placed) = all(&text);
    let (old_bodies, old_placed) = all(&without);
    assert_eq!((old_bodies.len(), old_placed.len()), (3, 3));
    for (now, old) in [(bodies, old_bodies), (placed, old_placed)] {
        let (same, last) = now.split_at(3);
        assert_eq!(same, old);
        let mut last = last.to_vec();
        last.sort_unstable_by_key(|b| b.0);
        assert_eq!(last.iter().map(|b| b.0).collect::<Vec<_>>(), [300, 330]);
        let numbers: std::collections::BTreeSet<_> = last.iter().map(|b| b.1).collect();
        assert_eq!(numbers.into_iter().collect::<Vec<_>>(), [3, 4]);
    }
}

/// The unlisted topology of a file is read as before where all it lists is a body of several types,
/// and numbered before it, as before one that is not listed either.
#[test]
fn unlisted_topology_is_numbered_before_a_body_of_several_types() {
    let several = "#150=(GEOMETRIC_REPRESENTATION_ITEM()REPRESENTATION_ITEM('')\
SHELL_BASED_SURFACE_MODEL((#191)));\n";
    let records = format!("{SHEET}{SHELL}{several}");
    for items in ["", "#150"] {
        let got = as_0_8(&part(Unit::Mm, items, &records), &[190, 150]);
        let bodies: Vec<_> = got.built.iter().map(|b| (b.entity, b.number)).collect();
        assert_eq!(bodies, [(190, 0), (150, 1)], "{items}");
    }
}

/// What a part lacks is told by the walk that places the bodies it has, where an earlier one met its
/// limit before it came to the part: here a copy of the tree #500, whose placement is none, and an
/// item that is not in the file, both of the part used after one that has more places than there
/// may be.
#[test]
fn what_is_missing_after_a_limit() {
    let other = "#90=PRODUCT('other','other','',(#3));
#91=PRODUCT_DEFINITION_FORMATION('','',#90);
#92=PRODUCT_DEFINITION('design','',#91,#4);
#93=PRODUCT_DEFINITION_SHAPE('','',#92);
#94=SHAPE_DEFINITION_REPRESENTATION(#93,#95);
#95=SHAPE_REPRESENTATION('',(#500,#96,#9999),#14);
#96=MAPPED_ITEM('',#97,#98);
#97=REPRESENTATION_MAP(#30,#89);
#98=AXIS2_PLACEMENT_3D('',#32,#88,$);
#89=SHAPE_REPRESENTATION('',(#500),#14);
#88=DIRECTION('',(0.,0.,0.));\n";
    // The second use is of that part.
    let of_other = [
        ("'2','','',#62,#7,", "'2','','',#62,#92,"),
        (
            "#82=(REPRESENTATION_RELATIONSHIP('','',#20,",
            "#82=(REPRESENTATION_RELATIONSHIP('','',#95,",
        ),
    ];
    let uses = of_other.iter().fold(TWICE.to_owned(), |text, (from, to)| {
        assert!(text.contains(from), "{from}");
        text.replace(from, to)
    });
    let (all, copies) = very_many("#190");
    for (items, cut) in [("#190", false), (&all[..], true)] {
        let records = format!(
            "{}{SHEET}{SHELL}{TREE}{other}{copies}{uses}",
            PLAIN.records()
        );
        let ex = exchange(&part(Unit::Mm, items, &records));
        let tree = scx_step::read(&ex, &ReadOptions::default())
            .unwrap()
            .products;
        let of_tree: Vec<_> = tree.placed.iter().filter(|p| p.body == 500).collect();
        let [there] = of_tree[..] else {
            panic!("{of_tree:?}");
        };
        let of_cut: Vec<_> = tree.bodies_cut.iter().map(|c| c.instance).collect();
        assert_eq!(of_cut.is_empty(), !cut, "{of_cut:?}");
        let [lacks] = tree.lacking[..] else {
            panic!("{:?}", tree.lacking);
        };
        assert_eq!((lacks.instance, lacks.item), (there.instance, 96));
        assert_eq!(
            (lacks.alternative, lacks.solid, lacks.sheet),
            (None, Some(96), None)
        );
        let [dangling] = tree.dangling[..] else {
            panic!("{:?}", tree.dangling);
        };
        assert_eq!((dangling.instance, dangling.item), (there.instance, 9999));
    }
}
