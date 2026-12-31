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
