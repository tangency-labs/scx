// Written for solidcorex. Apache-2.0.
//! The numbers of solids by construction and of the bodies beside them, which what was saved of a
//! file names them by: a kind of body that came to be read later changes none of the others.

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

/// Bodies by name or entity, each with a number.
type Numbered<T> = Vec<(T, usize)>;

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
        let alone = read(&part(Unit::Mm, items, &records));
        let (bodies, placed) = numbers(&alone);
        assert_eq!(bodies, [("sheet", 0), ("block", 1)], "{items}");
        assert_eq!(placed, [(200, 0), (40, 1)], "{items}");
        let twice = read(&part(Unit::Mm, items, &format!("{records}{TWICE}")));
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
    let got = read(&part(Unit::Mm, "#40,#200", &records));
    let (bodies, placed) = numbers(&got);
    let names = [("sheet", 0), ("sheet", 1), ("block", 2), ("other", 3)];
    assert_eq!(bodies, names);
    assert_eq!(placed, [(200, 0), (300, 1), (40, 2), (401, 3)]);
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

/// More places of solids by construction than are placed leave out none of a surface model of
/// faces, nor its places any of theirs.
#[test]
fn neither_kind_takes_the_places_of_the_other() {
    let records = format!("{}{BLOCK}{SHEET}", PLAIN.records());
    for (many, one) in [(40, 200), (200, 40)] {
        let (all, copies) = very_many(&format!("#{many}"));
        let items = format!("{all},#{one}");
        let got = read(&part(Unit::Mm, &items, &format!("{records}{copies}")));
        let tree = &got.read.products;
        let count = |body| tree.placed.iter().filter(|p| p.body == body).count();
        assert_eq!([count(many), count(one)], [MAX_PLACED, 1], "{many}");
        let left_out = |w: &&ImportWarning| matches!(w, ImportWarning::BodiesLeftOut { .. });
        assert_eq!(got.read.report.warnings.iter().filter(left_out).count(), 1);
    }
}
