// Written for solidcorex. Apache-2.0.
//! What a file can hold beside the plain case: units with no size, subtypes, several DATA
//! sections, records shared many times over. No value is lost in silence, and none is made up.

use std::fmt::Write as _;
use std::time::{Duration, Instant};

use scx_step::composite::{Basis, Composites, Fault, UnreadKind, read};
use scx_step::{ImportWarning, ReadOptions};

use super::file::{FOUR, File, plate};

fn of(text: &str) -> Composites {
    let ex = scx_p21::parse(text).unwrap().exchange;
    read(&ex, &ReadOptions::default())
}

fn said(c: &Composites, entity: u64, what: &UnreadKind) -> bool {
    c.unread
        .iter()
        .any(|u| u.entity == entity && u.what == *what)
}

/// A length unit with a prefix STEP does not define.
fn odd_metre(f: &mut File) -> u64 {
    f.add("(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.ZETTA.,.METRE.))")
}

#[test]
fn a_thickness_in_a_unit_of_no_size_is_none() {
    let mut p = plate("PLY_LAMINATE", &FOUR[..1], 0.0);
    let f = &mut p.file;
    let odd = odd_metre(f);
    let inch = f.add(format!(
        "(LENGTH_MEASURE_WITH_UNIT()MEASURE_WITH_UNIT(LENGTH_MEASURE(2.),#{odd}))"
    ));
    let twice = f.add(format!(
        "(CONVERSION_BASED_UNIT('ODD',#{inch})LENGTH_UNIT()NAMED_UNIT(#11))"
    ));
    for (n, unit) in [odd, twice, 999_999].into_iter().enumerate() {
        let (_, d) = f.product(&format!("odd {n}"), "ply");
        f.uses(p.sequences[0], d);
        f.thickness(d, 1.0, unit);
        // Another length, which must not stand in for it.
        let m = f.add("MEASURE_REPRESENTATION_ITEM('width',LENGTH_MEASURE(7.),#1)");
        let rep = f.add(format!("REPRESENTATION('',(#{m}),#4)"));
        f.property("width", d, rep);
    }
    let c = f.composites();
    let thick: Vec<_> = c.plies.iter().map(|p| p.thickness).collect();
    assert_eq!(thick, [Some(0.125), None, None, None]);
    let units = c.unread.iter().filter(|u| u.what == UnreadKind::Unit);
    assert_eq!(units.count(), 3);
}

#[test]
fn an_angle_in_a_unit_of_no_size_is_none() {
    for unit in [
        "(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT(.ZETTA.,.RADIAN.))",
        "(CONTEXT_DEPENDENT_UNIT('TURN')NAMED_UNIT(#11)PLANE_ANGLE_UNIT())",
    ] {
        let mut p = plate("PLY_LAMINATE", &[], 0.0);
        let f = &mut p.file;
        let s = f.definition("PLY_LAMINATE_SEQUENCE_DEFINITION", "", "", p.formation);
        f.uses(p.table, s);
        let (_, d) = f.product("ply", "ply");
        f.uses(s, d);
        let odd = f.add(unit);
        let m = f.add(format!(
            "MEASURE_REPRESENTATION_ITEM('',PLANE_ANGLE_MEASURE(45.),#{odd})"
        ));
        let rep = f.add(format!("PLY_ANGLE_REPRESENTATION('',(#{m}),#4)"));
        f.property("orientation", d, rep);
        let c = f.composites();
        assert_eq!(c.plies[0].orientations, [], "{unit}");
        assert!(said(&c, m, &UnreadKind::Unit), "{unit}");
    }
}

/// An offset that cannot be read is no offset of 0.
#[test]
fn a_curve_basis_whose_offset_does_not_read_is_no_basis() {
    for items in [
        // Two that differ, and one with no unit.
        "MEASURE_REPRESENTATION_ITEM('fiber_11_offset',PLANE_ANGLE_MEASURE(5.),#10)|\
         MEASURE_REPRESENTATION_ITEM('fiber_11_offset',PLANE_ANGLE_MEASURE(9.),#10)",
        "MEASURE_REPRESENTATION_ITEM('fiber_11_offset',PLANE_ANGLE_MEASURE(5.),$)",
        "BOOLEAN_REPRESENTATION_ITEM('reverse',.T.)|BOOLEAN_REPRESENTATION_ITEM('reverse',.F.)",
    ] {
        let mut p = plate("PLY_LAMINATE", &[], 0.0);
        let f = &mut p.file;
        let o = f.point([0.0; 3]);
        let at = f.add(format!("AXIS2_PLACEMENT_3D('',#{o},$,$)"));
        let curve = f.add(format!(
            "(CIRCLE(20.)CONIC(#{at})CURVE()CURVE_11()GEOMETRIC_REPRESENTATION_ITEM()\
             REPRESENTATION_ITEM(''))"
        ));
        let mut list = format!("#{curve}");
        for i in items.split('|') {
            let id = f.add(i);
            write!(list, ",#{id}").unwrap();
        }
        f.add(format!("REPRESENTATION('',({list}),#4)"));
        let rob = f.basis(p.table, curve);
        let c = f.composites();
        assert_eq!(c.rosettes[1].basis, Basis::Unread, "{items}");
        assert!(said(&c, rob, &UnreadKind::CurveOffset), "{items}");
    }
}

/// Geometry in a context whose length unit has no size is not geometry in metres.
#[test]
fn geometry_in_a_unit_of_no_size_is_not_read() {
    let p = plate("PLY_LAMINATE", &FOUR[..1], 0.0);
    let c = of(&p.file.whole().replace(".MILLI.", ".ZETTA."));
    assert_eq!(c.rosettes[0].basis, Basis::Unread);
    assert!(c.tables[0].base_surface.is_none());
    assert!(c.plies[0].shapes[0].bodies.is_empty());
    assert_eq!(c.plies[0].thickness, None);
}

#[test]
fn a_share_in_no_ratio_unit_is_none() {
    let mut f = File::new();
    let (formation, part) = f.product("panel", "ply_laminate");
    let table = f.definition("PERCENTAGE_LAMINATE_TABLE", "", "", formation);
    f.made_from(part, table);
    let d = f.definition("PRODUCT_DEFINITION", "p", "", formation);
    f.uses(table, d);
    let m = f.add("MEASURE_REPRESENTATION_ITEM('percentage',RATIO_MEASURE(50.),#1)");
    let rep = f.add(format!("REPRESENTATION('',(#{m}),#4)"));
    f.property("percentage", d, rep);
    let c = f.composites();
    assert_eq!(c.plies[0].percentage, None);
    assert!(said(&c, m, &UnreadKind::Unit));
}

/// The schema has two subtypes of `PLY_ORIENTATION_ANGLE`, many of `SHAPE_ASPECT`, and one of
/// `COMPOSITE_CURVE_SEGMENT`.
#[test]
fn subtypes_are_read_as_what_they_are() {
    let p = plate("PLY_LAMINATE", &FOUR, 0.0);
    let whole = p.file.whole();
    let plain = p.file.composites();
    for (from, to) in [
        ("=PLY_ORIENTATION_ANGLE(", "=LAID_ORIENTATION_ANGLE("),
        ("=PLY_ORIENTATION_ANGLE(", "=DRAPED_ORIENTATION_ANGLE("),
        ("=SHAPE_ASPECT(", "=COMPOSITE_SHAPE_ASPECT("),
        ("=SHAPE_ASPECT(", "=COMPOSITE_GROUP_SHAPE_ASPECT("),
    ] {
        assert!(whole.contains(from));
        assert_eq!(of(&whole.replace(from, to)), plain, "{to}");
    }
    // The part's sheet stays the only body with them.
    let ex = whole.replace("=SHAPE_ASPECT(", "=COMPOSITE_SHAPE_ASPECT(");
    let ex = scx_p21::parse(&ex).unwrap().exchange;
    let read = scx_step::read(&ex, &ReadOptions::default()).unwrap();
    assert_eq!(read.bodies.len(), 1);

    let mut p = plate("PLY_LAMINATE", &FOUR[..1], 0.0);
    let f = &mut p.file;
    let (a, b) = (f.point([0.0; 3]), f.point([1.0, 0.0, 0.0]));
    let line = f.add(format!("POLYLINE('',(#{a},#{b}))"));
    let segment = f.add(format!(
        "REPARAMETRISED_COMPOSITE_CURVE_SEGMENT(.DISCONTINUOUS.,.T.,#{line},1.)"
    ));
    let curve = f.add(format!("COMPOSITE_CURVE('',(#{segment}),.F.)"));
    let set = f.add(format!("GEOMETRIC_CURVE_SET('',(#{curve}))"));
    let rep = f.add(format!("SHAPE_REPRESENTATION('',(#{set}),#4)"));
    f.aspect(p.plies[0], "outer edge", rep);
    let c = f.composites();
    assert_eq!(c.unread, []);
    assert_eq!(c.plies[0].shapes[1].curves.len(), 1);
}

/// A formation written as a complex instance keeps its product's name and category.
#[test]
fn a_complex_formation_has_its_product() {
    let p = plate("COMPOSITE_ASSEMBLY", &FOUR[..1], 0.0);
    let mut text = String::new();
    for l in p.file.whole().lines() {
        match l.split_once("=PRODUCT_DEFINITION_FORMATION(") {
            Some((id, rest)) => {
                let rest = rest.trim_end_matches(");");
                writeln!(
                    text,
                    "{id}=(ATTACHMENT_SLOT_DESIGN()PRODUCT_DEFINITION_FORMATION({rest}));"
                )
            }
            None => writeln!(text, "{l}"),
        }
        .unwrap();
    }
    let c = of(&text);
    assert_eq!(c.plies[0].name, "P1");
    assert_eq!(c.materials[0].category, "filament_assembly");
}

/// The order is that of the ids, wherever the DATA sections stand.
#[test]
fn two_data_sections_in_either_order_read_alike() {
    let p = plate("PLY_LAMINATE", &FOUR, 0.0);
    let whole = p.file.whole();
    let (head, rest) = whole.split_once("DATA;\n").unwrap();
    let (data, tail) = rest.split_once("ENDSEC;").unwrap();
    let lines: Vec<&str> = data.lines().collect();
    let (a, b) = lines.split_at(lines.len() / 2);
    let (a, b) = (a.join("\n"), b.join("\n"));
    let file = |x: &str, y: &str| {
        of(&format!(
            "{head}DATA('x',('S'));\n{x}\nENDSEC;\nDATA('y',('S'));\n{y}\nENDSEC;{tail}"
        ))
    };
    let one = p.file.composites();
    assert_eq!(file(&a, &b), one);
    assert_eq!(file(&b, &a), one);
}

/// Many zones over the same plies: a table follows its own occurrences, and is charged for no
/// others.
#[test]
fn a_thousand_zones_share_their_plies() {
    let mut f = File::new();
    let (formation, part) = f.product("panel", "ply_laminate");
    let plies: Vec<u64> = (0..10)
        .map(|i| f.product(&format!("p{i}"), "ply").1)
        .collect();
    for z in 0..1_000 {
        let zone = format!("zone {z}");
        let t = f.definition("THICKNESS_LAMINATE_TABLE", "", &zone, formation);
        f.made_from(part, t);
        let mut before = t;
        for &p in &plies {
            f.uses_in(before, p, &zone);
            before = p;
        }
    }
    let c = f.composites();
    assert_eq!(c.faults, []);
    assert_eq!(c.tables.len(), 1_000);
    assert!(c.tables.iter().all(|t| t.sequences.len() == 10));
}

/// What a limit leaves out is said, and it leaves out nothing else.
#[test]
fn a_limit_is_said_and_ends_only_its_own() {
    // 1,500 plies that each have the same chain of 1,000 pieces.
    let mut p = plate("PLY_LAMINATE", &FOUR, 0.0);
    let f = &mut p.file;
    let mut before = f.product("q", "ply").1;
    let first = before;
    for i in 0..1_000 {
        let next = f.product(&format!("q{i}"), "ply").1;
        f.uses(before, next);
        before = next;
    }
    for i in 0..1_500 {
        let d = f.product(&format!("w{i}"), "ply").1;
        f.uses(p.sequences[0], d);
        f.uses(d, first);
    }
    let c = f.composites();
    assert_eq!(c.faults, []);
    let cut = c.unread.iter().filter(|u| u.what == UnreadKind::TooMany);
    assert!(cut.count() > 400);
    for p in c.plies.iter().filter(|p| p.name.starts_with('w')) {
        assert!(p.pieces.len() == 1_001 || said(&c, p.definition, &UnreadKind::TooMany));
    }
    // The four plies keep their shapes, angles and thicknesses.
    for p in c.plies.iter().filter(|p| p.name.starts_with('P')) {
        assert!(p.thickness.is_some() && p.orientations.len() == 1);
        assert_eq!(p.shapes[0].bodies.len(), 1);
    }
}

/// Records shared by every ply or basis: none is walked once for each that shares it without a
/// bound.
#[test]
#[allow(clippy::disallowed_types)] // a bound on the steps, far from any machine's speed
fn shared_records_cost_no_square() {
    const N: usize = 20_000;
    let mut f = File::new();
    let (formation, part) = f.product("panel", "ply_laminate");
    let table = f.definition("PLY_LAMINATE_TABLE", "", "", formation);
    f.made_from(part, table);
    let s = f.definition("PLY_LAMINATE_SEQUENCE_DEFINITION", "", "", formation);
    f.uses(table, s);
    let list = |ids: &[u64]| {
        let ids: Vec<String> = ids.iter().map(|i| format!("#{i}")).collect();
        ids.join(",")
    };
    // One representation of N widths, and one guide curve of N segments, shared by all.
    let widths: Vec<u64> = (0..N)
        .map(|_| f.add("MEASURE_REPRESENTATION_ITEM('width',LENGTH_MEASURE(1.),#1)"))
        .collect();
    let widths = f.add(format!("REPRESENTATION('',({}),#4)", list(&widths)));
    let (a, b) = (f.point([0.0; 3]), f.point([1.0, 0.0, 0.0]));
    let line = f.add(format!("POLYLINE('',(#{a},#{b}))"));
    let segments: Vec<u64> = (0..N)
        .map(|_| f.add(format!("COMPOSITE_CURVE_SEGMENT(.CONTINUOUS.,.T.,#{line})")))
        .collect();
    let curve = f.add(format!(
        "(BOUNDED_CURVE()COMPOSITE_CURVE(({}),.F.)CURVE()CURVE_11()\
         GEOMETRIC_REPRESENTATION_ITEM()REPRESENTATION_ITEM(''))",
        list(&segments)
    ));
    // One product with N categories, of N plies, and N tables on one formation of no part.
    let product = f.add("PRODUCT('p','p','',(#6))");
    let of = f.add(format!("PRODUCT_DEFINITION_FORMATION('','',#{product})"));
    let bare = f.product("bare", "ply_laminate").0;
    for i in 0..N {
        f.add(format!(
            "PRODUCT_RELATED_PRODUCT_CATEGORY('c{i}','',(#{product}))"
        ));
        let d = f.definition("PRODUCT_DEFINITION", "", "", of);
        f.uses(s, d);
        f.property("width", d, widths);
        f.basis(table, curve);
        f.definition("THICKNESS_LAMINATE_TABLE", "", "", bare);
    }
    let ex = f.exchange();
    let start = Instant::now();
    let c = read(&ex, &ReadOptions::default());
    let imported = scx_step::read(&ex, &ReadOptions::default()).unwrap();
    // Steps, not a speed: a square of N is 4e8 of them, and far past this on any machine.
    assert!(
        start.elapsed() < Duration::from_secs(20),
        "{:?}",
        start.elapsed()
    );
    assert_eq!(c.tables[0].sequences[0].entries.len(), N);
    assert_eq!(c.rosettes.len(), N);
    // The panel and the bare product; none of the N plies.
    assert_eq!(imported.products.parts.len(), 2);
}

/// Laminates in laminates past any depth an assembly has.
#[test]
fn deep_laminates_have_a_thickness_whatever_the_order() {
    let mut f = File::new();
    let mut inner: Option<u64> = None;
    let mut last = 0;
    for i in 0..60 {
        let (formation, part) = f.product(&format!("l{i}"), "composite_assembly");
        let t = f.definition("COMPOSITE_ASSEMBLY_TABLE", "", "", formation);
        f.made_from(part, t);
        let s = f.definition("COMPOSITE_ASSEMBLY_SEQUENCE_DEFINITION", "", "", formation);
        f.uses(t, s);
        if let Some(below) = inner {
            let s2 = f.definition("COMPOSITE_ASSEMBLY_SEQUENCE_DEFINITION", "", "", formation);
            f.uses(s, s2);
            f.uses(s2, below);
        }
        let (_, d) = f.product(&format!("p{i}"), "ply");
        f.uses(s, d);
        f.thickness(d, 0.5, 1);
        inner = Some(part);
        last = t;
    }
    let c = f.composites();
    assert_eq!(c.table(last).unwrap().thickness, Some(30.0));
    assert!(c.tables.iter().all(|t| t.thickness.is_some()));
}

/// The layers' own records are no fault of the assembly, but one of the assembly's is said as
/// it is without them.
#[test]
fn a_fault_of_the_assembly_is_still_said() {
    let mut p = plate("PLY_LAMINATE", &FOUR, 0.0);
    let (_, wing) = p.file.product("wing", "part");
    p.file.uses(wing, p.part);
    let bad = p.file.uses(wing, p.table);
    let read = p.file.imported();
    let faults: Vec<_> = read
        .report
        .warnings
        .iter()
        .filter_map(|w| match w {
            ImportWarning::RecordLeftOut(e) => e.id(),
            _ => None,
        })
        .collect();
    assert_eq!(faults, [bad]);
}

/// A chain past the limit is a fault said for each table, never a shorter table.
#[test]
fn a_table_past_the_limit_is_a_fault_and_not_a_part_of_one() {
    let mut f = File::new();
    let (formation, _) = f.product("panel", "ply_laminate");
    let s = f.definition("PLY_LAMINATE_SEQUENCE_DEFINITION", "", "", formation);
    for i in 0..1_100 {
        let d = f.product(&format!("p{i}"), "ply").1;
        f.uses(s, d);
    }
    for _ in 0..1_000 {
        let t = f.definition("PLY_LAMINATE_TABLE", "", "", formation);
        f.uses(t, s);
    }
    let c = f.composites();
    assert_eq!(c.tables.len() + c.faults.len(), 1_000);
    assert!(!c.faults.is_empty() && c.faults.iter().all(|x| x.why == Fault::TooMany));
    assert!(
        c.tables
            .iter()
            .all(|t| t.sequences[0].entries.len() == 1_100)
    );
}
