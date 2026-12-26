// Written for solidcorex. Apache-2.0.
//! A laminate on a part scx wrote, and what the import says of a laminate's records.

use scx_brep::Document;
use scx_brep::op::PlainCx;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_step::write::{Body, Child, Part, WriteOptions, write};
use scx_step::{ImportWarning, Imported, ReadOptions};

use super::file::{FOUR, File, plate};
use super::read::built_area;

/// The entity ids of the text written after the file scx wrote: the plate's formation and
/// definition, which stand in it.
const FORMATION: u64 = 900_001;
const PLATE: u64 = 900_002;

/// Every `#n` of `text` by `with`.
fn renumbered(text: &str, with: impl Fn(u64) -> u64) -> String {
    let mut parts = text.split('#');
    let mut out = parts.next().unwrap().to_owned();
    for p in parts {
        let end = p.find(|c: char| !c.is_ascii_digit()).unwrap_or(p.len());
        let id: u64 = p[..end].parse().unwrap();
        out += &format!("#{}{}", with(id), &p[end..]);
    }
    out
}

/// A rib of 10 x 10 x 5 with two plates of 200 x 100 x 0.5 on it, the second turned, as scx
/// writes them.
fn written() -> String {
    let doc = Document::default();
    let mm = |v| Length::from_mm(v);
    let at = |o: [f64; 3], x: [f64; 3]| {
        let v = |[x, y, z]: [f64; 3]| Vec3::new(x, y, z);
        let o = Point3::new(o[0], o[1], o[2]);
        Frame::new(o, v([0.0, 0.0, 1.0]), v(x)).unwrap()
    };
    let home = at([0.0; 3], [1.0, 0.0, 0.0]);
    let block = |size: [f64; 3]| {
        scx_make::block(&home, size.map(mm), &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body
    };
    let (rib, sheet) = (block([10.0, 10.0, 5.0]), block([200.0, 100.0, 0.5]));
    let part = |name, body, children| Part {
        name,
        bodies: vec![Body::new(name, body)],
        children,
        ..Part::default()
    };
    let child = |placement| Child::new(1, placement);
    let on = vec![
        child(at([0.0, 0.0, 5.0], [1.0, 0.0, 0.0])),
        child(at([0.0, 0.0, 50.0], [0.0, 1.0, 0.0])),
    ];
    let parts = [part("rib", &rib, on), part("plate", &sheet, vec![])];
    write(
        &parts,
        0,
        &WriteOptions::default(),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .into_parts()
    .0
    .text
}

/// Four plies at 0, 45, -45 and 90 degrees from a basis at 30, each with its sheet, on the
/// definition [`PLATE`].
fn laminate() -> File {
    let mut f = File::new();
    let table = f.definition("PLY_LAMINATE_TABLE", "table 1", "", FORMATION);
    f.made_from(PLATE, table);
    f.base(table);
    let basis = f.cartesian(table, 30.0);
    let (_, tape) = f.product("carbon tape", "filament_assembly");
    let mut at = table;
    for (i, l) in FOUR.iter().enumerate() {
        let s = f.definition("PLY_LAMINATE_SEQUENCE_DEFINITION", "", "", FORMATION);
        f.uses(at, s);
        at = s;
        let (_, d) = f.product(&format!("P{i}"), "ply");
        f.uses(s, d);
        f.made_from(d, tape);
        f.thickness(d, l.thickness, l.unit);
        f.angle(d, l.angle, basis);
        let model = f.sheet([200.0, 100.0], l.thickness * i as f64);
        let rep = f.laid(model);
        f.aspect(d, "laid ply shape", rep);
    }
    f
}

fn import_of(text: &str) -> Imported {
    let ex = scx_p21::parse(text).unwrap().exchange;
    scx_step::read(&ex, &ReadOptions::default()).unwrap()
}

/// An assembly scx writes reads back the same with a laminate on its plate, whether the
/// laminate's records stand before its own or after them, and the laminate is read.
#[test]
fn a_written_assembly_reads_back_the_same_with_a_laminate_on_its_plate() {
    let text = written();
    let ex = scx_p21::parse(&text).unwrap().exchange;
    let plain = import_of(&text);
    assert_eq!(plain.report.warnings, []);
    let nothing = scx_step::composite::read(&ex, &ReadOptions::default());
    assert!(nothing.is_empty());
    let (part, _) = (plain.products.parts.iter().enumerate())
        .find(|(_, p)| p.name == "plate")
        .unwrap();
    let definition = plain.products.parts[part].definition;
    let formation = ex.get(definition).unwrap().params()[2].as_ref_id().unwrap();
    let laminate = laminate().text;
    for (own, added) in [(0, 1_000_000), (1_000_000, 0)] {
        let added = renumbered(&laminate, |id| match id {
            FORMATION => formation + own,
            PLATE => definition + own,
            id => id + added,
        });
        let whole =
            renumbered(&text, |id| id + own).replacen("DATA;\n", &format!("DATA;\n{added}"), 1);
        let ex = scx_p21::parse(&whole).unwrap().exchange;
        let with = scx_step::read(&ex, &ReadOptions::default()).unwrap();
        let [ImportWarning::PliesNotParts { bodies, .. }] = &with.report.warnings[..] else {
            panic!("{:?}", with.report.warnings);
        };
        assert_eq!(bodies.len(), 4);
        if own == 0 {
            assert_eq!(with.bodies, plain.bodies);
            assert_eq!(with.products, plain.products);
        }
        let of = |i: &Imported, own: u64| {
            let bodies: Vec<_> = i.bodies.iter().map(|b| (b.name.clone(), b.kind)).collect();
            let parts: Vec<_> = i.products.parts.iter().map(|p| p.name.clone()).collect();
            let places: Vec<_> = i
                .products
                .placed
                .iter()
                .map(|p| (p.body - own, p.world))
                .collect();
            (bodies, parts, places)
        };
        assert_eq!(of(&with, own), of(&plain, 0));
        let areas: Vec<f64> = with.bodies.iter().map(|b| built_area(&ex, b)).collect();
        // 2 (10 10 + 10 5 + 10 5) and 2 (200 100 + 200 0.5 + 100 0.5).
        for (area, truth) in areas.iter().zip([400.0, 40_300.0]) {
            assert!((area - truth).abs() < 1e-6 * truth, "{areas:?}");
        }
        let c = scx_step::composite::read(&ex, &ReadOptions::default());
        assert_eq!((&c.faults[..], &c.unread[..]), (&[][..], &[][..]));
        let t = &c.tables[0];
        assert_eq!((c.tables.len(), t.part), (1, Some(definition + own)));
        assert_eq!((t.sequences.len(), t.thickness), (4, Some(0.5)));
        for (p, l) in c.entries(t).zip(FOUR) {
            let f = c.fibre(t, p).unwrap();
            let truth = (30.0 + l.angle).to_radians();
            assert!((scx_num::fmath::atan2(f.y, f.x) - truth).abs() < 1e-12);
        }
    }
}

/// The groups of records the import of `f` names as unused.
fn unused(f: &File) -> Vec<(String, usize)> {
    let warnings = f.imported().report.warnings;
    let named = |w: ImportWarning| match w {
        ImportWarning::Unused { what, count, .. } => Some((what, count)),
        _ => None,
    };
    warnings.into_iter().filter_map(named).collect()
}

/// The records of a table that is read are not said to be unused. Those of a table only listed
/// are, and so is a part made from another where no layer is.
#[test]
fn a_table_that_is_read_is_not_unused() {
    let mut p = plate("PLY_LAMINATE", &FOUR, 0.0);
    assert_eq!(unused(&p.file), []);
    let (_, bar) = p.file.product("bar", "part");
    let (_, pin) = p.file.product("pin", "part");
    p.file.made_from(pin, bar);
    let made = || ("product configurations".to_owned(), 1);
    assert_eq!(unused(&p.file), [made()]);

    let mut p = plate("PLY_LAMINATE", &FOUR, 0.0);
    let old = ["PLY_LAMINATE_TABLE", "PLY_LAMINATE_DEFINITION"];
    p.file.text = p.file.text.replace(old[0], old[1]);
    // The four sequences, the four angles and the four sheets; the table stands in the link that
    // makes the part from it.
    let said = unused(&p.file);
    assert!(
        said.contains(&("composite plies".to_owned(), 12)),
        "{said:?}"
    );
}

/// A representation with an item of the kind `kind`, which no reader takes, beside `also`.
fn strange(f: &mut File, kind: &str, also: &str) -> u64 {
    let ends = ["A", "Z"].map(|v| f.add(format!("DESCRIPTIVE_REPRESENTATION_ITEM('batch','{v}')")));
    let item = f.add(format!("{kind}('batch',(#{},#{}))", ends[0], ends[1]));
    f.add(format!("REPRESENTATION('batch',({also}#{item}),#4)"))
}

/// What a property gives a ply and the reader has no use for is still said to be unused: alone,
/// as a ply's property, and beside the ply's thickness, which is read.
#[test]
fn what_the_reader_passes_over_is_still_unused() {
    for (kind, name) in [
        ("VALUE_RANGE", "attributes"),
        ("A_SUPPLIERS_ITEM", "A_SUPPLIERS_ITEM"),
    ] {
        let one = [(name.to_owned(), 1)];
        let mut p = plate("PLY_LAMINATE", &FOUR, 0.0);
        let rep = strange(&mut p.file, kind, "");
        assert_eq!(unused(&p.file), one);
        p.file.property("batch", p.plies[0], rep);
        assert_eq!(unused(&p.file), one);
        assert_eq!(p.file.composites().unread, []);

        let (_, ply) = p.file.product("P5", "ply");
        p.file.uses(p.sequences[3], ply);
        let thickness = p
            .file
            .add("MEASURE_REPRESENTATION_ITEM('thickness',LENGTH_MEASURE(0.25),#1)");
        let rep = strange(&mut p.file, kind, &format!("#{thickness},"));
        p.file.property("thickness", ply, rep);
        assert_eq!(unused(&p.file), [(name.to_owned(), 2)]);
        let c = p.file.composites();
        let read = c.plies.iter().find(|p| p.definition == ply).unwrap();
        assert_eq!((read.thickness, &c.unread[..]), (Some(0.25), &[][..]));
    }
}

/// A relationship is used by what stands at its two ends: one that names a layer in the other
/// place, or an angle that is no layer's, is not.
#[test]
fn a_relationship_is_used_by_its_ends() {
    let mut p = plate("PLY_LAMINATE", &FOUR, 0.0);
    let (_, bar) = p.file.product("bar", "part");
    p.file.made_from(bar, p.plies[0]);
    assert_eq!(unused(&p.file), [("product configurations".to_owned(), 1)]);

    let mut p = plate("PLY_LAMINATE", &FOUR, 0.0);
    let m = p
        .file
        .add("MEASURE_REPRESENTATION_ITEM('',PLANE_ANGLE_MEASURE(5.),#10)");
    let angle = p
        .file
        .add(format!("PLY_ANGLE_REPRESENTATION('',(#{m}),#4)"));
    let basis = p.file.cartesian(p.table, 10.0);
    p.file
        .add(format!("PLY_ORIENTATION_ANGLE('','',#{basis},#{angle})"));
    // The angle holds its representation.
    assert_eq!(unused(&p.file), [("composite plies".to_owned(), 1)]);
}
