// Written for solidcorex. Apache-2.0.
//! Reading: the checks of issue 435 and the forms of the practice beside them.

use scx_brep::Document;
use scx_brep::op::PlainCx;
use scx_mass::{RelAccuracy, area};
use scx_p21::Exchange;
use scx_step::attributes::{self, Limits, On, Value};
use scx_step::composite::{
    Basis, Composites, Fault, LaminateTable, PlyKind, ShapeKind, TableKind, UnreadKind,
};
use scx_step::{ImportWarning, ImportedBody, ReadOptions, build_body, import};

use super::file::{FOUR, File, Layer, Plate, plate, ply};

fn near(a: f64, b: f64) -> bool {
    (a - b).abs() <= 1e-9 * b.abs().max(1.0)
}

fn names<'a>(c: &'a Composites, t: &'a LaminateTable) -> Vec<&'a str> {
    c.entries(t).map(|p| p.name.as_str()).collect()
}

/// The surface area of a body built, mm².
pub(crate) fn built_area(ex: &Exchange, body: &ImportedBody) -> f64 {
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let mut cx = plain.cx(&doc);
    let built = build_body(ex, body, &ReadOptions::default(), &mut cx).unwrap();
    let mut budget = cx.budget();
    area(
        &built.body,
        RelAccuracy::new(1e-9).unwrap(),
        cx.scratch,
        &mut budget,
        cx.stop,
    )
    .unwrap()
    .value
}

/// The fibre direction of the first ply as an angle about Z, in degrees.
#[allow(clippy::disallowed_methods)]
fn first_fibre(p: &Plate) -> f64 {
    let c = p.file.composites();
    let t = &c.tables[0];
    let ply = c.entries(t).next().unwrap();
    let d = c.fibre(t, ply).unwrap();
    assert!(near(d.z, 0.0));
    d.y.atan2(d.x).to_degrees()
}

/// What a table has of its plies is no attribute of them too, whichever property without a general
/// one gives it. What it does not take is one, of a ply as of the part.
#[test]
fn what_a_table_has_of_its_plies_is_no_attribute() {
    let mut p = plate("PLY_LAMINATE", &FOUR, 0.0);
    let f = &mut p.file;
    for (of, value) in [(p.plies[0], "3."), (p.part, "5.")] {
        let item = f.add(format!("REAL_REPRESENTATION_ITEM('',{value})"));
        let rep = f.add(format!("REPRESENTATION('',(#{item}),#4)"));
        f.property("batch", of, rep);
    }
    let table = &f.composites().tables[0];
    assert_eq!(table.sequences.len(), 4);
    // A length beside the thickness is none, and no table has it.
    let item = f.add("MEASURE_REPRESENTATION_ITEM('stock allowance',LENGTH_MEASURE(2.),#1)");
    let rep = f.add(format!("REPRESENTATION('',(#{item}),#4)"));
    f.property("stock", p.plies[1], rep);
    assert_eq!(f.composites().unread, []);
    let read = attributes::read(&f.exchange(), &Limits::default());
    let stock = read.attributes.iter().find(|a| a.item == item).unwrap();
    assert_eq!((&*stock.name, &stock.on), ("stock", &On::Part(p.plies[1])));
    assert!(matches!(&stock.value, Value::Measure(_)), "{stock:?}");
    let found: Vec<_> = read
        .attributes
        .iter()
        .filter(|a| a.item != item)
        .map(|a| (&*a.name, a.value.clone(), a.on.clone()))
        .collect();
    let batch = |value, on| ("batch", Value::Real(value), On::Part(on));
    assert_eq!(found, [batch(3.0, p.plies[0]), batch(5.0, p.part)]);
    assert_eq!(read.left_out, []);
}

/// The property (entity id) `name` of `of`, its representation and the first item of that.
fn stated(ex: &Exchange, name: &str, of: u64) -> (u64, u64, u64) {
    let at = |id: u64, kind: &str, k: usize| ex.get(id)?.record(kind)?.get(k)?.as_ref_id();
    let is = |id: u64| {
        let p = ex.get(id).and_then(|e| e.record("PROPERTY_DEFINITION"));
        p.is_some_and(|p| p[0].as_str() == Some(name))
            && at(id, "PROPERTY_DEFINITION", 2) == Some(of)
    };
    let link = "PROPERTY_DEFINITION_REPRESENTATION";
    let mut links = ex
        .instances()
        .filter_map(|(id, _)| Some((at(id, link, 0)?, at(id, link, 1)?)));
    let (property, rep) = links.find(|(p, _)| is(*p)).unwrap();
    let e = ex.get(rep).unwrap();
    let p = e.records().iter().find(|r| r.params.len() > 1).unwrap();
    let item = p.params[1].as_list().unwrap()[0].as_ref_id().unwrap();
    (property, rep, item)
}

/// A table takes a value of a property of a ply. The same item, in the same representation or in
/// one of its own, that another property gives of the part, or of the ply under another name, is
/// an attribute: only the use the table has is not given again. The ply is 0.125 mm thick and at
/// 45 degrees.
#[test]
fn a_value_a_table_has_is_an_attribute_where_another_property_gives_it() {
    let layers = [ply(45.0, 0)];
    let mut p = plate("PLY_LAMINATE", &layers, 0.0);
    let (layer, part) = (p.plies[0], p.part);
    let f = &mut p.file;
    let read = |f: &File| attributes::read(&f.exchange(), &Limits::default());
    let none = read(f);
    assert_eq!((none.attributes, none.left_out), (vec![], vec![]));
    let (_, thick, thickness) = stated(&f.exchange(), "thickness", layer);
    let (_, turned, angle) = stated(&f.exchange(), "orientation", layer);
    let own = f.add(format!("REPRESENTATION('thickness',(#{thickness}),#4)"));
    f.property("stock thickness", part, thick);
    f.property("blank thickness", part, own);
    f.property("tape thickness", layer, thick);
    f.property("cutting angle", part, turned);
    let c = f.composites();
    assert_eq!(
        (c.plies[0].thickness, &c.unread[..]),
        (Some(0.125), &[][..])
    );
    assert!((c.plies[0].orientations[0].angle - 45_f64.to_radians()).abs() < 1e-15);
    let got = read(f);
    assert_eq!(got.left_out, []);
    let found: Vec<_> = got
        .attributes
        .iter()
        .map(|a| {
            let Value::Measure(m) = &a.value else {
                panic!("{a:?}");
            };
            (&*a.name, &a.on, a.item, m.value)
        })
        .collect();
    let turned = found[3].3;
    assert_eq!(
        found,
        [
            ("stock thickness", &On::Part(part), thickness, 0.125),
            ("blank thickness", &On::Part(part), thickness, 0.125),
            ("tape thickness", &On::Part(layer), thickness, 0.125),
            ("cutting angle", &On::Part(part), angle, turned),
        ]
    );
    // Radians, as every angle of an attribute.
    assert!((turned - 45_f64.to_radians()).abs() < 1e-15, "{turned}");
}

/// Two thicknesses that disagree give the ply none, so both are attributes.
#[test]
fn thicknesses_that_disagree_are_attributes() {
    let mut p = plate("PLY_LAMINATE", &[ply(0.0, 0)], 0.0);
    let layer = p.plies[0];
    p.file.thickness(layer, 0.25, 1);
    assert_eq!(p.file.composites().plies[0].thickness, None);
    let read = attributes::read(&p.file.exchange(), &Limits::default());
    let found: Vec<_> = read
        .attributes
        .iter()
        .map(|a| (&*a.name, &a.value))
        .collect();
    let [
        ("thickness", Value::Measure(a)),
        ("thickness", Value::Measure(b)),
    ] = &found[..]
    else {
        panic!("{found:?}");
    };
    assert_eq!((a.value, b.value), (0.125, 0.25));
}

/// The height a core's bevelled sheet states is the shape's, and that of the part too where a
/// property of the part gives the same representation.
#[test]
fn a_height_a_shape_has_is_an_attribute_of_another_property_alone() {
    let mut p = plate("COMPOSITE_ASSEMBLY", &[ply(0.0, 0)], 0.0);
    let (layer, part) = (p.plies[0], p.part);
    let f = &mut p.file;
    let height = f.add("MEASURE_REPRESENTATION_ITEM('height',LENGTH_MEASURE(12.),#1)");
    let rep = f.add(format!("BEVELED_SHEET_REPRESENTATION('',(#{height}),#4)"));
    let pds = f.add(format!("PRODUCT_DEFINITION_SHAPE('','',#{layer})"));
    let aspect = f.add(format!("SHAPE_ASPECT('bevel','',#{pds},.T.)"));
    f.property("sheet", aspect, rep);
    f.property("stock height", part, rep);
    let c = f.composites();
    assert!(c.plies[0].shapes.iter().any(|s| s.length == Some(12.0)));
    let read = attributes::read(&f.exchange(), &Limits::default());
    let found: Vec<_> = read.attributes.iter().map(|a| (&*a.name, &a.on)).collect();
    assert_eq!(found, [("stock height", &On::Part(part))]);
}

#[test]
fn four_plies_are_read_in_order() {
    let p = plate("PLY_LAMINATE", &FOUR, 0.0);
    let ex = p.file.exchange();
    let c = p.file.composites();
    assert_eq!((c.tables.len(), c.faults.len()), (1, 0));
    assert_eq!(c.unread, []);
    let t = &c.tables[0];
    assert_eq!((t.kind, t.part), (TableKind::Ply, Some(p.part)));
    assert_eq!(t.name, "table 1");
    assert_eq!(t.sequences.len(), 4);
    let sequences: Vec<_> = t.sequences.iter().map(|s| s.name.as_str()).collect();
    assert_eq!(
        sequences,
        ["sequence 1", "sequence 2", "sequence 3", "sequence 4"]
    );
    assert_eq!(names(&c, t), ["P1", "P2", "P3", "P4"]);
    assert!(near(t.thickness.unwrap(), 0.5));
    let degrees: Vec<f64> = c
        .entries(t)
        .map(|p| c.orientation(t, p).unwrap().angle.to_degrees())
        .collect();
    for (got, want) in degrees.iter().zip([0.0, 45.0, -45.0, 90.0]) {
        assert!(near(*got, want), "{degrees:?}");
    }
    // The material is one product, used four times.
    assert_eq!(c.materials.len(), 1);
    assert_eq!(c.materials[0].name, "carbon tape");
    assert_eq!(c.materials[0].category, "filament_assembly");
    assert!(c.entries(t).all(|p| p.material == Some(0)));
    let base = t.base_surface.as_ref().unwrap();
    assert_eq!(base.side, Some([0.0, 0.0, 1.0]));
    let mut total = 0.0;
    for p in c.entries(t) {
        assert_eq!((p.kind, p.shapes.len()), (PlyKind::Ply, 1));
        assert_eq!(p.shapes[0].kind, ShapeKind::Laid);
        assert_eq!(p.shapes[0].bodies.len(), 1);
        total += built_area(&ex, &p.shapes[0].bodies[0]);
    }
    assert!(near(total, 80_000.0), "{total}");
}

#[test]
fn the_import_has_one_part_and_no_ply() {
    let p = plate("PLY_LAMINATE", &FOUR, 0.0);
    let read = p.file.imported();
    let parts: Vec<_> = read.products.parts.iter().map(|p| p.definition).collect();
    assert_eq!(parts, [p.part]);
    assert_eq!(read.products.instances.len(), 1);
    // The part's own sheet, and none of the plies' four.
    assert_eq!((read.bodies.len(), read.products.placed.len()), (1, 1));
    // The plies and their material, said once; the chain is no broken assembly.
    let [
        ImportWarning::PliesNotParts {
            tables,
            definitions,
            bodies,
        },
    ] = &read.report.warnings[..]
    else {
        panic!("{:?}", read.report.warnings);
    };
    assert_eq!(tables, &[p.table]);
    assert!(p.plies.iter().all(|d| definitions.contains(d)));
    let layers: Vec<_> = read.layers.iter().map(|b| b.entity).collect();
    assert_eq!((layers.len(), &layers), (4, bodies));
    let doc = Document::default();
    let built = import(
        &p.file.exchange(),
        &ReadOptions::default(),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap();
    assert_eq!(built.built.len(), 1);
}

#[test]
fn a_composite_part_in_an_assembly_stays_its_component() {
    let mut p = plate("PLY_LAMINATE", &FOUR, 0.0);
    let (_, wing) = p.file.product("wing", "part");
    let (_, bolt) = p.file.product("bolt", "part");
    p.file.uses(wing, p.part);
    p.file.uses(wing, bolt);
    // The wing's bolt is also drawn as a layer: a part all the same.
    p.file.uses(p.sequences[3], bolt);
    let read = p.file.imported();
    let mut parts: Vec<_> = read.products.parts.iter().map(|p| p.definition).collect();
    parts.sort_unstable();
    assert_eq!(parts, [p.part, wing, bolt]);
    assert_eq!(read.products.instances.len(), 3);
}

#[test]
fn two_plies_in_one_sequence() {
    let p = plate(
        "PLY_LAMINATE",
        &[ply(0.0, 0), ply(45.0, 1), ply(-45.0, 1), ply(90.0, 2)],
        0.0,
    );
    let c = p.file.composites();
    let t = &c.tables[0];
    let entries: Vec<_> = t.sequences.iter().map(|s| s.entries.len()).collect();
    assert_eq!(entries, [1, 2, 1]);
    assert_eq!(c.plies.len(), 4);
    // They lie side by side.
    assert!(near(t.thickness.unwrap(), 0.375));
}

#[test]
fn a_turned_basis_turns_the_fibres_and_no_angle() {
    let p = plate("PLY_LAMINATE", &FOUR, 30.0);
    assert!(near(first_fibre(&p), 30.0));
    let c = p.file.composites();
    let t = &c.tables[0];
    let first = c.entries(t).next().unwrap();
    assert_eq!(c.orientation(t, first).unwrap().angle, 0.0);
    assert!(near(
        first_fibre(&plate("PLY_LAMINATE", &FOUR[1..2], 0.0)),
        45.0
    ));
}

#[test]
fn a_core_between_two_plies() {
    let core = Layer {
        category: "processed_core",
        thickness: 10.0,
        ..ply(0.0, 1)
    };
    let p = plate("COMPOSITE_ASSEMBLY", &[ply(0.0, 0), core, ply(0.0, 2)], 0.0);
    let c = p.file.composites();
    let t = &c.tables[0];
    assert_eq!(t.kind, TableKind::CompositeAssembly);
    let kinds: Vec<_> = c.entries(t).map(|p| p.kind).collect();
    assert_eq!(kinds, [PlyKind::Ply, PlyKind::Core, PlyKind::Ply]);
    assert!(near(t.thickness.unwrap(), 10.25));
    let core = c.entries(t).nth(1).unwrap();
    assert_eq!(c.materials[core.material.unwrap()].category, "stock_core");
}

#[test]
fn a_core_whose_bevelled_sheet_gives_its_height() {
    let mut p = plate("COMPOSITE_ASSEMBLY", &[ply(0.0, 0)], 0.0);
    let f = &mut p.file;
    let s = f.definition(
        "COMPOSITE_ASSEMBLY_SEQUENCE_DEFINITION",
        "sequence 2",
        "",
        p.formation,
    );
    f.uses(p.sequences[0], s);
    let (_, core) = f.product("core", "processed core");
    f.uses(s, core);
    let bevel = f.add("MEASURE_REPRESENTATION_ITEM('',PLANE_ANGLE_MEASURE(30.),#10)");
    let height = f.add("MEASURE_REPRESENTATION_ITEM('',POSITIVE_LENGTH_MEASURE(0.5),#9)");
    let rep = f.add(format!(
        "BEVELED_SHEET_REPRESENTATION('',(#{bevel},#{height}),#4)"
    ));
    f.aspect(core, "core shape", rep);
    let c = f.composites();
    let core = &c.plies[1];
    assert_eq!(core.kind, PlyKind::Core);
    assert!(near(core.thickness.unwrap(), 12.7));
    assert!(near(core.shapes[0].angle.unwrap().to_degrees(), 30.0));
}

#[test]
fn a_thickness_in_inches() {
    let thin = Layer {
        thickness: 0.005,
        unit: 9,
        ..ply(0.0, 0)
    };
    let c = plate("PLY_LAMINATE", &[thin], 0.0).file.composites();
    assert!(near(c.plies[0].thickness.unwrap(), 0.127));
    assert!(near(c.tables[0].thickness.unwrap(), 0.127));
}

#[test]
fn a_chain_back_to_an_earlier_sequence_is_the_tables_fault_alone() {
    let mut p = plate("PLY_LAMINATE", &FOUR, 0.0);
    let back = p.file.uses(p.sequences[3], p.sequences[1]);
    // A second table of the same part, which is sound.
    let f = &mut p.file;
    let zone = f.definition("THICKNESS_LAMINATE_TABLE", "zone", "", p.formation);
    f.made_from(p.part, zone);
    f.uses(zone, p.plies[0]);
    let c = p.file.composites();
    assert_eq!(c.faults.len(), 1);
    assert_eq!(c.faults[0].table, p.table);
    assert_eq!(c.faults[0].why, Fault::Loops { occurrence: back });
    assert_eq!(c.faults[0].name(), "laminate_loops");
    assert_eq!(c.tables.len(), 1);
    assert_eq!(c.tables[0].entity, zone);
    // The shape is still read, and the plies are still no parts.
    let read = p.file.imported();
    assert_eq!(read.bodies.len(), 1);
    assert_eq!(read.products.placed.len(), 1);
    assert_eq!(read.products.parts.len(), 1);
}

#[test]
fn a_chain_that_forks_or_skips_the_sequence_or_ends_nowhere() {
    let mut p = plate("PLY_LAMINATE", &FOUR, 0.0);
    p.file.uses(p.sequences[0], p.sequences[3]);
    let at = p.sequences[0];
    assert_eq!(p.file.composites().faults[0].why, Fault::Branches { at });

    let mut p = plate("PLY_LAMINATE", &FOUR, 0.0);
    let occurrence = p.file.uses(p.table, p.plies[0]);
    let why = p.file.composites().faults[0].why;
    assert_eq!(why, Fault::NoSequence { occurrence });

    let mut p = plate("PLY_LAMINATE", &FOUR, 0.0);
    let occurrence = p.file.uses(p.sequences[3], 999_999);
    let why = p.file.composites().faults[0].why;
    assert_eq!(why, Fault::Missing { occurrence });
}

#[test]
fn a_part_that_is_a_layer_of_itself_is_still_a_part() {
    let mut p = plate("PLY_LAMINATE", &FOUR, 0.0);
    p.file.uses(p.sequences[1], p.part);
    let c = p.file.composites();
    let own = c.entries(&c.tables[0]).last().unwrap();
    let laminate = c.plies.iter().find(|q| q.definition == p.part).unwrap();
    assert_eq!(own.name, "P4");
    assert_eq!(laminate.kind, PlyKind::Laminate);
    // As thick as itself and more: not known.
    assert_eq!(c.tables[0].thickness, None);
    let read = p.file.imported();
    assert_eq!(read.products.parts.len(), 1);
    assert_eq!(read.products.instances.len(), 1);
    assert_eq!((read.bodies.len(), read.products.placed.len()), (1, 1));
}

#[test]
fn a_laminate_in_a_composite_assembly() {
    let mut p = plate("COMPOSITE_ASSEMBLY", &[ply(0.0, 0)], 0.0);
    let f = &mut p.file;
    let (formation, skin) = f.product("skin", "ply_laminate");
    let table = f.definition("PLY_LAMINATE_TABLE", "skin table", "", formation);
    f.made_from(skin, table);
    let s = f.definition("PLY_LAMINATE_SEQUENCE_DEFINITION", "s", "", formation);
    f.uses(table, s);
    let (_, d) = f.product("S1", "ply");
    f.uses(s, d);
    f.thickness(d, 0.25, 1);
    let next = f.definition(
        "COMPOSITE_ASSEMBLY_SEQUENCE_DEFINITION",
        "2",
        "",
        p.formation,
    );
    f.uses(p.sequences[0], next);
    f.uses(next, skin);
    let c = p.file.composites();
    assert_eq!(c.tables.len(), 2);
    let outer = c.table(p.table).unwrap();
    let entry = c.entries(outer).nth(1).unwrap();
    assert_eq!((entry.kind, entry.table), (PlyKind::Laminate, Some(table)));
    assert!(near(outer.thickness.unwrap(), 0.375));
    assert_eq!(c.table(table).unwrap().part, Some(skin));
    let read = p.file.imported();
    assert_eq!(read.products.parts.len(), 1);
}

/// Two zones over three plies, as the practice's figure 9 draws them: zone 2 has no second ply.
#[test]
fn zones_that_share_plies() {
    let mut f = File::new();
    let (formation, part) = f.product("panel", "ply_laminate");
    let plies: Vec<u64> = (1..=3)
        .map(|i| {
            let (_, d) = f.product(&format!("Ply {i}"), "ply");
            f.thickness(d, 0.125, 1);
            d
        })
        .collect();
    let zones: Vec<u64> = ["Zone 1", "Zone 2"]
        .iter()
        .map(|z| {
            let t = f.definition("THICKNESS_LAMINATE_TABLE", "", z, formation);
            f.made_from(part, t);
            t
        })
        .collect();
    for (zone, chain) in [
        ("Zone 1", vec![zones[0], plies[0], plies[1], plies[2]]),
        ("Zone 2", vec![zones[1], plies[0], plies[2]]),
    ] {
        for pair in chain.windows(2) {
            f.uses_in(pair[0], pair[1], zone);
        }
    }
    let c = f.composites();
    assert_eq!(c.faults, []);
    assert_eq!(names(&c, &c.tables[0]), ["Ply 1", "Ply 2", "Ply 3"]);
    assert_eq!(names(&c, &c.tables[1]), ["Ply 1", "Ply 3"]);
    assert_eq!(c.tables[1].description, "Zone 2");
    assert!(near(c.tables[1].thickness.unwrap(), 0.25));
    // The next ply of a zone is no piece of the one before.
    assert!(c.plies.iter().all(|p| p.pieces.is_empty()));
    assert_eq!(f.imported().products.parts.len(), 1);
}

#[test]
fn a_percentage_table() {
    let mut f = File::new();
    let (formation, part) = f.product("panel", "ply_laminate");
    let table = f.definition("PERCENTAGE_LAMINATE_TABLE", "", "", formation);
    f.made_from(part, table);
    f.thickness(table, 2.0, 1);
    let one = f.add("(NAMED_UNIT(#11)RATIO_UNIT())");
    for (i, share) in [50.0, 25.0, 25.0].into_iter().enumerate() {
        // On the part's own formation, as the practice's figure 11 draws it.
        let d = f.definition("PRODUCT_DEFINITION", &format!("p{i}"), "", formation);
        f.uses(table, d);
        let m = f.add(format!(
            "MEASURE_REPRESENTATION_ITEM('percentage',RATIO_MEASURE({share:?}),#{one})"
        ));
        let rep = f.add(format!("REPRESENTATION('',(#{m}),#4)"));
        let p = f.add(format!("MATERIAL_PROPERTY('percentage','',#{d})"));
        f.add(format!("MATERIAL_PROPERTY_REPRESENTATION(#{p},#{rep},$)"));
    }
    let c = f.composites();
    let t = &c.tables[0];
    assert_eq!((t.kind, t.sequences.len()), (TableKind::Percentage, 1));
    assert_eq!(t.thickness, Some(2.0));
    let shares: Vec<_> = c.entries(t).filter_map(|p| p.percentage).collect();
    assert_eq!(shares, [50.0, 25.0, 25.0]);
    assert_eq!(names(&c, t), ["p0", "p1", "p2"]);
    assert_eq!(t.part, Some(part));
    assert_eq!(f.imported().products.parts.len(), 1);
    assert!(c.plies.iter().all(|p| p.kind == PlyKind::Percentage));
}

#[test]
fn a_ply_of_pieces() {
    let mut p = plate("PLY_LAMINATE", &FOUR[..1], 0.0);
    let f = &mut p.file;
    let (_, a) = f.product("piece a", "ply");
    let (_, b) = f.product("piece b", "ply");
    f.uses(p.plies[0], a);
    f.uses(a, b);
    let c = f.composites();
    let pieces: Vec<_> = c.plies[0]
        .pieces
        .iter()
        .map(|&i| c.plies[i].name.as_str())
        .collect();
    assert_eq!(pieces, ["piece a", "piece b"]);
    assert_eq!(names(&c, &c.tables[0]), ["P1"]);
    assert_eq!(f.imported().products.parts.len(), 1);
    // A chain of pieces that leads back ends where it does.
    let back = f.uses(b, a);
    let c = f.composites();
    assert_eq!(c.plies[0].pieces.len(), 2);
    assert_eq!(c.unread[0].entity, back);
    assert_eq!(c.unread[0].what, UnreadKind::PiecesLoop);
}

/// The placement `(x, z)` at `o` as records of a complex instance.
fn axes(f: &mut File, o: [f64; 3]) -> (String, String) {
    let o = f.point(o);
    let z = f.direction([0.0, 0.0, 1.0]);
    let x = f.direction([1.0, 0.0, 0.0]);
    (
        format!("AXIS2_PLACEMENT_3D(#{z},#{x})"),
        format!("PLACEMENT(#{o})"),
    )
}

#[test]
fn the_four_basis_directions() {
    let mut p = plate("PLY_LAMINATE", &FOUR[..1], 0.0);
    let table = p.table;
    let f = &mut p.file;
    // By a curve: a composite one with an offset in it, as the practice's example, and a
    // circle with offset and sense beside it, as its figure 18.
    let (a, b, m) = (
        f.point([0.0; 3]),
        f.point([10.0, 0.0, 0.0]),
        f.point([10.0, 5.0, 0.0]),
    );
    let ab = f.add(format!("POLYLINE('',(#{a},#{b}))"));
    let mb = f.add(format!("POLYLINE('',(#{m},#{b}))"));
    let first = f.add(format!("COMPOSITE_CURVE_SEGMENT(.CONTINUOUS.,.T.,#{ab})"));
    let second = f.add(format!(
        "COMPOSITE_CURVE_SEGMENT(.DISCONTINUOUS.,.F.,#{mb})"
    ));
    let item = f.add(format!(
        "(BOUNDED_CURVE()COMPOSITE_CURVE((#{first},#{second}),.F.)CURVE()CURVE_11()\
         GEOMETRIC_REPRESENTATION_ITEM()MEASURE_REPRESENTATION_ITEM()\
         MEASURE_WITH_UNIT(PLANE_ANGLE_MEASURE(15.),#10)REPRESENTATION_ITEM('guide'))"
    ));
    f.basis(table, item);
    let at = {
        let o = f.point([0.0; 3]);
        f.add(format!("AXIS2_PLACEMENT_3D('',#{o},$,$)"))
    };
    let circle = f.add(format!(
        "(CIRCLE(20.)CONIC(#{at})CURVE()CURVE_11()GEOMETRIC_REPRESENTATION_ITEM()\
         REPRESENTATION_ITEM('ring'))"
    ));
    let reverse = f.add("BOOLEAN_REPRESENTATION_ITEM('reverse',.T.)");
    let offset =
        f.add("MEASURE_REPRESENTATION_ITEM('fiber_11_offset',PLANE_ANGLE_MEASURE(5.),#10)");
    f.add(format!(
        "REPRESENTATION('',(#{circle},#{reverse},#{offset}),#4)"
    ));
    f.basis(table, circle);
    // On a cylinder, and from a centre.
    let v = f.direction([0.0, 0.0, 1.0]);
    let v = f.add(format!("VECTOR('',#{v},1.)"));
    let line = f.add(format!(
        "(CURVE()CYLINDRICAL_11()GEOMETRIC_REPRESENTATION_ITEM()LINE(#{b},#{v})\
         REPRESENTATION_ITEM(''))"
    ));
    f.basis(table, line);
    let (own, placed) = axes(f, [1.0, 2.0, 3.0]);
    let apex = f.add(format!(
        "({own}GEOMETRIC_REPRESENTATION_ITEM(){placed}POLAR_11()REPRESENTATION_ITEM('apex'))"
    ));
    f.basis(table, apex);
    let c = f.composites();
    assert_eq!(c.unread, []);
    let t = &c.tables[0];
    assert_eq!(t.rosettes, [0, 1, 2, 3, 4]);
    let of = |i: usize| &c.rosettes[i].basis;
    assert!(matches!(of(0), Basis::Placement(p) if p.origin == [0.0; 3]));
    let Basis::Curve {
        curve,
        offset,
        reverse,
    } = of(1)
    else {
        panic!("{:?}", of(1))
    };
    let senses: Vec<_> = curve.segments.iter().map(|s| s.same_sense).collect();
    assert_eq!((senses, *reverse), (vec![true, false], false));
    assert!(near(offset.to_degrees(), 15.0));
    let Basis::Curve {
        curve,
        offset,
        reverse,
    } = of(2)
    else {
        panic!("{:?}", of(2))
    };
    assert_eq!((curve.segments.len(), *reverse), (1, true));
    assert!(near(offset.to_degrees(), 5.0));
    assert!(matches!(of(3), Basis::Cylinder(l) if l.segments.len() == 1));
    assert!(matches!(of(4), Basis::Radial(p) if p.origin == [1.0, 2.0, 3.0]));
    let named: Vec<_> = c.rosettes.iter().map(|r| r.name.as_str()).collect();
    assert_eq!(named, ["main", "guide", "ring", "", "apex"]);
    // Only a placement gives one direction for a whole ply.
    let one: Vec<_> = c.rosettes.iter().map(|r| r.fibre(0.0).is_some()).collect();
    assert_eq!(one, [true, false, false, false, false]);
}

#[test]
fn what_is_not_read_is_listed() {
    let mut p = plate("PLY_LAMINATE", &FOUR[..1], 0.0);
    let f = &mut p.file;
    let array = f.add("POINT_ARRAY('',$)");
    let array = f.basis(p.table, array);
    let own = f.add("USER_DEFINED_11('rule')");
    let own = f.basis(p.table, own);
    let old = f.definition("PLY_LAMINATE_DEFINITION", "", "", p.formation);
    let (_, ply) = f.product("old ply", "ply");
    let s = f.definition("PLY_LAMINATE_SEQUENCE_DEFINITION", "", "", p.formation);
    f.uses(old, s);
    f.uses(s, ply);
    let smeared = f.definition("SMEARED_MATERIAL_DEFINITION", "", "", p.formation);
    let c = f.composites();
    let said: Vec<_> = c.unread.iter().map(|u| (u.entity, &u.what)).collect();
    assert_eq!(
        said,
        [
            (array, &UnreadKind::PointArray),
            (own, &UnreadKind::UserDefined),
            (old, &UnreadKind::OldTable("PLY_LAMINATE_DEFINITION")),
            (smeared, &UnreadKind::Smeared),
        ]
    );
    assert_eq!(c.tables.len(), 1);
    // The ply of an old table, which is only listed, is a part as every other product.
    let parts = f.imported().products.parts;
    let parts: Vec<_> = parts.iter().map(|p| p.definition).collect();
    assert_eq!(parts, [p.part, ply]);
}

#[test]
fn a_ply_as_curves_and_flat() {
    let mut p = plate("PLY_LAMINATE", &FOUR[..1], 0.0);
    let ply = p.plies[0];
    let f = &mut p.file;
    let points: Vec<String> = [[0.0, 0.0], [5.0, 0.0], [5.0, 4.0], [0.0, 0.0]]
        .into_iter()
        .map(|[x, y]| format!("#{}", f.point([x, y, 0.0])))
        .collect();
    let edge = f.add(format!("POLYLINE('',({}))", points.join(",")));
    let set = f.add(format!("GEOMETRIC_CURVE_SET('',(#{edge}))"));
    let rep = f.add(format!("SHAPE_REPRESENTATION('',(#{set}),#4)"));
    f.aspect(ply, "outer_edge", rep);
    f.aspect(ply, "manufacturing flat pattern ply shape", rep);
    let text = f.add("DESCRIPTIVE_REPRESENTATION_ITEM('','')");
    let rep = f.add(format!("SHAPE_REPRESENTATION('',(#{text}),#4)"));
    f.aspect(ply, "sector strategy point", rep);
    let c = f.composites();
    let kinds: Vec<_> = c.plies[0]
        .shapes
        .iter()
        .map(|s| (s.kind, s.manufacturing, s.curves.len()))
        .collect();
    assert_eq!(
        kinds,
        [
            (ShapeKind::Laid, false, 0),
            (ShapeKind::OuterEdge, false, 1),
            (ShapeKind::FlatPattern, true, 1),
            (ShapeKind::Other, false, 0),
        ]
    );
    assert_eq!(c.plies[0].shapes[3].name, "sector strategy point");
    assert_eq!(c.unread[0].entity, text);
}

#[test]
fn two_thicknesses_are_no_thickness() {
    let mut p = plate("PLY_LAMINATE", &FOUR[..1], 0.0);
    p.file.thickness(p.plies[0], 0.125, 1);
    assert_eq!(p.file.composites().plies[0].thickness, Some(0.125));
    p.file.thickness(p.plies[0], 0.2, 1);
    let c = p.file.composites();
    assert_eq!((c.plies[0].thickness, c.tables[0].thickness), (None, None));
    assert_eq!(c.unread[0].entity, p.plies[0]);
    assert_eq!(c.unread[0].what, UnreadKind::Thickness);
}

/// Without a unit the geometry is not read; a stated thickness has its own.
#[test]
fn a_context_without_units() {
    let p = plate("PLY_LAMINATE", &FOUR[..1], 0.0);
    let text = p
        .file
        .whole()
        .replace("GLOBAL_UNIT_ASSIGNED_CONTEXT((#1,#10,#3))", "");
    let ex = scx_p21::parse(&text).unwrap().exchange;
    let c = scx_step::composite::read(&ex, &ReadOptions::default());
    assert_eq!(c.rosettes[0].basis, Basis::Unread);
    assert!(c.plies[0].shapes[0].bodies.is_empty());
    assert!(c.tables[0].base_surface.is_none());
    assert_eq!(c.plies[0].thickness, Some(0.125));
    let assumed = scx_p21::units::Units { len: 1.0, ang: 1.0 };
    let c = scx_step::composite::read(&ex, &ReadOptions::default().assuming_units(assumed));
    assert_eq!(c.unread, []);
    assert_eq!(c.plies[0].shapes[0].bodies.len(), 1);
}

/// A ply's shape that is said to lie on the part's must not join the part.
#[test]
fn a_ply_founded_on_the_parts_shape_stays_out_of_it() {
    let mut p = plate("PLY_LAMINATE", &[], 0.0);
    let f = &mut p.file;
    let model = f.sheet([10.0, 10.0], 1.0);
    let rep = f.laid(model);
    let own = f
        .text
        .lines()
        .find(|l| l.contains("=MANIFOLD_SURFACE_SHAPE_REPRESENTATION('plate'"))
        .and_then(|l| l[1..].split('=').next()?.parse::<u64>().ok())
        .unwrap();
    f.add(format!(
        "SHAPE_REPRESENTATION_RELATIONSHIP('','',#{own},#{rep})"
    ));
    let s = f.definition("PLY_LAMINATE_SEQUENCE_DEFINITION", "", "", p.formation);
    f.uses(p.table, s);
    let (_, ply) = f.product("ply", "ply");
    f.uses(s, ply);
    f.aspect(ply, "laid ply shape", rep);
    let read = f.imported();
    assert_eq!((read.bodies.len(), read.products.placed.len()), (1, 1));
}

/// No record of a file may stop the read: each is dropped, then pointed at every other kind of
/// thing, and the read must end.
#[test]
fn damaged_files_are_read_to_an_end() {
    let p = plate("COMPOSITE_ASSEMBLY", &FOUR, 0.0);
    let text = p.file.whole();
    let lines: Vec<&str> = text.lines().collect();
    let data = lines.iter().position(|l| *l == "DATA;").unwrap() + 1;
    let run = |text: &str| {
        let ex = scx_p21::parse(text).unwrap().exchange;
        let c = scx_step::composite::read(&ex, &ReadOptions::default());
        for t in &c.tables {
            assert!(c.entries(t).count() <= 4);
        }
        // The read may refuse the file; it must not fail otherwise.
        drop(scx_step::read(&ex, &ReadOptions::default()));
    };
    for at in data..lines.len() - 2 {
        let mut cut = lines.clone();
        cut.remove(at);
        run(&cut.join("\n"));
    }
    // Every reference of a record, one record at a time, made one to the record itself, to the
    // table and to a point.
    for at in data..lines.len() - 2 {
        let (id, _) = lines[at].split_once('=').unwrap();
        for to in [id, &format!("#{}", p.table), "#40"] {
            let (head, body) = lines[at].split_once('=').unwrap();
            let mut out = String::new();
            let mut rest = body;
            while let Some(i) = rest.find('#') {
                out.push_str(&rest[..i]);
                out.push_str(to);
                rest = rest[i + 1..].trim_start_matches(|c: char| c.is_ascii_digit());
            }
            out.push_str(rest);
            let line = format!("{head}={out}");
            let mut bent = lines.clone();
            bent[at] = &line;
            run(&bent.join("\n"));
        }
    }
}

/// Tables that share a long chain cannot make a small file cost much: past the limit a table is
/// a fault.
#[test]
fn many_tables_over_one_chain_are_bounded() {
    let mut f = File::new();
    let (formation, _) = f.product("panel", "ply_laminate");
    let mut at = f.definition("PLY_LAMINATE_SEQUENCE_DEFINITION", "", "", formation);
    let first = at;
    for _ in 0..2_000 {
        let s = f.definition("PLY_LAMINATE_SEQUENCE_DEFINITION", "", "", formation);
        f.uses(at, s);
        at = s;
    }
    for _ in 0..1_000 {
        let t = f.definition("PLY_LAMINATE_TABLE", "", "", formation);
        f.uses(t, first);
    }
    let c = f.composites();
    assert_eq!(c.tables.len() + c.faults.len(), 1_000);
    assert!(c.faults.iter().all(|f| f.why == Fault::TooMany));
    assert!(!c.faults.is_empty() && !c.tables.is_empty());
}

/// A stock material whose product has no name goes by the one it states, and says so where that one
/// is too long to be given.
#[test]
fn a_stock_materials_name_that_is_too_long_is_said_to_be_there() {
    for (bytes, long) in [(4096, false), (4097, true)] {
        let mut p = plate("PLY_LAMINATE", &FOUR[..1], 0.0);
        let f = &mut p.file;
        let stock = f.composites().materials[0].definition;
        f.text = f
            .text
            .replace("PRODUCT('carbon tape','carbon tape'", "PRODUCT('',''");
        let own = "x".repeat(bytes);
        let item = f.add(format!("DESCRIPTIVE_REPRESENTATION_ITEM('','{own}')"));
        let rep = f.add(format!("REPRESENTATION('material name',(#{item}),#4)"));
        let property = f.add(format!(
            "PROPERTY_DEFINITION('material property','material name',#{stock})"
        ));
        f.add(format!(
            "PROPERTY_DEFINITION_REPRESENTATION(#{property},#{rep})"
        ));
        let read = f.composites();
        let [m] = &read.materials[..] else {
            panic!("{:?}", read.materials)
        };
        assert_eq!(m.name_too_long, long, "{bytes}");
        assert_eq!(m.name, if long { "" } else { &own }, "{bytes}");
    }
}
