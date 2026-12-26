// Written for solidcorex. Apache-2.0.
//! Layers written beside an assembly: the parts and places stay, and the layers come back.

use scx_brep::Document;
use scx_brep::op::PlainCx;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_p21::protocol::Ap242Edition;
use scx_step::composite::{Basis, PlyKind, TableKind, read};
use scx_step::ids::Version;
use scx_step::material::{self, Target};
use scx_step::tessellated::NotPart;
use scx_step::write::composite::{Composite, Ply, Sequence, Stock, Table};
use scx_step::write::{
    Body, BodyCause, Child, CompositeCause, IdCause, Identifier, Ids, Material, Mesh, MeshFace,
    Omitted, Part, WriteError, WriteOptions, write, write_composite,
};
use scx_step::{ImportWarning, Imported, ReadOptions};

use super::file::{FOUR, plate};
use super::read::built_area;
use super::write::{UP, all_match, four, near, sheet, sheets, strict, written};

fn frame(o: [f64; 3], x: [f64; 3]) -> Frame {
    let v = |[x, y, z]: [f64; 3]| Vec3::new(x, y, z);
    Frame::new(Point3::new(o[0], o[1], o[2]), v([0.0, 0.0, 1.0]), v(x)).unwrap()
}

/// An assembly with a plate in it twice, the plate a laminate of four plies whose basis is turned
/// by 30 degrees: beside the layers the file has the parts, bodies and places it has without them.
#[test]
fn a_laminate_placed_twice_comes_back_beside_its_assembly() {
    let doc = Document::default();
    let block = |size: [f64; 3]| {
        let size = size.map(Length::from_mm);
        let made = scx_make::block(&Frame::WORLD, size, &mut PlainCx::new().cx(&doc));
        made.unwrap().body
    };
    let (rib, plate) = (block([10.0, 10.0, 5.0]), block([200.0, 100.0, 0.5]));
    let child = |placement| Child::new(1, placement);
    let part = |name, body, children| Part {
        name,
        bodies: vec![Body::new(name, body)],
        children,
        ..Part::default()
    };
    let on = vec![
        child(frame([0.0, 0.0, 5.0], [1.0, 0.0, 0.0])),
        child(frame([0.0, 0.0, 50.0], [0.0, 1.0, 0.0])),
    ];
    let parts = [part("rib", &rib, on), part("plate", &plate, vec![])];
    let sheets = sheets();
    let mut c = four(&sheets);
    c.tables[0].part = 1;
    let turned = 30.0_f64.to_radians();
    let (sin, cos) = scx_num::fmath::sin_cos(turned);
    let mut at = UP;
    at.ref_direction = Some([cos, sin, 0.0]);
    c.rosettes[0].basis = Basis::Placement(at);

    let opts = WriteOptions::default();
    let plain = write(&parts, 0, &opts, &mut PlainCx::new().cx(&doc)).unwrap();
    let plain = scx_p21::parse(&plain.into_parts().0.text).unwrap().exchange;
    let ex = written(&parts, &c, &strict()).unwrap();
    let import = |ex| scx_step::read(ex, &ReadOptions::default()).unwrap();
    let (before, with) = (import(&plain), import(&ex));
    assert_eq!(before.report.warnings, []);
    let [ImportWarning::PliesNotParts { bodies, .. }] = &with.report.warnings[..] else {
        panic!("{:?}", with.report.warnings);
    };
    assert_eq!((bodies.len(), with.layers.len()), (4, 4));
    let of = |i: &Imported| {
        let bodies: Vec<_> = i.bodies.iter().map(|b| (b.name.clone(), b.kind)).collect();
        let parts: Vec<_> = i.products.parts.iter().map(|p| p.name.clone()).collect();
        let places: Vec<_> = i.products.placed.iter().map(|p| p.world).collect();
        (bodies, parts, places)
    };
    assert_eq!(of(&with), of(&before));
    assert_eq!(with.products.placed.len(), 3);
    let areas: Vec<f64> = with.bodies.iter().map(|b| built_area(&ex, b)).collect();
    // 2 (10 10 + 10 5 + 10 5) and 2 (200 100 + 200 0.5 + 100 0.5).
    for (area, truth) in areas.iter().zip([400.0, 40_300.0]) {
        assert!((area - truth).abs() < 1e-6 * truth, "{areas:?}");
    }
    let c = read(&ex, &ReadOptions::default());
    assert_eq!((&c.faults[..], &c.unread[..]), (&[][..], &[][..]));
    let t = &c.tables[0];
    let plate = with.products.parts.iter().find(|p| p.name == "plate");
    assert_eq!((c.tables.len(), t.part), (1, plate.map(|p| p.definition)));
    assert!(near(t.thickness.unwrap(), 0.5));
    for (p, angle) in c.entries(t).zip([0.0, 45.0, -45.0, 90.0]) {
        let f = c.fibre(t, p).unwrap();
        let truth = (30.0_f64 + angle).to_radians();
        assert!((scx_num::fmath::atan2(f.y, f.x) - truth).abs() < 1e-12);
    }
    assert!(all_match(&ex, &c) > 0);
}

/// A laminate that is a layer of the plate and has a mesh and an identifier (rows of #457, #463 and
/// #469 together), with and without a place of its own. In edition 4 all of it is in the file and the
/// parts, bodies and places are those of the file without layers. In edition 3 the file is the one
/// without layers byte for byte: the laminate and its mesh are in it only by their own place, and
/// the identifier is left out.
#[test]
fn a_laminate_as_a_layer_brings_its_mesh_and_identifier_with_it() {
    const UUID: &str = "00000001-1111-5222-8333-444444444444";
    let doc = Document::default();
    let sheets = sheets();
    let (plate, skin) = (sheet(0.0), sheet(0.0));
    let part = |name, body, children| Part {
        name,
        bodies: vec![Body::new(name, body)],
        children,
        ..Part::default()
    };
    let corner = |x, y| Point3::new(x, y, 0.0);
    let mut mesh = Mesh::new(
        "drawn",
        vec![corner(0.0, 0.0), corner(200.0, 0.0), corner(0.0, 100.0)],
        vec![MeshFace::new(vec![[0, 1, 2]])],
    );
    mesh.part = 1;
    let mut c = four(&sheets);
    c.tables[0].part = 1;
    c.plies.push(Ply {
        part: Some(1),
        ..Ply::new(PlyKind::Laminate, "")
    });
    c.tables.push(Table {
        part: 0,
        kind: TableKind::CompositeAssembly,
        name: "table 2",
        description: "",
        sequences: vec![Sequence {
            name: "S1",
            entries: vec![4],
        }],
        thickness: None,
        base: None,
        rosettes: Vec::new(),
    });
    let opts = |ids: bool| {
        let on = vec![scx_step::write::Target::Product { part: 1 }];
        let identifiers = vec![Identifier {
            uuid: UUID.to_owned(),
            version: Version::V5,
            on,
        }];
        let o = WriteOptions::default().with_meshes(vec![mesh.clone()]);
        let relationships = Vec::new();
        let ids = ids.then_some(Ids {
            identifiers,
            relationships,
        });
        match ids {
            Some(ids) => o.identifying(ids),
            None => o,
        }
    };
    for placed in [false, true] {
        let on = placed.then(|| Child::new(1, frame([0.0, 0.0, 5.0], [1.0, 0.0, 0.0])));
        let parts = [
            part("plate", &plate, on.into_iter().collect()),
            part("skin", &skin, vec![]),
        ];
        let layered = |o: &WriteOptions| {
            write_composite(&parts, 0, &c, o, &mut PlainCx::new().cx(&doc)).unwrap()
        };
        let plain = |o: &WriteOptions| write(&parts, 0, o, &mut PlainCx::new().cx(&doc)).unwrap();
        let import = |text: &str| {
            let ex = scx_p21::parse(text).unwrap().exchange;
            scx_step::read(&ex, &ReadOptions::default()).unwrap()
        };

        let w = layered(&opts(true));
        assert_eq!((w.edition, &w.omitted[..]), (Ap242Edition::Fourth, &[][..]));
        assert_eq!(w.meshes.len(), 1, "placed {placed}");
        let text = w.into_parts().0.text;
        assert_eq!(text.matches(UUID).count(), 1, "placed {placed}");
        let before = plain(&opts(false));
        assert_eq!(before.meshes.len(), usize::from(placed));
        let (with, before) = (import(&text), import(&before.into_parts().0.text));
        let of = |i: &Imported| {
            let bodies: Vec<_> = i.bodies.iter().map(|b| (b.name.clone(), b.kind)).collect();
            let parts: Vec<_> = i.products.parts.iter().map(|p| p.name.clone()).collect();
            let places: Vec<_> = i.products.placed.iter().map(|p| p.world).collect();
            (bodies, parts, places, i.products.meshes.len())
        };
        assert_eq!(of(&with), of(&before), "placed {placed}");
        let marks: Vec<_> = with.meshes.iter().map(|m| m.of).collect();
        let mark = (!placed).then_some(NotPart::Layer);
        assert_eq!(marks, [mark], "placed {placed}");
        let ex = scx_p21::parse(&text).unwrap().exchange;
        let read = read(&ex, &ReadOptions::default());
        assert_eq!((&read.faults[..], read.tables.len()), (&[][..], 2));

        let third = |ids| opts(ids).in_edition(Ap242Edition::Third);
        let w = layered(&third(true));
        assert_eq!(w.meshes.len(), usize::from(placed), "placed {placed}");
        let [
            (_, Omitted::Composite { .. }),
            (_, Omitted::Composite { .. }),
            (_, Omitted::Id { cause, .. }),
        ] = &w.omitted[..]
        else {
            panic!("placed {placed}: {:?}", w.omitted);
        };
        if placed {
            let first = Ap242Edition::Fourth;
            assert_eq!(*cause, IdCause::Edition { first });
        }
        let text = w.into_parts().0.text;
        assert!(!text.contains(UUID), "placed {placed}");
        assert_eq!(text, plain(&third(false)).into_parts().0.text);
    }
}

/// What a reader would not give back is left out, each by its cause: a material in the category of
/// a part or ply, and a side of the base surface past the size of a coordinate.
#[test]
fn a_category_and_a_side_that_do_not_read_leave_the_table_out() {
    let sheets = sheets();
    let b = sheet(0.0);
    let cause = |change: &dyn Fn(&mut Composite<'_>)| {
        let mut c = four(&sheets);
        change(&mut c);
        written(&super::write::parts(&b), &c, &strict()).unwrap_err()
    };
    for category in ["part", "ply", " Ply "] {
        let e = cause(&|c| c.materials[0].category = category);
        let cause = CompositeCause::Category { material: 0 };
        assert_eq!(e, WriteError::Composite { cause }, "{category}");
    }
    let e = cause(&|c| c.tables[0].base.as_mut().unwrap().1 = [0.0, 0.0, 1e20]);
    let cause = CompositeCause::Base { table: 0 };
    assert_eq!(e, WriteError::Composite { cause });
    // Other categories, blank or not of the practice, come back as they are.
    for category in ["", "stock_core", "of our own"] {
        let mut c = four(&sheets);
        c.materials[0].category = category;
        let ex = written(&super::write::parts(&b), &c, &strict()).unwrap();
        let r = read(&ex, &ReadOptions::default());
        assert_eq!(r.materials[0].category, category);
    }
}

/// An assembly table on part 0 whose layers are `layers` times the laminate that part 1 is, and a
/// ply table of one ply on part 1.
fn skinned(layers: usize) -> Composite<'static> {
    let table = |part, kind, entries: Vec<usize>| Table {
        part,
        kind,
        name: "t",
        description: "",
        sequences: entries
            .into_iter()
            .map(|e| Sequence {
                name: "s",
                entries: vec![e],
            })
            .collect(),
        thickness: None,
        base: None,
        rosettes: Vec::new(),
    };
    Composite {
        plies: vec![
            Ply {
                part: Some(1),
                ..Ply::new(PlyKind::Laminate, "lam")
            },
            Ply::new(PlyKind::Ply, "ply"),
        ],
        tables: vec![
            table(0, TableKind::CompositeAssembly, vec![0; layers]),
            table(1, TableKind::Ply, vec![1]),
        ],
        ..Composite::default()
    }
}

/// The material of a part that is a layer is the part's, and no stock of a table: the file states
/// what is read, with the ply's own stock or none, and with the laminate used once or twice.
#[test]
fn a_laminates_own_material_is_the_parts() {
    let b = sheet(0.0);
    let base = Material {
        name: "base".to_owned(),
        density: 7.8,
    };
    let body = |material| Body {
        material,
        ..Body::new("b", &b)
    };
    let part = |name, material| Part {
        name,
        bodies: vec![body(material)],
        ..Part::default()
    };
    let parts = [part("whole", None), part("lam", Some(&base))];
    for layers in [1, 2] {
        for stock in [false, true] {
            let mut c = skinned(layers);
            if stock {
                c.materials = vec![Stock {
                    id: "T",
                    name: "tape",
                    category: "filament_assembly",
                    density: Some(1.6),
                }];
                c.plies[1].material = Some(0);
            }
            let ex = written(&parts, &c, &strict()).unwrap();
            let r = read(&ex, &ReadOptions::default());
            assert_eq!((&r.faults[..], &r.unread[..]), (&[][..], &[][..]));
            assert!(all_match(&ex, &r) > 0);
            let materials: Vec<_> = r.materials.iter().map(|m| m.name.as_str()).collect();
            assert_eq!(materials, if stock { vec!["tape"] } else { vec![] });
            assert!(r.materials.iter().all(|m| near(m.density.unwrap(), 1.6)));
            let of = |kind| r.plies.iter().find(|p| p.kind == kind).unwrap();
            let lam = of(PlyKind::Laminate);
            assert_eq!(lam.material, None);
            assert_eq!(of(PlyKind::Ply).material, stock.then_some(0));
            let whole = r.tables.iter().find(|t| t.kind != TableKind::Ply);
            assert_eq!(whole.unwrap().sequences.len(), layers);
            // The part has it still, by its name and density.
            let stated = material::read(&ex);
            let own = stated
                .iter()
                .find(|s| s.target == Target::Definition(lam.definition))
                .unwrap();
            assert_eq!(own.name.as_deref(), Some("base"));
            assert!(near(own.density.unwrap(), 7.8));
        }
    }
}

/// A material stated of a ply itself, and no stock it is made from, is the ply's.
#[test]
fn a_plys_own_material_is_its_stock() {
    let mut p = plate("PLY_LAMINATE", &FOUR[..1], 0.0);
    let f = &mut p.file;
    let (_, ply) = f.product("own", "ply");
    f.uses(p.sequences[0], ply);
    let item = f.add("DESCRIPTIVE_REPRESENTATION_ITEM('glass','glass')");
    let rep = f.add(format!("REPRESENTATION('material name',(#{item}),#4)"));
    f.property("material property", ply, rep);
    let c = f.composites();
    let own = c.plies.iter().find(|p| p.definition == ply).unwrap();
    assert_eq!(c.materials[own.material.unwrap()].name, "glass");
}

/// In an edition without layers a part used as a layer alone is not in the file, and nothing of it
/// refuses it; one that is placed too is.
#[test]
fn a_part_no_table_uses_any_more_refuses_nothing() {
    let doc = Document::default();
    let b = sheet(0.0);
    let bad = Material {
        name: "bad".to_owned(),
        density: -2.0,
    };
    let part = |name, material| Part {
        name,
        bodies: vec![Body {
            material,
            ..Body::new("b", &b)
        }],
        ..Part::default()
    };
    let mut parts = [part("whole", None), part("lam", Some(&bad))];
    let c = skinned(1);
    let third = WriteOptions::default().in_edition(Ap242Edition::Third);
    let write_c = |parts: &[Part<'_>], opts: &WriteOptions| {
        write_composite(parts, 0, &c, opts, &mut PlainCx::new().cx(&doc))
    };
    let w = write_c(&parts, &third).unwrap();
    assert_eq!((w.omitted.len(), &w.needing[..]), (2, &[][..]));
    let plain = write(&parts, 0, &third, &mut PlainCx::new().cx(&doc)).unwrap();
    assert_eq!(w.into_parts().0.text, plain.into_parts().0.text);
    let density = WriteError::Body {
        part: 1,
        body: 0,
        cause: BodyCause::Density,
    };
    // The layer is in the file of the fourth, named or not.
    let fourth = WriteOptions::default().in_edition(Ap242Edition::Fourth);
    for opts in [WriteOptions::default(), fourth] {
        assert_eq!(write_c(&parts, &opts).unwrap_err(), density);
    }
    parts[0].children = vec![Child::new(1, Frame::WORLD)];
    assert_eq!(write_c(&parts, &third).unwrap_err(), density);
}
