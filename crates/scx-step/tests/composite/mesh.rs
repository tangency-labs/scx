// Written for solidcorex. Apache-2.0.
//! A ply whose shape is a mesh: it is no part's, and says so.

use scx_brep::Document;
use scx_brep::op::PlainCx;
use scx_step::ReadOptions;
use scx_step::tessellated::{NotPart, tessellated};

use super::file::{FOUR, File, Plate, plate};

/// A tetrahedron of 10 mm.
fn mesh(f: &mut File) -> u64 {
    let points = f.add("COORDINATES_LIST('',4,((0.,0.,0.),(10.,0.,0.),(0.,10.,0.),(0.,0.,10.)))");
    f.add(format!(
        "TRIANGULATED_SURFACE_SET('',#{points},4,(),(),((1,3,2),(1,2,4),(2,3,4),(1,4,3)))"
    ))
}

/// A representation of `items`.
fn shows(f: &mut File, items: &str) -> u64 {
    f.add(format!("TESSELLATED_SHAPE_REPRESENTATION('',({items}),#4)"))
}

/// What each mesh of `f` is of, in entity order. Every one reads.
fn of(f: &File) -> Vec<(u64, Option<NotPart>)> {
    let read = tessellated(&f.exchange(), &ReadOptions::default(), &Document::default());
    assert!(
        read.iter()
            .all(|t| t.mesh.as_ref().unwrap().triangles().len() == 4)
    );
    read.iter().map(|t| (t.entity, t.of)).collect()
}

fn one_ply() -> Plate {
    plate("PLY_LAMINATE", &FOUR[..1], 0.0)
}

/// Each way a ply's shape gives its mesh: an aspect of it, the whole shape, a representation
/// related to that, and one it maps.
#[test]
fn a_plys_mesh_is_a_layers() {
    for how in 0..4 {
        let mut p = one_ply();
        let f = &mut p.file;
        let item = mesh(f);
        let rep = shows(f, &format!("#{item}"));
        let o = f.point([0.0; 3]);
        let at = f.add(format!("AXIS2_PLACEMENT_3D('',#{o},$,$)"));
        let (_, ply) = f.product("meshed", "ply");
        f.uses(p.sequences[0], ply);
        match how {
            0 => {
                f.aspect(ply, "laid ply shape", rep);
            }
            1 => f.shape(ply, rep),
            2 => {
                let whole = f.add(format!("SHAPE_REPRESENTATION('',(#{at}),#4)"));
                f.add(format!(
                    "SHAPE_REPRESENTATION_RELATIONSHIP('','',#{whole},#{rep})"
                ));
                f.shape(ply, whole);
            }
            _ => {
                let map = f.add(format!("REPRESENTATION_MAP(#{at},#{rep})"));
                let mapped = f.add(format!("MAPPED_ITEM('',#{map},#{at})"));
                let whole = shows(f, &format!("#{mapped}"));
                f.aspect(ply, "laid ply shape", whole);
            }
        }
        assert_eq!(of(f), [(item, Some(NotPart::Layer))], "{how}");
    }
}

/// A mesh that something else than a layer lists too is no layer's alone: a part's own shape, an
/// aspect of a part, a complex representation, and one that no product has.
#[test]
fn a_mesh_a_part_lists_too_is_the_parts() {
    for how in 0..5 {
        let mut p = one_ply();
        let f = &mut p.file;
        let item = mesh(f);
        let alone = mesh(f);
        let rep = shows(f, &format!("#{item}"));
        f.aspect(p.plies[0], "laid ply shape", rep);
        let own = shows(f, &format!("#{alone}"));
        f.aspect(p.plies[0], "outer edge", own);
        let (_, part) = f.product("part", "part");
        match how {
            0 => {
                let rep = shows(f, &format!("#{item}"));
                f.shape(part, rep);
            }
            1 => {
                let rep = shows(f, &format!("#{item}"));
                f.aspect(part, "face", rep);
            }
            2 => {
                f.aspect(part, "face", rep);
            }
            3 => {
                let rep = f.add(format!(
                    "(REPRESENTATION('',(#{item}),#4)SHAPE_REPRESENTATION()\
                     TESSELLATED_SHAPE_REPRESENTATION())"
                ));
                f.shape(part, rep);
            }
            _ => {
                shows(f, &format!("#{item}"));
            }
        }
        assert_eq!(
            of(f),
            [(item, None), (alone, Some(NotPart::Layer))],
            "{how}"
        );
    }
}

/// With no table that is read there are no layers: the file with its table under the old name,
/// whose plies stay parts, and one that has no table.
#[test]
fn without_a_table_no_mesh_is_a_layers() {
    let mut p = one_ply();
    let item = mesh(&mut p.file);
    let rep = shows(&mut p.file, &format!("#{item}"));
    p.file.aspect(p.plies[0], "laid ply shape", rep);
    assert_eq!(of(&p.file), [(item, Some(NotPart::Layer))]);
    p.file.text = p
        .file
        .text
        .replace("PLY_LAMINATE_TABLE", "PLY_LAMINATE_DEFINITION");
    assert_eq!(of(&p.file), [(item, None)]);

    let mut f = File::new();
    let (_, whole) = f.product("whole", "part");
    let (_, part) = f.product("part", "part");
    f.uses(whole, part);
    let item = mesh(&mut f);
    let rep = shows(&mut f, &format!("#{item}"));
    f.shape(part, rep);
    assert_eq!(of(&f), [(item, None)]);
}

/// The import's lists say the same: the mesh only a ply lists stays in them, marked, and the tree
/// places it nowhere; the one a part lists too is not marked and is placed with that part, once.
#[test]
fn an_import_places_a_shared_mesh_with_its_part_and_a_plys_nowhere() {
    let mut p = one_ply();
    let f = &mut p.file;
    let (shared, alone) = (mesh(f), mesh(f));
    let both = shows(f, &format!("#{shared},#{alone}"));
    f.shape(p.plies[0], both);
    let (_, part) = f.product("panel", "part");
    let own = shows(f, &format!("#{shared}"));
    f.shape(part, own);

    let layer = Some(NotPart::Layer);
    let doc = Document::default();
    let read = scx_step::read(&f.exchange(), &ReadOptions::default()).unwrap();
    let of: Vec<_> = read.meshes.iter().map(|m| (m.entity, m.of)).collect();
    assert_eq!(of, [(shared, None), (alone, layer)]);
    let placed: Vec<_> = read.products.meshes.iter().collect();
    assert_eq!(placed.len(), 1);
    assert_eq!(placed[0].mesh, shared);
    let instance = &read.products.instances[placed[0].instance];
    assert_eq!(read.products.parts[instance.part].definition, part);

    let import = scx_step::import(
        &f.exchange(),
        &ReadOptions::default(),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap();
    let of: Vec<_> = import.meshes.iter().map(|m| (m.entity, m.of)).collect();
    assert_eq!(of, [(shared, None), (alone, layer)]);
    assert!(import.meshes.iter().all(|m| m.mesh.is_ok()));
}
