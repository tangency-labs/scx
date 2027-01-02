// Written for solidcorex. Apache-2.0.
//! Opting into a single primitive in place of its boundary (issue 705).

use std::collections::BTreeSet;
use std::f64::consts::PI;
use std::sync::Arc;

use scx_boolean::{BooleanOp, boolean};
use scx_num::cert::{Basis, Recorded};
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_step::ids::Version;
use scx_step::material::{self, Target};
use scx_step::pmi::{Datum, Item, On, Pmi};
use scx_step::validation::{self, Quantity};
use scx_step::write::{
    Attribute, Child, Drawn, FileNames, Identifier, Ids, LengthUnit, Material, Mesh, Omitted, Part,
    PrimitiveCause, WriteError, plan, plan_files, write, write_files,
};
use scx_surface::Surface;

use super::*;

fn imported(place: Place, record: &str) -> (Brep, Solid) {
    let records = format!("{}#40={record};", place.records());
    let got = read(&part(Unit::Mm, "#40", &records));
    let [built] = &got.built[..] else {
        panic!("{:?}", got.unbuilt);
    };
    (
        built.body.clone(),
        built.source_solid.as_ref().unwrap().solid,
    )
}

#[test]
fn each_placed_primitive_comes_back_as_one_solid() {
    for (record, volume) in [
        ("BLOCK('',#30,10.,20.,30.)", 6000.0),
        ("RIGHT_CIRCULAR_CYLINDER('',#31,20.,5.)", 500.0 * PI),
        (
            "RIGHT_CIRCULAR_CONE('',#31,9.,2.,0.3217505543966422)",
            117.0 * PI,
        ),
        ("SPHERE('',6.,#32)", 288.0 * PI),
        ("TORUS('',#31,10.,2.)", 80.0 * PI * PI),
        ("RIGHT_ANGULAR_WEDGE('',#30,10.,20.,30.,4.)", 4200.0),
    ] {
        let (body, solid) = imported(TURNED, record);
        let opts = WriteOptions::default().with_primitive(0, 0, solid);
        let out = run(|cx| write_bodies("part", &[Body::new(NAME, &body)], &opts, cx)).unwrap();
        assert!(out.omitted.is_empty(), "{record}: {:?}", out.omitted);
        assert!(out.faces[0][0].is_empty());
        let file = out.into_parts().0;
        let ex = exchange(&file.text);
        let count = |kind| ex.instances().filter(|(_, e)| e.name() == kind).count();
        assert_eq!(count("CSG_SHAPE_REPRESENTATION"), 1);
        assert_eq!(count("CSG_SOLID"), 1);
        assert_eq!(count(record.split_once('(').unwrap().0), 1);
        assert_eq!(count("MANIFOLD_SOLID_BREP"), 0);
        let got = read(&file.text);
        let [b] = &got.built[..] else {
            panic!("{record}: {:?}", got.unbuilt);
        };
        assert_eq!(b.name, NAME);
        assert_eq!(b.source_solid.as_ref().unwrap().solid, solid);
        assert!(b.body.same_content(&body), "{record}");
        let m = measure(&b.body);
        near(m.volume, volume, volume, record);
        source::fits(&solid, &m, record);
    }
}

/// Keep the imported block's construction across a through hole and, separately,
/// a move that changes neither area nor volume. Neither file may keep the block.
#[test]
fn a_stale_construction_leaves_the_edited_boundary_and_its_entity_numbers_alone() {
    let (body, solid) = imported(PLAIN, "BLOCK('',#30,10.,20.,30.)");
    let at = Frame::new(Point3::new(5., 10., -1.), Vec3::Z, Vec3::X).unwrap();
    let tool = run(|cx| scx_make::cylinder(&at, Length::from_mm(2.), Length::from_mm(32.), cx))
        .unwrap()
        .body;
    let drilled = run(|cx| boolean(&body, &tool, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let doc = Document::default();
    let mut edit = body.edit();
    edit.transform(&Affine::translation(Vec3::new(50., 0., 0.)), &doc)
        .unwrap();
    let moved = edit.finish(&doc).map_err(|u| u.cause).unwrap().0;
    for (edited, volume, x) in [(&drilled, 6000. - 120. * PI, 5.), (&moved, 6000., 55.)] {
        let parts = [Part {
            bodies: vec![Body::new(NAME, edited)],
            ..Part::default()
        }];
        let plain = WriteOptions::default();
        let ordinary = run(|cx| write(&parts, 0, &plain, cx)).unwrap();
        let opts = plain.with_primitive(0, 0, solid);
        let preview = run(|cx| plan(&parts, 0, &opts, cx)).unwrap();
        let out = run(|cx| write(&parts, 0, &opts, cx)).unwrap();
        assert_eq!(preview.omitted, out.omitted);
        assert_eq!(
            out.omitted,
            [(
                0,
                Omitted::Primitive {
                    body: 0,
                    cause: PrimitiveCause::Mismatch
                }
            )]
        );
        let text = out.into_parts().0.text;
        assert_eq!(text, ordinary.into_parts().0.text);
        assert!(text.contains("MANIFOLD_SOLID_BREP"));
        assert!(!text.contains("CSG_SOLID"));
        let got = read(&text);
        assert_eq!(got.built.len(), 1);
        let m = measure(&got.built[0].body);
        near(m.volume, volume, volume, "edited volume");
        near(m.centroid().unwrap().x, x, 60., "edited position");
    }
}

#[test]
fn two_occurrences_share_one_construction_in_the_parts_frame() {
    let (body, solid) = imported(PLAIN, "BLOCK('',#30,10.,20.,30.)");
    let turned = Frame::new(Point3::new(50., 0., 0.), Vec3::Z, Vec3::Y).unwrap();
    let parts = [
        Part {
            name: "assembly",
            children: vec![Child::new(1, Frame::WORLD), Child::new(1, turned)],
            ..Part::default()
        },
        Part {
            name: "block",
            bodies: vec![Body::new(NAME, &body)],
            ..Part::default()
        },
    ];
    let opts = WriteOptions::default().with_primitive(1, 0, solid);
    let out = run(|cx| write(&parts, 0, &opts, cx)).unwrap();
    let got = read(&out.into_parts().0.text);
    let [b] = &got.built[..] else {
        panic!("{:?}", got.unbuilt);
    };
    assert_eq!(b.source_solid.as_ref().unwrap().solid, solid);
    let centre = measure(&b.body).centroid().unwrap();
    let mut copies: Vec<_> = got
        .read
        .products
        .placements_of(b.entity)
        .map(|p| p.world.placed().unwrap().apply(centre))
        .collect();
    copies.sort_by(|a, b| a.x.total_cmp(&b.x));
    assert_eq!(copies.len(), 2);
    assert!(copies[0].distance(Point3::new(5., 10., 15.)) < 1e-9);
    assert!(copies[1].distance(Point3::new(40., 5., 15.)) < 1e-9);

    // The part has index zero in its own file.
    let names = FileNames::of_parts("assembly.stp", &parts);
    let files = run(|cx| write_files(&parts, 0, &names, &opts, cx)).unwrap();
    assert_eq!(files.parts.len(), 1);
    let part = files.parts.into_iter().next().unwrap();
    assert!(part.written.into_parts().0.text.contains("CSG_SOLID"));
}

#[test]
fn a_construction_never_displaces_a_named_face_or_a_neighbour() {
    let (block, solid) = imported(PLAIN, "BLOCK('',#30,10.,20.,30.)");
    let (ball, sphere) = imported(TURNED, "SPHERE('',2.,#32)");
    let opts = WriteOptions::default()
        .with_primitive(0, 0, solid)
        .with_primitive(0, 1, sphere)
        .naming_faces(block.faces().take(1).map(|f| FaceName {
            part: 0,
            body: 0,
            face: f.id(),
            name: "datum face".to_owned(),
        }));
    let bodies = [Body::new("block", &block), Body::new("sphere", &ball)];
    let out = run(|cx| write_bodies("part", &bodies, &opts, cx)).unwrap();
    let left = Omitted::Primitive {
        body: 0,
        cause: PrimitiveCause::BoundaryNeeded,
    };
    assert_eq!(out.omitted, [(0, left)]);
    let text = out.into_parts().0.text;
    assert!(text.contains("ADVANCED_FACE('datum face'"));
    assert!(text.contains("MANIFOLD_SOLID_BREP('block'"));
    assert!(text.contains("CSG_SOLID('sphere'"));
    let got = read(&text);
    assert_eq!(got.built.len(), 2);
    assert_eq!(
        got.built
            .iter()
            .filter(|b| b.source_solid.is_some())
            .count(),
        1
    );
}

#[test]
fn an_unusable_request_leaves_no_records_behind() {
    let (body, _) = imported(PLAIN, "BLOCK('',#30,10.,20.,30.)");
    let bodies = [Body::new(NAME, &body)];
    let write = |opts: &WriteOptions| run(|cx| write_bodies("part", &bodies, opts, cx)).unwrap();
    let plain = write(&WriteOptions::default()).into_parts().0.text;
    assert!(!plain.contains("CSG_SOLID"));
    let invalid = Solid::Sphere {
        radius: -1.,
        centre: [0.; 3],
    };
    for (solid, cause) in [
        (invalid, PrimitiveCause::Unverified),
        (Solid::Csg { root: 40 }, PrimitiveCause::NotPrimitive),
    ] {
        let out = write(&WriteOptions::default().with_primitive(0, 0, solid));
        assert_eq!(out.omitted, [(0, Omitted::Primitive { body: 0, cause })]);
        assert_eq!(out.into_parts().0.text, plain);
    }
}

/// The block of the tests below and what it is read from.
fn block() -> (Brep, Solid) {
    imported(PLAIN, "BLOCK('',#30,10.,20.,30.)")
}

fn left(body: usize, cause: PrimitiveCause) -> Omitted {
    Omitted::Primitive { body, cause }
}

/// What else the file says of the body stands on its `CSG_SOLID`: colour, layer and material,
/// each told from those of an ordinary body in the same part. The part's volume, area and centre
/// count both.
#[test]
fn the_looks_the_material_and_the_measures_of_a_primitive_come_back() {
    let (body, solid) = block();
    looks_and_measures(&body, &|o| o.with_primitive(0, 0, solid), "CSG_SOLID");
}

/// Those of `body`, a block 10 x 20 x 30 from the origin, which `ask` asks for as one `kind`.
pub(super) fn looks_and_measures(
    body: &Brep,
    ask: &dyn Fn(WriteOptions) -> WriteOptions,
    solid_kind: &str,
) {
    let (ball, _) = imported(TURNED, "SPHERE('',2.,#32)");
    let [red, blue] = [[1.0, 0.0, 0.0], [0.0, 0.0, 1.0]].map(|c| Colour::opaque(c).unwrap());
    let material = |name: &str, density| Material {
        name: name.to_owned(),
        density,
    };
    let (steel, brass) = (material("steel", 7.85), material("brass", 8.5));
    let bodies = [
        Body {
            colour: Some(&red),
            layer: "blocks",
            material: Some(&steel),
            ..Body::new("block", body)
        },
        Body {
            colour: Some(&blue),
            layer: "balls",
            material: Some(&brass),
            ..Body::new("ball", &ball)
        },
    ];
    let opts = ask(WriteOptions::default());
    let out = run(|cx| write_bodies("part", &bodies, &opts, cx)).unwrap();
    assert_eq!(out.omitted, []);
    let text = out.into_parts().0.text;
    let (ex, got) = (exchange(&text), read(&text));
    assert!(got.unbuilt.is_empty(), "{:?}", got.unbuilt);
    assert_eq!(got.read.report.warnings, []);
    let looks = scx_step::presentation::presentation(&ex);
    let materials = material::read(&ex);
    assert_eq!(got.built.len(), 2);
    for (name, kind, colour, layer, of) in [
        ("block", solid_kind, [1.0, 0.0, 0.0], "blocks", "steel"),
        (
            "ball",
            "MANIFOLD_SOLID_BREP",
            [0.0, 0.0, 1.0],
            "balls",
            "brass",
        ),
    ] {
        let id = got.built.iter().find(|b| b.name == name).unwrap().entity;
        assert_eq!(ex.get(id).unwrap().name(), kind);
        assert_eq!(looks.styles[&id].colour, colour);
        let on = looks.layers.iter().filter(|l| l.items.contains(&id));
        assert_eq!(on.map(|l| &*l.name).collect::<Vec<_>>(), [layer]);
        let made = materials.iter().filter(|m| match &m.target {
            Target::Items { items, .. } => items.contains(&id),
            Target::Definition(_) => false,
        });
        let made: Vec<_> = made.map(|m| m.name.as_deref()).collect();
        assert_eq!(made, [Some(of)]);
    }
    // The block's 6000 mm3 at (5, 10, 15) and the ball's 32/3 pi at (7, -3, 11).
    let ball = 32.0 / 3.0 * PI;
    let volume = 6000.0 + ball;
    let centre =
        [(5.0, 7.0), (10.0, -3.0), (15.0, 11.0)].map(|(a, b)| (6000.0 * a + ball * b) / volume);
    let (mut volumes, mut areas, mut centres) = (0, 0, 0);
    for stated in validation::read(&ex) {
        match stated.quantity {
            Quantity::Volume(v) => {
                volumes += 1;
                assert!((v - volume).abs() < 1e-5 * volume, "{v} for {volume}");
            }
            Quantity::Area(a) => {
                areas += 1;
                let area = 2200.0 + 16.0 * PI;
                assert!((a - area).abs() < 1e-5 * area, "{a} for {area}");
            }
            Quantity::Centre(c) => {
                centres += 1;
                assert!(
                    (0..3).all(|k| (c[k] - centre[k]).abs() < 1e-3),
                    "{c:?} for {centre:?}"
                );
            }
            _ => {}
        }
    }
    assert_eq!((volumes, areas, centres), (1, 1, 1));
}

/// Bodies near the block, or the block with something else recorded of it: none is the block to
/// the bit, so each is written by its faces, as without the request.
#[test]
fn a_scaled_a_mirrored_a_nudged_and_a_looser_block_keep_their_faces() {
    let (body, solid) = block();
    let mismatch = left(0, PrimitiveCause::Mismatch);
    changed_bodies(&body, &|o| o.with_primitive(0, 0, solid), &mismatch);
}

/// Those of `body`, a block 10 x 20 x 30 from the origin, which `ask` asks for by the construction
/// it had before: each is left out as `mismatch`.
pub(super) fn changed_bodies(
    body: &Brep,
    ask: &dyn Fn(WriteOptions) -> WriteOptions,
    mismatch: &Omitted,
) {
    let doc = Document::default();
    let moved = |by: &Affine| {
        let mut edit = body.edit();
        edit.transform(by, &doc).unwrap();
        edit.finish(&doc).map_err(|u| u.cause).unwrap().0
    };
    let middle = Point3::new(5.0, 10.0, 15.0);
    let mut looser = body.edit();
    let edge = body.edges().next().unwrap().id();
    looser.edge_mut(edge).unwrap().accuracy = Some(Arc::new(Recorded {
        acc: Accuracy::new(Length::from_mm(1e-3)).unwrap(),
        basis: Basis::Measured,
    }));
    let looser = looser.finish(&doc).map_err(|u| u.cause).unwrap().0;
    let at = Frame::new(Point3::new(5., 10., -1.), Vec3::Z, Vec3::X).unwrap();
    let [radius, height] = [2., 32.].map(Length::from_mm);
    let tool = run(|cx| scx_make::cylinder(&at, radius, height, cx)).unwrap();
    let drilled = run(|cx| boolean(body, &tool.body, BooleanOp::Subtract, cx)).unwrap();
    let rows = [
        ("drilled", drilled.body, 6000.0 - 120.0 * PI),
        (
            "scaled",
            moved(&Affine::uniform_scaling(Point3::ORIGIN, 2.0).unwrap()),
            48000.0,
        ),
        // The same points of space, with other faces for the same ids.
        (
            "mirrored",
            moved(&Affine::reflection(middle, Vec3::X).unwrap()),
            6000.0,
        ),
        (
            "nudged",
            moved(&Affine::translation(Vec3::new(1e-9, 0.0, 0.0))),
            6000.0,
        ),
        ("looser", looser, 6000.0),
    ];
    for (what, body, volume) in &rows {
        let bodies = [Body::new(NAME, body)];
        let to = |opts: &WriteOptions| run(|cx| write_bodies("part", &bodies, opts, cx)).unwrap();
        let out = to(&ask(WriteOptions::default()));
        let without = to(&WriteOptions::default());
        // What is said of the body itself stays, as that the box of a loose edge is not exact.
        let mismatch = (0, mismatch.clone());
        assert_eq!(
            out.omitted,
            [vec![mismatch], without.omitted.clone()].concat(),
            "{what}"
        );
        let text = out.into_parts().0.text;
        assert_eq!(text, without.into_parts().0.text, "{what}");
        near(
            measure(&read(&text).built[0].body).volume,
            *volume,
            *volume,
            what,
        );
    }
}

/// The same block in a document of a coarser resolution is another body: it was made to it.
#[test]
fn a_block_of_another_resolution_keeps_its_faces() {
    let (body, solid) = block();
    let doc = Document::with_resolution(Resolution::new(Length::from_mm(1e-4)).unwrap());
    let (settings, stop) = (Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let opts = WriteOptions::default().with_primitive(0, 0, solid);
    let out = write_bodies("part", &[Body::new(NAME, &body)], &opts, &mut cx).unwrap();
    assert_eq!(out.omitted, [(0, left(0, PrimitiveCause::Mismatch))]);
}

/// A file in inches gives the sizes in millimetres, and so they are written.
#[test]
fn a_block_read_in_inches_is_written_in_millimetres() {
    let records = format!("{}#40=BLOCK('',#30,1.,2.,3.);", TURNED.records());
    let got = read(&part(Unit::Inch, "#40", &records));
    let was = &got.built[0];
    let solid = was.source_solid.as_ref().unwrap().solid;
    let opts = WriteOptions::default().with_primitive(0, 0, solid);
    let out = run(|cx| write_bodies("part", &[Body::new(NAME, &was.body)], &opts, cx)).unwrap();
    assert_eq!(out.omitted, []);
    let back = read(&out.into_parts().0.text);
    let b = &back.built[0];
    assert!(b.source_solid.is_some());
    assert!(b.body.same_content(&was.body));
    let volume = 6.0 * 25.4 * 25.4 * 25.4;
    near(measure(&b.body).volume, volume, volume, "inches");
}

/// Everything that stands on a face, an edge or a vertex keeps the body's faces, and the file is
/// that of the same options without the request.
#[test]
fn what_stands_on_the_boundary_keeps_it() {
    let (body, solid) = block();
    let needed = left(0, PrimitiveCause::BoundaryNeeded);
    boundary_kept(&body, &|o| o.with_primitive(0, 0, solid), &needed);
}

/// That of `body`, which `ask` asks for by its construction: left out as `needed`.
pub(super) fn boundary_kept(
    body: &Brep,
    ask: &dyn Fn(WriteOptions) -> WriteOptions,
    needed: &Omitted,
) {
    let face = body.faces().next().unwrap().id();
    let red = [(face, Colour::opaque([1.0, 0.0, 0.0]).unwrap())];
    let said = [(
        face,
        Attribute {
            name: "finish",
            value: scx_step::attributes::Value::Text("ground".into()),
            group: "",
        },
    )];
    let of = |faces, face_attributes, pmi| Part {
        name: "part",
        bodies: vec![Body {
            faces,
            face_attributes,
            ..Body::new(NAME, body)
        }],
        pmi,
        ..Part::default()
    };
    let on_face = On {
        body: 0,
        item: Item::Face(face),
    };
    let datum = Pmi {
        datums: vec![Datum {
            letters: "A".into(),
            items: vec![on_face],
        }],
        ..Pmi::default()
    };
    let plain = WriteOptions::default;
    let corners =
        [[0., 0., 0.], [10., 0., 0.], [0., 20., 0.]].map(|[x, y, z]| Point3::new(x, y, z));
    let mesh = Mesh::of_body(
        "mesh",
        0,
        0,
        corners.to_vec(),
        [(face, [0, 1, 2], [Vec3::Z; 3])],
    );
    let mut items = plain();
    items.item_validation.bodies = true;
    let ids = Ids {
        identifiers: vec![Identifier {
            uuid: "2f0c8a4e-6f0b-4d8e-9f3a-0c1d2e3f4a5b".to_owned(),
            version: Version::V4,
            on: vec![scx_step::write::Target::Body { part: 0, body: 0 }],
        }],
        ..Ids::default()
    };
    let rows = [
        ("a face's colour", of(&red, &[], Pmi::default()), plain()),
        (
            "a face's attribute",
            of(&[], &said, Pmi::default()),
            plain(),
        ),
        ("a datum", of(&[], &[], datum), plain()),
        (
            "a mesh",
            of(&[], &[], Pmi::default()),
            plain().with_meshes([mesh]),
        ),
        ("a body's own measures", of(&[], &[], Pmi::default()), items),
        (
            "an identifier",
            of(&[], &[], Pmi::default()),
            plain().identifying(ids),
        ),
    ];
    for (what, part, opts) in rows {
        let parts = [part];
        let to = |opts: &WriteOptions| {
            let out = run(|cx| write(&parts, 0, opts, cx)).unwrap();
            (out.omitted.clone(), out.into_parts().0.text)
        };
        let (said, plain) = to(&opts);
        let (omitted, text) = to(&ask(opts));
        let needed = (0, needed.clone());
        assert_eq!(omitted, [vec![needed], said].concat(), "{what}");
        assert_eq!(text, plain, "{what}");
    }
}

/// A request for a body there is not is named, by the write, by the plan and in the files of the
/// parts. One for a part the root does not reach says as little as the rest of that part.
#[test]
fn a_request_for_no_body_is_said() {
    let (body, solid) = block();
    let of = |name, bodies, children| Part {
        name,
        bodies,
        children,
        ..Part::default()
    };
    let parts = [
        of("assembly", vec![], vec![Child::new(1, Frame::WORLD)]),
        of("block", vec![Body::new(NAME, &body)], vec![]),
        of("unused", vec![Body::new(NAME, &body)], vec![]),
    ];
    let mut opts = WriteOptions::default();
    for (part, body) in [(0, 0), (1, 0), (1, 1), (2, 0), (2, 7), (3, 0)] {
        opts = opts.with_primitive(part, body, solid);
    }
    let not = |part, body| (part, left(body, PrimitiveCause::NotABody));
    let all = [not(0, 0), not(1, 1), not(3, 0)];
    let planned = run(|cx| plan(&parts, 0, &opts, cx)).unwrap();
    assert_eq!(planned.omitted, all);
    let out = run(|cx| write(&parts, 0, &opts, cx)).unwrap();
    assert_eq!(out.omitted, all);
    assert!(out.into_parts().0.text.contains("CSG_SOLID"));

    let names = FileNames::of_parts("assembly.stp", &parts);
    let planned = run(|cx| plan_files(&parts, 0, &names, &opts, cx)).unwrap();
    let files = run(|cx| write_files(&parts, 0, &names, &opts, cx)).unwrap();
    // A part's file has that part alone, at index 0.
    let (whole, own) = ([not(0, 0), not(3, 0)], [not(0, 1)]);
    assert_eq!(planned.structure.omitted, whole);
    assert_eq!(files.structure.omitted, whole);
    assert_eq!(planned.parts[0].plan.omitted, own);
    assert_eq!(files.parts[0].written.omitted, own);
}

/// Two bodies of one part from one block: the file has the `BLOCK` once and a solid for each.
#[test]
fn equal_blocks_stay_two_bodies() {
    let (body, solid) = block();
    let bodies = [Body::new("one", &body), Body::new("two", &body)];
    let opts = WriteOptions::default()
        .with_primitive(0, 0, solid)
        .with_primitive(0, 1, solid);
    let out = run(|cx| write_bodies("part", &bodies, &opts, cx)).unwrap();
    let got = read(&out.into_parts().0.text);
    let names: BTreeSet<&str> = got.built.iter().map(|b| &*b.name).collect();
    assert_eq!(
        (got.built.len(), names),
        (2, BTreeSet::from(["one", "two"]))
    );
}

/// A stop ends the write at the trial, as it does at an ordinary body.
#[test]
fn a_stop_ends_the_trial() {
    let (body, solid) = block();
    let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
    stop.set();
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let opts = WriteOptions::default()
        .without_validation()
        .with_primitive(0, 0, solid);
    let got = write_bodies("part", &[Body::new(NAME, &body)], &opts, &mut cx);
    assert!(matches!(got, Err(WriteError::Cancelled)), "{got:?}");
}

/// A block whose first face is a flat net of many knots, with the block's ids and counts, keeps
/// its faces, and the file is that without the request. Nothing has read a hash of it.
#[test]
fn a_block_with_a_dense_flat_net_keeps_its_faces() {
    const MANY: usize = 5000;
    let (body, solid) = block();
    let face = body.faces().next().unwrap();
    let Surface::Plane(plane) = face.surface() else {
        panic!("a plane");
    };
    // The plane's own parameters, over more than the block: the face's pcurves stay as they are.
    let at = |i: usize| i as f64 / (MANY - 1) as f64 * 200.0 - 100.0;
    let knots = |values: Vec<f64>| {
        let (first, last) = (values[0], values[values.len() - 1]);
        KnotVector::new(1, [vec![first], values, vec![last]].concat()).unwrap()
    };
    let points = (0..MANY).flat_map(|i| {
        [-100.0, 100.0].map(|v| {
            let f = plane.frame();
            (f.origin() + f.x().as_vec() * at(i) + f.y().as_vec() * v).to_array()
        })
    });
    let net = NurbsSurface::new(
        knots((0..MANY).map(at).collect()),
        knots(vec![-100.0, 100.0]),
        Net::new(MANY, 2, points.collect()).unwrap(),
        None,
    )
    .unwrap();
    let mut edit = body.edit();
    edit.face_mut(face.id()).unwrap().surface = Surface::Nurbs(Arc::new(net));
    let doc = Document::default();
    let dense = edit.finish(&doc).map_err(|u| u.cause).unwrap().0;
    assert_eq!(dense.faces().count(), 6);
    let bodies = [Body::new(NAME, &dense)];
    let to = |opts: &WriteOptions| run(|cx| write_bodies("part", &bodies, opts, cx)).unwrap();
    let plain = WriteOptions::default().without_validation();
    let out = to(&plain.clone().with_primitive(0, 0, solid));
    let without = to(&plain);
    let mismatch = (0, left(0, PrimitiveCause::Mismatch));
    assert_eq!(
        out.omitted,
        [vec![mismatch], without.omitted.clone()].concat()
    );
    assert_eq!(out.into_parts().0.text, without.into_parts().0.text);
}

/// A stop set before is heard where the requests are first gone through: before a fault that
/// comes later, of the whole file or, for the files of the parts, of one part. Without a request
/// it is the fault that is said, as before.
#[test]
fn a_stop_is_heard_while_the_requests_are_gone_through() {
    let (body, solid) = block();
    let no_weight = Material {
        name: "none".to_owned(),
        density: 0.0,
    };
    let parts = [
        Part {
            name: "assembly",
            children: vec![Child::new(1, Frame::WORLD)],
            ..Part::default()
        },
        Part {
            name: "block",
            bodies: vec![Body {
                material: Some(&no_weight),
                ..Body::new(NAME, &body)
            }],
            ..Part::default()
        },
    ];
    let mut asked = WriteOptions::default();
    for k in 1..100 {
        asked = asked.with_primitive(1, k, solid);
    }
    let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
    stop.set();
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let names = FileNames::of_parts("assembly.stp", &parts);
    let plain = WriteOptions::default();
    let mut files = |opts: &WriteOptions| {
        [
            write_files(&parts, 0, &names, opts, &mut cx).map(|_| ()),
            plan_files(&parts, 0, &names, opts, &mut cx).map(|_| ()),
        ]
    };
    for got in files(&plain) {
        assert!(matches!(got, Err(WriteError::Body { .. })), "{got:?}");
    }
    for got in files(&asked) {
        assert!(matches!(got, Err(WriteError::Cancelled)), "{got:?}");
    }
    // One file: drawn PMI for no part is refused after the requests are gone through.
    let sound = [Part {
        name: "block",
        bodies: vec![Body::new(NAME, &body)],
        ..Part::default()
    }];
    let drawn = |mut opts: WriteOptions| {
        opts.drawn = vec![Drawn {
            part: 9,
            ..Drawn::default()
        }];
        opts
    };
    let mut one = |opts: &WriteOptions| {
        [
            write(&sound, 0, opts, &mut cx).map(|_| ()),
            plan(&sound, 0, opts, &mut cx).map(|_| ()),
        ]
    };
    for got in one(&drawn(plain)) {
        assert!(matches!(got, Err(WriteError::DrawnPart { .. })), "{got:?}");
    }
    let missing = WriteOptions::default().with_primitive(0, 7, solid);
    for got in one(&drawn(missing)) {
        assert!(matches!(got, Err(WriteError::Cancelled)), "{got:?}");
    }
}

/// A construction in a file in another unit is the same record with its lengths in that unit: the
/// body it gives has the volume of the one it stands for.
#[test]
fn a_construction_follows_the_unit_of_the_file() {
    for (record, volume) in [
        ("BLOCK('',#30,10.,20.,30.)", 6000.0),
        ("RIGHT_CIRCULAR_CYLINDER('',#31,20.,5.)", 500.0 * PI),
        (
            "RIGHT_CIRCULAR_CONE('',#31,9.,2.,0.3217505543966422)",
            117.0 * PI,
        ),
        ("SPHERE('',6.,#32)", 288.0 * PI),
        ("TORUS('',#31,10.,2.)", 80.0 * PI * PI),
        ("RIGHT_ANGULAR_WEDGE('',#30,10.,20.,30.,4.)", 4200.0),
    ] {
        for place in [PLAIN, TURNED] {
            let (body, solid) = imported(place, record);
            in_each_unit(&body, volume, record, |o| o.with_primitive(0, 0, solid));
        }
    }
}

/// `body` written in each unit by the construction that `asked` asks for, and read back.
pub(super) fn in_each_unit(
    body: &Brep,
    volume: f64,
    what: &str,
    asked: impl Fn(WriteOptions) -> WriteOptions,
) {
    for unit in LengthUnit::ALL {
        let opts = asked(WriteOptions::default().in_unit(unit));
        let out = run(|cx| write_bodies("part", &[Body::new(NAME, body)], &opts, cx)).unwrap();
        assert!(out.omitted.is_empty(), "{what}: {:?}", out.omitted);
        let text = out.into_parts().0.text;
        let ex = exchange(&text);
        assert!(
            !ex.instances()
                .any(|(_, e)| e.name() == "MANIFOLD_SOLID_BREP")
        );
        let got = read(&text);
        let [b] = &got.built[..] else {
            panic!("{what} {unit:?}: {:?}", got.unbuilt);
        };
        assert_eq!(b.body.faces().count(), body.faces().count(), "{what}");
        let (m, was) = (measure(&b.body), measure(body));
        near(m.volume, volume, volume, what);
        near(m.area, was.area, was.area, what);
        let off = m.centroid().unwrap().distance(was.centroid().unwrap());
        near(off, 0.0, 100.0, what);
        let full = run(|cx| check(&b.body, cx, Scope::Full)).unwrap();
        assert!(full.list.is_empty(), "{what} {unit:?}: {full:?}");
    }
}
