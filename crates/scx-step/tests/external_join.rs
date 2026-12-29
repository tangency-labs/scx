// Written for solidcorex (issue #430).
//! An assembly in several files: written as a structure file and one file per part, read back
//! and joined, it is the assembly written as one file (closed-form volumes, the frames given);
//! and what cannot be joined (a file not read, files that name each other, trees built to grow
//! without end) is said, with the rest kept.

#![allow(
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::f64::consts::PI;
use std::sync::LazyLock;

use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::Stop;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_p21::exchange::Param;
use scx_p21::product::MAX_VISITS;
use scx_p21::protocol::Ap242Edition;
use scx_p21::{Exchange, parse};
use scx_step::attributes::{self, Limits, Value};
use scx_step::external::join::{In, JoinWarning, Joined, Place, ReadFile, join, join_with};
use scx_step::external::{ExternalFile, named};
use scx_step::ids::{self, FileTarget, Relationship, Role, Version};
use scx_step::material;
use scx_step::pmi::{self, Datum, Dimension, Item, Measured, On, Pmi, Record, Size, Standard};
use scx_step::presentation::presentation;
use scx_step::write::{
    Attribute, Body, Child, Colour, Element, FileNames, Files, IdCause, IdPlace, Identifier, Ids,
    Material, Mesh, MeshCause, MeshFace, Omitted, Part, PmiCause, Target, WriteError, WriteOptions,
    Written, plan_files, write, write_files,
};
use scx_step::{
    Import, ImportWarning, Instance, PlacedBody, ProductTree, ReadOptions, Unplaced, World, import,
};
use scx_surface::Surface;

type V = [f64; 3];

fn run<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn frame(o: V, z: V, x: V) -> Frame {
    let v = |a: V| Vec3::new(a[0], a[1], a[2]);
    Frame::new(Point3::new(o[0], o[1], o[2]), v(z), v(x)).unwrap()
}

fn at(o: V) -> Frame {
    frame(o, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0])
}

fn block(size: V) -> Brep {
    let doc = Document::default();
    scx_make::block(
        &at([0.0; 3]),
        size.map(Length::from_mm),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

fn cylinder(r: f64, h: f64) -> Brep {
    let doc = Document::default();
    let mm = Length::from_mm;
    scx_make::cylinder(&at([0.0; 3]), mm(r), mm(h), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

fn volume(b: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-9).unwrap());
    run(|cx| mass(b, &spec, cx.scratch, &mut cx.budget(), cx.stop).unwrap()).volume
}

fn import_text(text: &str) -> Import {
    let ex = parse(text).unwrap().exchange;
    run(|cx| import(&ex, &ReadOptions::default(), cx)).unwrap()
}

/// A body's volume, and where its frame's origin, x and y directions go.
type Stands = (f64, [Point3; 3]);

fn stands(i: &Import, body: u64, place: &Affine) -> Stands {
    let built = i.built.iter().find(|b| b.entity == body).unwrap();
    let to = |p: V| place.apply(Point3::new(p[0], p[1], p[2]));
    (
        volume(&built.body),
        [to([0.0; 3]), to([1.0, 0.0, 0.0]), to([0.0, 1.0, 0.0])],
    )
}

fn assert_same(mut a: Vec<Stands>, mut b: Vec<Stands>) {
    let key = |s: &Stands| [s.0, s.1[0].x, s.1[0].y, s.1[0].z].map(|v| (v * 1e6).round());
    let order = |a: &Stands, b: &Stands| key(a).partial_cmp(&key(b)).unwrap();
    a.sort_by(order);
    b.sort_by(order);
    assert_eq!(a.len(), b.len());
    for (a, b) in a.iter().zip(&b) {
        assert!((a.0 - b.0).abs() <= 1e-9 * b.0, "{} vs {}", a.0, b.0);
        for (p, q) in a.1.iter().zip(&b.1) {
            assert!((*p - *q).length() < 1e-9, "{p:?} vs {q:?}");
        }
    }
}

fn child(part: usize, placement: Frame) -> Child<'static> {
    Child::new(part, placement)
}

/// A root with a plate of its own, a sub-assembly used twice (turned once) and a brick; the
/// sub-assembly holds the brick and a pin.
fn assembly<'a>(plate: &'a Brep, brick: &'a Brep, pin: &'a Brep) -> Vec<Part<'a>> {
    let (y, z) = ([0.0, 1.0, 0.0], [0.0, 0.0, 1.0]);
    vec![
        Part {
            name: "Root",
            part_number: "A-1",
            bodies: vec![Body::new("plate", plate)],
            children: vec![
                child(1, frame([10.0, 0.0, 5.0], z, y)),
                child(1, at([0.0, 40.0, 0.0])),
                child(2, frame([0.0, 0.0, 70.0], y, z)),
            ],
            ..Part::default()
        },
        Part {
            name: "Sub",
            children: vec![
                child(2, at([1.0, 2.0, 3.0])),
                child(3, frame([4.0, 5.0, 6.0], y, z)),
            ],
            ..Part::default()
        },
        Part {
            name: "Brick/1",
            part_number: "B-7",
            revision: "C",
            bodies: vec![Body::new("brick", brick)],
            ..Part::default()
        },
        Part {
            name: "Pin",
            bodies: vec![Body::new("pin", pin)],
            ..Part::default()
        },
    ]
}

const PLATE: V = [50.0, 60.0, 2.0];
const BRICK: V = [1.0, 2.0, 3.0];

fn solids() -> [Brep; 3] {
    [block(PLATE), block(BRICK), cylinder(0.5, 8.0)]
}

fn split(parts: &[Part<'_>], names: &FileNames) -> Files {
    run(|cx| write_files(parts, 0, names, &WriteOptions::default(), cx)).unwrap()
}

/// Every file of `f`, read: the structure file first.
fn read_all(f: &Files, names: &FileNames) -> Vec<(String, Import)> {
    let text = |w: &Written| w.clone().into_parts().0.text;
    std::iter::once((names.structure.clone(), import_text(&text(&f.structure))))
        .chain(
            f.parts
                .iter()
                .map(|p| (p.name.clone(), import_text(&text(&p.written)))),
        )
        .collect()
}

fn joined(read: &[(String, Import)]) -> Joined {
    let files: Vec<_> = read
        .iter()
        .map(|(name, i)| ReadFile {
            name,
            products: &i.read.products,
        })
        .collect();
    join(&files, 0)
}

fn joined_stands(read: &[(String, Import)], j: &Joined) -> Vec<Stands> {
    j.bodies
        .iter()
        .map(|b| {
            let i = &read[b.body.file].1;
            let entity = i.read.products.placed[b.body.index].body;
            stands(i, entity, b.place.placed().unwrap())
        })
        .collect()
}

/// The assembly in several files is the assembly in one: the same instances, and every body
/// with its closed-form volume where the single file has it.
#[test]
fn an_assembly_in_several_files_is_the_one_written_as_one() {
    let [plate, brick, pin] = solids();
    let parts = assembly(&plate, &brick, &pin);
    let one = run(|cx| write(&parts, 0, &WriteOptions::default(), cx)).unwrap();
    let one = import_text(&one.into_parts().0.text);
    let expected: Vec<Stands> = one
        .read
        .products
        .placed
        .iter()
        .map(|p| stands(&one, p.body, p.world.placed().unwrap()))
        .collect();

    let names = FileNames::of_parts("root.stp", &parts);
    assert_eq!(
        names.parts,
        ["Root-2.stp", "Sub.stp", "Brick_1.stp", "Pin.stp"]
    );
    let read = read_all(&split(&parts, &names), &names);
    // What names a file is read, so no file holds anything unused.
    for (name, i) in &read {
        let unused = |w: &&ImportWarning| matches!(w, ImportWarning::Unused { .. });
        assert_eq!(i.read.report.warnings.iter().find(unused), None, "{name}");
    }
    let j = joined(&read);
    assert_eq!(j.warnings, []);
    assert_eq!(j.instances.len(), one.read.products.instances.len());

    let got = joined_stands(&read, &j);
    let mut volumes: Vec<f64> = got.iter().map(|s| s.0).collect();
    volumes.sort_by(f64::total_cmp);
    let (b, p) = (BRICK.iter().product::<f64>(), PI * 0.25 * 8.0);
    let truth = [b, b, b, p, p, PLATE.iter().product()];
    assert_eq!(volumes.len(), truth.len());
    let mut truth = truth.to_vec();
    truth.sort_by(f64::total_cmp);
    for (v, t) in volumes.iter().zip(&truth) {
        assert!((v - t).abs() <= 1e-9 * t, "{v} vs {t}");
    }
    assert_same(got, expected);

    // A brick's place by hand: the sub-assembly turned a quarter about z at (10, 0, 5), the
    // brick in it at (1, 2, 3): (10 - 2, 0 + 1, 5 + 3).
    let hand = Point3::new(8.0, 1.0, 8.0);
    assert!(j.bodies.iter().any(|b| {
        (b.place.placed().unwrap().apply(Point3::new(0.0, 0.0, 0.0)) - hand).length() < 1e-9
    }));
}

/// The structure file holds no body and names each part's file as the practices say.
#[test]
fn the_structure_file_has_no_body_and_names_the_files() {
    let [plate, brick, pin] = solids();
    let parts = assembly(&plate, &brick, &pin);
    let mut names = FileNames::of_parts("root.stp", &parts);
    names.parts[2] = "parts/brick.stp".into();
    let f = split(&parts, &names);
    let files: Vec<_> = f.parts.iter().map(|p| (p.part, p.name.as_str())).collect();
    assert_eq!(
        files,
        [(0, "Root-2.stp"), (2, "parts/brick.stp"), (3, "Pin.stp")]
    );
    let file = f.structure.clone().into_parts().0;
    assert_eq!(parse(&file.text).unwrap().exchange, file.exchange);
    let about = file.exchange.header.file_description().unwrap();
    assert_eq!(
        about.description,
        ["CAx-IF Rec.Pracs.---External (Element) References---3.1---2014-01-20"]
    );
    assert_eq!(file.exchange.header.file_name().unwrap().name, "root.stp");

    let i = import_text(&file.text);
    assert!(i.built.is_empty() && i.read.products.placed.is_empty());
    let brick = &i.read.products.parts[2];
    assert_eq!(
        (brick.part_number.as_str(), brick.revision.as_str()),
        ("B-7", "C")
    );
    let [named] = &brick.external_files[..] else {
        panic!("{brick:?}")
    };
    assert_eq!(
        (named.folder.as_str(), named.name.as_str()),
        ("parts/", "brick.stp")
    );
    assert_eq!(
        (named.kind.as_str(), named.format.as_str()),
        ("geometry", "STEP AP242")
    );
    assert!(named.defines_shape);
    assert!(i.read.products.parts[1].external_files.is_empty());
}

/// What a part's file leaves out is said before it is written as it is after, and only for that
/// file; asked to refuse, both name the part by its place in the whole list.
#[test]
fn the_plan_of_the_files_is_what_the_write_leaves_out() {
    let [plate, brick, pin] = solids();
    let mut parts = assembly(&plate, &brick, &pin);
    let face = brick.faces().next().unwrap().id();
    // A size of 0 is none.
    let measured = Measured::Size {
        size: Size::Thickness,
        items: vec![On {
            body: 0,
            item: Item::Face(face),
        }],
    };
    parts[2].pmi.dimensions.push(Dimension::new(measured, 0.0));
    let names = FileNames::of_parts("root.stp", &parts);
    let opts = WriteOptions::default();
    let f = split(&parts, &names);
    let planned = run(|cx| plan_files(&parts, 0, &names, &opts, cx)).unwrap();

    let s = (&f.structure, &planned.structure);
    let files = f.parts.iter().zip(&planned.parts);
    for (w, p) in files.clone().map(|(w, p)| (&w.written, &p.plan)).chain([s]) {
        assert_eq!(
            (w.edition, &w.needing, &w.omitted),
            (p.edition, &p.needing, &p.omitted)
        );
    }
    let of: Vec<_> = files.map(|(w, p)| (w.part, p.part)).collect();
    assert_eq!(of, [(0, 0), (2, 2), (3, 3)]);
    let left: Vec<_> = planned.parts.iter().map(|p| p.plan.omitted.len()).collect();
    assert_eq!((left, planned.structure.omitted.len()), (vec![0, 2, 0], 0));
    let cause = PmiCause::NotALength { value: 0.0 };
    let record = Record::Dimension(0);
    let entry = Omitted::Pmi {
        record,
        cause: cause.clone(),
    };
    // It was all of the part's PMI, which is said first.
    let whole = Omitted::WholePmi { records: 1 };
    assert_eq!(planned.parts[1].plan.omitted, [(0, whole), (0, entry)]);

    let refuse = opts.refusing_unwritable();
    let error = WriteError::Pmi {
        part: 2,
        record,
        cause,
    };
    let w = run(|cx| write_files(&parts, 0, &names, &refuse, cx)).unwrap_err();
    assert_eq!(w, error);
    let p = run(|cx| plan_files(&parts, 0, &names, &refuse, cx)).unwrap_err();
    assert_eq!(p, error);
}

/// What is said of a part with bodies stands in its own file alone, and what is said of an
/// occurrence, or of a part without bodies, in the structure file: each once. One that does not
/// write is listed once, or refuses the files under its part's place in the whole list.
#[test]
fn each_attribute_is_in_one_of_the_files() {
    let [plate, brick, pin] = solids();
    let mut parts = assembly(&plate, &brick, &pin);
    let text = |name| Attribute::new(name, Value::Text("x".into()));
    parts[0].attributes = vec![text("of the root")];
    parts[1].attributes = vec![text("of the sub")];
    parts[2].attributes = vec![text("of the brick"), text("semantic text")];
    parts[1].children[0].attributes = vec![text("of the brick's place")];
    let names = FileNames::of_parts("root.stp", &parts);
    let f = split(&parts, &names);
    let said = |w: &Written| {
        let ex = parse(&w.clone().into_parts().0.text).unwrap().exchange;
        let read = attributes::read(&ex, &Limits::default());
        assert_eq!(read.left_out, []);
        let names = read.attributes.iter().map(|a| a.name.to_string());
        names.collect::<Vec<_>>()
    };
    assert_eq!(said(&f.structure), ["of the sub", "of the brick's place"]);
    let of_parts: Vec<_> = f.parts.iter().map(|p| said(&p.written)).collect();
    assert_eq!(
        of_parts,
        [vec!["of the root"], vec!["of the brick"], vec![]]
    );
    let left: Vec<_> = f.parts.iter().map(|p| p.written.omitted.len()).collect();
    assert_eq!((left, f.structure.omitted.len()), (vec![0, 1, 0], 0));

    let refuse = WriteOptions::default().refusing_unwritable();
    let e = run(|cx| write_files(&parts, 0, &names, &refuse, cx)).unwrap_err();
    assert!(
        matches!(&e, WriteError::Attribute { part: 2, name, .. } if name == "semantic text"),
        "{e:?}"
    );
}

/// The material of one occurrence stands in the structure file, where the occurrence is, and the
/// part's own in the part's file.
#[test]
fn an_occurrences_material_is_in_the_structure_file() {
    let [plate, brick, pin] = solids();
    let of = |name: &str, density| Material {
        name: name.into(),
        density,
    };
    let (steel, brass) = (of("Steel", 7.85), of("Brass", 8.5));
    let mut parts = assembly(&plate, &brick, &pin);
    parts[2].bodies[0].material = Some(&steel);
    parts[1].children[0].material = Some(&brass);
    let names = FileNames::of_parts("root.stp", &parts);
    let f = split(&parts, &names);
    let read = |w: &Written| {
        let ex = parse(&w.clone().into_parts().0.text).unwrap().exchange;
        let own = material::read(&ex).into_iter().map(|m| (m.name, m.density));
        let places = material::occurrences(&ex).into_iter();
        let places = places.map(|m| (m.name, m.density));
        assert_eq!(material::products(&ex), []);
        (own.collect::<Vec<_>>(), places.collect::<Vec<_>>())
    };
    let said = |m: &Material| vec![(Some(m.name.clone()), Some(m.density))];
    assert_eq!(read(&f.structure), (vec![], said(&brass)));
    let of_parts: Vec<_> = f.parts.iter().map(|p| read(&p.written)).collect();
    assert_eq!(
        of_parts,
        [(vec![], vec![]), (said(&steel), vec![]), (vec![], vec![])]
    );
}

/// The block of `size` as twelve triangles, for part `part`.
fn drawn(name: &str, size: V, part: usize) -> Mesh {
    let corner = |k: usize| {
        let on = |axis: usize| if k >> axis & 1 == 1 { size[axis] } else { 0.0 };
        Point3::new(on(0), on(1), on(2))
    };
    let sides = [
        [0, 2, 3, 1],
        [4, 5, 7, 6],
        [0, 1, 5, 4],
        [2, 6, 7, 3],
        [0, 4, 6, 2],
        [1, 3, 7, 5],
    ];
    let faces = sides.map(|[a, b, c, d]| MeshFace::new(vec![[a, b, c], [a, c, d]]));
    let mut mesh = Mesh::new(name, (0..8).map(corner).collect(), faces.to_vec());
    mesh.part = part;
    mesh
}

/// The name of each mesh of `i` with the extent of its points, and whether it is tied to a body.
fn meshes(i: &Import) -> Vec<(&str, V, bool)> {
    let read = i.meshes.iter().map(|m| {
        let points = &m.mesh.as_ref().unwrap().positions;
        let far = points.iter().fold([0.0_f64; 3], |far, p| {
            [far[0].max(p.x), far[1].max(p.y), far[2].max(p.z)]
        });
        (m.name.as_str(), far, m.link.is_some())
    });
    read.collect()
}

/// PF9211: each part's file has the meshes of its part, and the structure file those of a part
/// that has no file; what is said of a mesh names it by its place among all handed in.
#[test]
fn a_mesh_is_in_the_file_of_its_part() {
    let [plate, brick, _] = solids();
    let part = |name, body: Option<&'static str>, of| Part {
        name,
        bodies: body.map(|b| Body::new(b, of)).into_iter().collect(),
        ..Part::default()
    };
    let mut parts = vec![
        part("Root", None, &plate),
        part("Plate", Some("plate"), &plate),
        part("Brick", Some("brick"), &brick),
        part("Drawn", None, &plate),
    ];
    parts[0].children = [1, 2, 3].map(|k| child(k, at([0.0, 0.0, 9.0]))).to_vec();
    const DRAWN: V = [7.0, 5.0, 4.0];
    let alone = drawn("alone", DRAWN, 3);
    let loose = drawn("loose", BRICK, 2);
    let mut far = drawn("far", PLATE, 1);
    far.body = Some(0);
    let mut tied = far.clone();
    tied.name = "tied".to_owned();
    far.positions[7].x = 1e9;
    let mut second = loose.clone();
    (second.name, second.body) = ("second".to_owned(), Some(0));

    let names = FileNames::of_parts("root.stp", &parts);
    let all = [alone, loose, far, tied, second];
    let opts = WriteOptions::default().with_meshes(all.clone());
    let f = run(|cx| write_files(&parts, 0, &names, &opts, cx)).unwrap();
    let read = read_all(&f, &names);
    assert_eq!(meshes(&read[0].1), [("alone", DRAWN, false)]);
    assert_eq!(meshes(&read[1].1), [("tied", PLATE, true)]);
    let of_brick = [("loose", BRICK, false), ("second", BRICK, true)];
    assert_eq!(meshes(&read[2].1), of_brick);
    // Each file has the bodies and the meshes the one file of them all has.
    let one = run(|cx| write(&parts, 0, &opts, cx)).unwrap();
    let places = |w: &Written| w.meshes.iter().map(|m| m.0).collect::<Vec<_>>();
    assert_eq!(places(&one), [3, 1, 4, 0]);
    let [of_plate, of_brick] = &f.parts[..] else {
        panic!("{} files", f.parts.len())
    };
    let written = [&f.structure, &of_plate.written, &of_brick.written].map(places);
    assert_eq!(written, [vec![0], vec![3], vec![1, 4]]);
    let cause = MeshCause::TooFar;
    let left = [(0, Omitted::Mesh { mesh: 2, cause })];
    assert_eq!(of_plate.written.omitted, left);
    assert_eq!(of_brick.written.omitted, []);
    assert_eq!(f.structure.omitted, []);
    let planned = run(|cx| plan_files(&parts, 0, &names, &opts, cx)).unwrap();
    assert_eq!(planned.parts[0].plan.omitted, left);
    assert_eq!(planned.parts[1].plan.omitted, []);
    assert_eq!(planned.structure.omitted, []);

    // One that is refused: past a limit where that refuses, with a fault, or of no part.
    let refused = |opts: &WriteOptions, mesh, cause| {
        let e = Some(WriteError::Mesh { mesh, cause });
        let w = run(|cx| write_files(&parts, 0, &names, opts, cx));
        assert_eq!(w.err(), e);
        let p = run(|cx| plan_files(&parts, 0, &names, opts, cx));
        assert_eq!(p.err(), e);
    };
    refused(&opts.refusing_unwritable(), 2, MeshCause::TooFar);
    let mut faulty = all.clone();
    faulty[4].positions[0].x = f64::NAN;
    let opts = WriteOptions::default().with_meshes(faulty);
    refused(&opts, 4, MeshCause::Coordinate);
    let mut faulty = all;
    faulty[1].part = 4;
    let opts = WriteOptions::default().with_meshes(faulty);
    refused(&opts, 1, MeshCause::NotAPart);
}

/// PF9211: the meshes of the first part are in its file alone, also one tied to no body.
#[test]
fn a_mesh_of_the_first_part_is_in_no_other_file() {
    let [plate, brick, pin] = solids();
    let parts = assembly(&plate, &brick, &pin);
    let names = FileNames::of_parts("root.stp", &parts);
    let opts = WriteOptions::default().with_meshes([drawn("loose", PLATE, 0)]);
    let f = run(|cx| write_files(&parts, 0, &names, &opts, cx)).unwrap();
    let read = read_all(&f, &names);
    let found: Vec<_> = read.iter().map(|(_, i)| i.meshes.len()).collect();
    assert_eq!(found, [0, 1, 0, 0]);
}

/// Each identifier is in the files that have what it stands on, under the place it was handed in
/// at; what no file alone would find out is in the structure file's list.
#[test]
fn an_identifier_is_in_the_file_of_what_it_stands_on() {
    let [plate, brick, pin] = solids();
    let parts = assembly(&plate, &brick, &pin);
    let face = |b: &Brep| Item::Face(b.faces().next().unwrap().id());
    let of = |part, item| Target::Item {
        part,
        on: On { body: 0, item },
    };
    let corner = On {
        body: 0,
        item: Item::Vertex(pin.vertices().next().unwrap().id()),
    };
    let edge = Item::Edge(brick.edges().next().unwrap().id());
    let uuid = |k: usize| format!("{k:08x}-1111-4222-8333-44444444444a");
    let (on_brick, on_pin) = (of(2, face(&brick)), of(3, face(&pin)));
    let on = [
        vec![Target::Product { part: 2 }],
        vec![Target::Occurrence { part: 0, child: 0 }],
        vec![on_pin.clone()],
        vec![on_brick.clone(), Target::Version { part: 2 }],
        vec![Target::Body { part: 3, body: 0 }],
        // On things of two files, on a vertex, and one UUID on two parts.
        vec![on_brick.clone(), on_pin],
        vec![of(3, corner.item.clone())],
        vec![of(2, edge)],
        vec![of(3, face(&pin))],
    ];
    let mut identifiers: Vec<Identifier> = on
        .into_iter()
        .enumerate()
        .map(|(k, on)| Identifier {
            uuid: uuid(k),
            version: Version::V4,
            on,
        })
        .collect();
    identifiers[8].uuid = uuid(7).to_uppercase();
    let split = Relationship {
        uuid: uuid(20),
        uuid_1: uuid(21),
        uuid_2: uuid(2),
        role: Role::Split,
    };
    let ids = Ids {
        identifiers,
        relationships: vec![split.clone()],
    };
    let names = FileNames::of_parts("root.stp", &parts);
    let opts = WriteOptions::default().identifying(ids.clone());
    let f = run(|cx| write_files(&parts, 0, &names, &opts, cx)).unwrap();
    let planned = run(|cx| plan_files(&parts, 0, &names, &opts, cx)).unwrap();

    let place = IdPlace::Identifier;
    let repeated = |k: usize| IdCause::Repeated {
        uuid: ids.identifiers[k].uuid.clone(),
    };
    let apart = IdCause::NotWritten {
        target: on_brick.clone(),
    };
    let vertex = |part| IdCause::Vertex {
        part,
        on: corner.clone(),
    };
    // The parts with files are the root, the brick and the pin, each part 0 of its own.
    let plans = planned.parts.iter().map(|p| &p.plan);
    let files = f.parts.iter().map(|p| &p.written).zip(plans);
    let all = files.chain([(&f.structure, &planned.structure)]);
    let expected = [
        (vec![], vec![], Ap242Edition::First),
        (vec![0, 3], vec![], Ap242Edition::Fourth),
        (vec![2, 4], vec![(0, 6, vertex(0))], Ap242Edition::Fourth),
        (
            vec![0, 1],
            vec![(2, 5, apart), (2, 7, repeated(7)), (3, 8, repeated(8))],
            Ap242Edition::Fourth,
        ),
    ];
    for (n, ((w, plan), (written, left, edition))) in all.zip(expected).enumerate() {
        let left: Vec<(usize, Omitted)> = left
            .into_iter()
            .map(|(part, k, cause)| {
                (
                    part,
                    Omitted::Id {
                        at: place(k),
                        cause,
                    },
                )
            })
            .collect();
        assert_eq!(w.omitted, left);
        assert_eq!(w.edition, edition);
        assert_eq!(
            (w.edition, &w.needing, &w.omitted),
            (plan.edition, &plan.needing, &plan.omitted)
        );
        let mut places: Vec<IdPlace> = written.iter().map(|k| place(*k)).collect();
        places.extend((n == 3).then_some(IdPlace::Relationship(0)));
        let needing = |x: &IdPlace| {
            w.needing
                .iter()
                .any(|n| n.element == Element::Id { at: *x })
        };
        assert!(places.iter().all(needing));
        assert_eq!(w.needing.len(), places.len());

        let ex = parse(&w.clone().into_parts().0.text).unwrap().exchange;
        let got = ids::read(&ex);
        assert_eq!(got.notes, []);
        let uuids: Vec<String> = got.identifiers.iter().map(|i| i.uuid.clone()).collect();
        assert_eq!(uuids, written.iter().map(|k| uuid(*k)).collect::<Vec<_>>());
        let related: Vec<_> = got.relationships.into_iter().map(|r| r.1).collect();
        assert_eq!(related, if n == 3 { vec![split.clone()] } else { vec![] });
        // The brick's own is on the brick, in its file and in the structure file.
        if written.first() == Some(&0) {
            let FileTarget::Product(shape) = got.identifiers[0].on[0] else {
                panic!("{got:?}", got = got.identifiers)
            };
            let Param::Ref(definition) = ex.get(shape).unwrap().params()[2] else {
                panic!("#{shape}")
            };
            let read = run(|cx| import(&ex, &ReadOptions::default(), cx))
                .unwrap()
                .read;
            let mut parts = read.products.parts.iter();
            let part = parts.find(|p| p.definition == definition).unwrap();
            assert_eq!(part.name, "Brick/1");
        }
    }

    // Refused, it is said by its place and its part in the whole list.
    let sound = Identifier {
        on: vec![on_brick],
        ..ids.identifiers[0].clone()
    };
    let only = Ids {
        identifiers: vec![sound, ids.identifiers[6].clone()],
        relationships: vec![],
    };
    let refuse = WriteOptions::default()
        .identifying(only)
        .refusing_unwritable();
    let error = WriteError::Id {
        at: place(1),
        cause: vertex(3),
    };
    let w = run(|cx| write_files(&parts, 0, &names, &refuse, cx)).unwrap_err();
    assert_eq!(w, error);
    let p = run(|cx| plan_files(&parts, 0, &names, &refuse, cx)).unwrap_err();
    assert_eq!(p, error);
}

/// A file that was not read leaves its part in the assembly, placed and empty.
#[test]
fn a_missing_file_is_said_and_the_rest_is_joined() {
    let [plate, brick, pin] = solids();
    let parts = assembly(&plate, &brick, &pin);
    let names = FileNames::of_parts("root.stp", &parts);
    let mut read = read_all(&split(&parts, &names), &names);
    let all = joined(&read);
    read.retain(|(name, _)| name != "Brick_1.stp");
    let j = joined(&read);
    assert_eq!(
        j.warnings,
        [JoinWarning::Missing {
            part: In { file: 0, index: 2 }
        }]
    );
    let places = |j: &Joined| j.instances.iter().map(|i| i.place).collect::<Vec<_>>();
    assert_eq!(places(&j), places(&all));
    assert_eq!(j.bodies.len(), all.bodies.len() - 3);
}

fn brick_named<'a>(name: &'a str, root: &'a str, brick: &'a Brep) -> [Part<'a>; 2] {
    [
        Part {
            name: root,
            children: vec![child(1, at([1.0, 0.0, 0.0]))],
            ..Part::default()
        },
        Part {
            name,
            bodies: vec![Body::new("brick", brick)],
            ..Part::default()
        },
    ]
}

/// `a.stp` uses the assembly of `b.stp`, which uses that of `a.stp`.
#[test]
fn two_files_that_name_each_other_end_and_say_so() {
    let brick = block(BRICK);
    let structure = |own: &str, other: &str| {
        let names = FileNames {
            structure: own.into(),
            parts: vec![String::new(), other.into()],
        };
        let f = split(&brick_named(other, own, &brick), &names);
        import_text(&f.structure.into_parts().0.text)
    };
    let read = [
        ("a.stp".to_owned(), structure("a.stp", "b.stp")),
        ("b.stp".to_owned(), structure("b.stp", "a.stp")),
    ];
    let j = joined(&read);
    let part = |file| In { file, index: 1 };
    let both = [(0, 1), (1, 0)].map(|(from, file)| JoinWarning::Loop {
        part: part(from),
        file,
    });
    assert_eq!(j.warnings, both);
    // a, b in it, and the a that b names, which is not opened again.
    assert_eq!(j.instances.len(), 3);
    assert_eq!(j.instances[1].defined_by, [In { file: 1, index: 0 }]);
    assert_eq!(
        j.instances[2].place.placed().unwrap().apply(Point3::ORIGIN),
        Point3::new(2.0, 0.0, 0.0)
    );
    assert!(j.bodies.is_empty());
}

/// A file that names itself, and a loop that does not go through the main file: only the names
/// that are part of the loop are said.
#[test]
fn a_loop_is_said_name_by_name() {
    let link = |file, to| JoinWarning::Loop {
        part: In { file, index: 1 },
        file: to,
    };
    let j = join_trees(&[("a.stp", uses("a.stp", 1))]);
    assert_eq!(j.warnings, [link(0, 0)]);
    let j = join_trees(&[
        ("a.stp", uses("b.stp", 1)),
        ("b.stp", uses("c.stp", 1)),
        ("c.stp", uses("b.stp", 1)),
    ]);
    assert_eq!(j.warnings, [link(1, 2), link(2, 1)]);
}

/// The issue's numbers: a bolt of 100 mm³ twice and a plate of 6000 mm³.
#[test]
fn two_bolts_and_a_plate_from_three_files() {
    let (bolt, plate) = (block([4.0, 5.0, 5.0]), block([60.0, 50.0, 2.0]));
    let with = |name, body| Part {
        name,
        bodies: vec![Body::new(name, body)],
        ..Part::default()
    };
    let parts = [
        Part {
            name: "asm",
            children: vec![
                child(1, at([5.0, 0.0, 2.0])),
                child(1, at([45.0, 0.0, 2.0])),
                child(2, at([0.0; 3])),
            ],
            ..Part::default()
        },
        with("bolt", &bolt),
        with("plate", &plate),
    ];
    let names = FileNames::of_parts("asm.stp", &parts);
    let mut read = read_all(&split(&parts, &names), &names);
    let files: Vec<_> = named(&read[0].1.read.products)
        .iter()
        .map(|n| (n.file.name.clone(), n.uses))
        .collect();
    assert_eq!(files, [("bolt.stp".into(), 2), ("plate.stp".into(), 1)]);
    let total = |read: &[(String, Import)]| {
        let j = joined(read);
        let volume: f64 = joined_stands(read, &j).iter().map(|s| s.0).sum();
        (volume, j)
    };
    let (volume, j) = total(&read);
    assert!((volume - 6200.0).abs() < 1e-6, "{volume}");
    assert_eq!((j.instances.len(), j.warnings.len()), (4, 0));
    read.retain(|(name, _)| name != "plate.stp");
    let (volume, j) = total(&read);
    assert!((volume - 200.0).abs() < 1e-6, "{volume}");
    let [JoinWarning::Missing { part }] = j.warnings[..] else {
        panic!("{:?}", j.warnings)
    };
    let missing = &read[part.file].1.read.products.parts[part.index];
    assert_eq!(missing.external_files[0].name, "plate.stp");
}

/// Three levels, each in a file of its own, stand as the same tree in one file does.
#[test]
fn an_assembly_with_one_file_per_level_stands_as_in_one_file() {
    let brick = block(BRICK);
    let (y, z) = ([0.0, 1.0, 0.0], [0.0, 0.0, 1.0]);
    let level = |name, children| Part {
        name,
        children,
        ..Part::default()
    };
    let leaf = |name| Part {
        name,
        bodies: vec![Body::new("brick", &brick)],
        ..Part::default()
    };
    let top = vec![
        child(1, frame([10.0, 0.0, 5.0], z, y)),
        child(1, frame([0.0, 9.0, 0.0], y, z)),
    ];
    let mid = vec![
        child(2, at([1.0, 2.0, 3.0])),
        child(2, frame([0.0, 0.0, 7.0], y, z)),
    ];
    let one = [
        level("top", top.clone()),
        level("mid", mid.clone()),
        leaf("low"),
    ];
    let one = run(|cx| write(&one, 0, &WriteOptions::default(), cx)).unwrap();
    let one = import_text(&one.into_parts().0.text);
    let expected: Vec<Stands> = one
        .read
        .products
        .placed
        .iter()
        .map(|p| stands(&one, p.body, p.world.placed().unwrap()))
        .collect();
    assert_eq!(expected.len(), 4);

    let mid = mid.into_iter().map(|c| Child { part: 1, ..c }).collect();
    let names = |structure: &str, part: &str| FileNames {
        structure: structure.into(),
        parts: vec![String::new(), part.into()],
    };
    let upper = split(
        &[level("top", top), leaf("mid")],
        &names("top.stp", "mid.stp"),
    );
    let lower_names = names("mid.stp", "low.stp");
    let lower = split(&[level("mid", mid), leaf("low")], &lower_names);
    let mut read = vec![(
        "top.stp".to_owned(),
        import_text(&upper.structure.into_parts().0.text),
    )];
    read.extend(read_all(&lower, &lower_names));
    let j = joined(&read);
    assert_eq!(j.warnings, []);
    assert_eq!(j.instances.len(), one.read.products.instances.len());
    assert_same(joined_stands(&read, &j), expected);
}

/// A structure file in inches and a part's file in millimetres are each read in their own unit.
#[test]
fn each_file_has_its_own_unit() {
    let brick = block(BRICK);
    let parts = brick_named("brick", "root", &brick);
    let names = FileNames::of_parts("root.stp", &parts);
    let f = split(&parts, &names);
    let text = f.structure.clone().into_parts().0.text;
    let unit = "(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));";
    assert_eq!(text.matches(unit).count(), 1);
    let inches = text.replace(
        unit,
        &format!(
            "(CONVERSION_BASED_UNIT('INCH',#9001)LENGTH_UNIT()NAMED_UNIT(#9002));\n\
             #9001=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#9003);\n\
             #9002=DIMENSIONAL_EXPONENTS(1.,0.,0.,0.,0.,0.,0.);\n#9003={unit}"
        ),
    );
    let mut read = read_all(&f, &names);
    read[0].1 = import_text(&inches);
    let j = joined(&read);
    let [(volume, [origin, x, _])] = joined_stands(&read, &j)[..] else {
        panic!("{:?}", j.bodies)
    };
    assert!((volume - 6.0).abs() < 1e-9, "{volume}");
    assert!((origin - Point3::new(25.4, 0.0, 0.0)).length() < 1e-9);
    assert!((x - Point3::new(26.4, 0.0, 0.0)).length() < 1e-9);
}

#[test]
fn file_names_that_cannot_be_used_are_refused() {
    let brick = block(BRICK);
    let parts = brick_named("brick", "root", &brick);
    let try_names = |structure: &str, part: &str| {
        let names = FileNames {
            structure: structure.into(),
            parts: vec![String::new(), part.into()],
        };
        run(|cx| write_files(&parts, 0, &names, &WriteOptions::default(), cx)).map(|_| ())
    };
    assert_eq!(try_names("a.stp", "b.stp"), Ok(()));
    for name in [
        "",
        "../b.stp",
        "/b.stp",
        "c:b.stp",
        "A.stp",
        "./a.stp",
        "parts/",
        "nul.stp",
        ".",
        "parts/.",
        "a.stp.",
        "a.stp ",
        "a.stp/b.stp",
    ] {
        assert_eq!(
            try_names("a.stp", name),
            Err(WriteError::FileName { part: Some(1) }),
            "{name}"
        );
    }
    assert_eq!(
        try_names("", "b.stp"),
        Err(WriteError::FileName { part: None })
    );
}

#[test]
fn file_names_are_made_from_any_part_names() {
    let named = |name| Part {
        name,
        ..Part::default()
    };
    let parts = [
        named("Bolt"),
        named("bolt"),
        named("Bolt-2"),
        named("../../x"),
        named("a:b*c"),
        named("nul"),
        named("COM1.x"),
        named(""),
        named(".."),
        named("Größe"),
    ];
    assert_eq!(
        FileNames::of_parts("a.stp", &parts).parts,
        [
            "Bolt.stp",
            "bolt-2.stp",
            "Bolt-2-2.stp",
            "_.._x.stp",
            "a_b_c.stp",
            "_nul.stp",
            "_COM1.x.stp",
            "Part.stp",
            "_.stp",
            "Größe.stp"
        ]
    );
}

// Trees built by hand, for what a writer does not write.

/// A product tree a read gives (a root that uses one brick), whose entries the trees below
/// change, so that only what they are about is written here.
fn sample() -> ProductTree {
    let brick = block(BRICK);
    let parts = brick_named("brick", "root", &brick);
    let w = run(|cx| write(&parts, 0, &WriteOptions::default(), cx)).unwrap();
    import_text(&w.into_parts().0.text).read.products
}

static SAMPLE: LazyLock<ProductTree> = LazyLock::new(sample);

fn part(name: &str, files: &[&str]) -> scx_step::Part {
    scx_step::Part {
        name: name.into(),
        external_files: files.iter().map(|f| external(f, true)).collect(),
        ..SAMPLE.parts[1].clone()
    }
}

fn external(name: &str, defines_shape: bool) -> ExternalFile {
    ExternalFile {
        document: 9,
        id: String::new(),
        version: String::new(),
        name: name.into(),
        folder: String::new(),
        kind: String::new(),
        format: String::new(),
        defines_shape,
    }
}

/// An instance of `part` in `parent`, moved by `x`.
fn used(part: usize, parent: Option<usize>, x: f64) -> Instance {
    Instance {
        part,
        parent,
        world: World::Placed(at([x, 0.0, 0.0]).to_affine()),
        ..SAMPLE.instances[usize::from(parent.is_some())].clone()
    }
}

fn body(instance: usize) -> PlacedBody {
    PlacedBody {
        instance,
        world: World::Placed(Affine::IDENTITY),
        ..SAMPLE.placed[0].clone()
    }
}

/// A file of one part with one body.
fn leaf(name: &str) -> ProductTree {
    ProductTree {
        parts: vec![part(name, &[])],
        instances: vec![used(0, None, 0.0)],
        placed: vec![body(0)],
        ..ProductTree::default()
    }
}

/// A file whose root uses, `times` over, one part defined by `file`.
fn uses(file: &str, times: usize) -> ProductTree {
    ProductTree {
        parts: vec![part("root", &[]), part("leaf", &[file])],
        instances: std::iter::once(used(0, None, 0.0))
            .chain((0..times).map(|_| used(1, Some(0), 1.0)))
            .collect(),
        placed: vec![],
        ..ProductTree::default()
    }
}

fn join_trees(files: &[(&str, ProductTree)]) -> Joined {
    let files: Vec<_> = files
        .iter()
        .map(|(name, products)| ReadFile { name, products })
        .collect();
    join(&files, 0)
}

const LEAF: In = In { file: 0, index: 1 };

/// In the assembly #42 is the pin. In the library #42 is a nut and the pin is #43.
#[test]
fn local_product_numbers_stay_in_their_file_in_either_order() {
    let product = |definition, name, files: &[&str]| scx_step::Part {
        definition,
        ..part(name, files)
    };
    let solid = |instance, entity| PlacedBody {
        body: entity,
        number: instance,
        ..body(instance)
    };
    // The pin is part 0 but instance 1. A warning must identify the part.
    let assembly = ProductTree {
        parts: vec![
            product(42, "pin", &["parts.stp"]),
            product(43, "plate", &[]),
        ],
        instances: vec![used(1, None, 0.0), used(0, Some(0), 20.0)],
        placed: vec![solid(0, 60)],
        ..ProductTree::default()
    };
    let mut library = ProductTree {
        parts: vec![product(42, "nut", &[]), product(43, "pin", &[])],
        instances: vec![used(0, None, 0.0), used(1, None, 0.0)],
        placed: vec![solid(0, 60), solid(1, 61)],
        ..ProductTree::default()
    };
    let main = ReadFile {
        name: "plate.stp",
        products: &assembly,
    };
    let at_x = |x| Place::Placed(at([x, 0.0, 0.0]).to_affine());
    let check_assembly = |j: &Joined, file| {
        let plate = In { file, index: 0 };
        assert_eq!(j.instances[0].instance, plate);
        assert_eq!(j.instances[0].parent, None);
        assert!(j.instances[0].defined_by.is_empty());
        assert_eq!(j.instances[0].place, Place::Placed(Affine::IDENTITY));
        let local = j.bodies.iter().find(|b| b.instance == 0).unwrap();
        assert_eq!(local.body, plate);
        assert_eq!(local.place, Place::Placed(Affine::IDENTITY));
        assert_eq!(j.instances[1].instance, In { file, index: 1 });
        assert_eq!(j.instances[1].parent, Some(0));
        assert_eq!(j.instances[1].place, at_x(20.0));
    };

    let pin_part = |file| In { file, index: 0 };
    let missing = join(&[main], 0);
    assert_eq!(
        missing.warnings,
        [JoinWarning::Missing { part: pin_part(0) }]
    );
    assert_eq!((missing.instances.len(), missing.bodies.len()), (2, 1));
    check_assembly(&missing, 0);
    assert!(missing.instances[1].defined_by.is_empty());

    for cycle in [false, true] {
        if cycle {
            // The pin now uses the assembly. Only this return link must stay open.
            library.parts.push(product(44, "plate", &["plate.stp"]));
            library.instances.push(used(2, Some(1), 5.0));
        }
        let parts = ReadFile {
            name: "parts.stp",
            products: &library,
        };
        for (files, a, b) in [([main, parts], 0, 1), ([parts, main], 1, 0)] {
            let j = join(&files, a);
            check_assembly(&j, a);
            let source = In { file: b, index: 1 };
            assert_eq!(j.instances[1].defined_by, [source]);
            assert_eq!(j.bodies.len(), 2);
            let remote = j.bodies.iter().find(|body| body.instance == 1).unwrap();
            assert_eq!(remote.body, source);
            assert_eq!(remote.place, at_x(20.0));
            if cycle {
                let back = In { file: b, index: 2 };
                let link = |part, file| JoinWarning::Loop { part, file };
                assert_eq!(j.warnings, [link(pin_part(a), b), link(back, a)]);
                assert_eq!(j.instances.len(), 3);
                assert_eq!(j.instances[2].instance, back);
                assert_eq!(j.instances[2].parent, Some(1));
                assert!(j.instances[2].defined_by.is_empty());
                assert_eq!(j.instances[2].place, at_x(25.0));
            } else {
                assert_eq!(j.warnings, []);
                assert_eq!(j.instances.len(), 2);
            }
        }
    }
}

/// A location that leads out of the folder is found only where the caller read a file of just
/// that name; a name is taken from the folder of the file that states it.
#[test]
fn a_name_is_matched_from_the_folder_of_its_file() {
    let missing = [JoinWarning::Missing { part: LEAF }];
    for (main, names, read, found) in [
        ("a.stp", "../../x.stp", "x.stp", false),
        ("a.stp", "../../x.stp", "../../x.stp", true),
        ("a.stp", "./parts\\x.stp", "parts/x.stp", true),
        ("sub/a.stp", "x.stp", "sub/x.stp", true),
        ("sub/a.stp", "x.stp", "x.stp", false),
        ("sub/a.stp", "../x.stp", "x.stp", true),
        ("a.stp", "X.stp", "x.stp", false),
        ("a.stp", "/x.stp", "x.stp", false),
    ] {
        let j = join_trees(&[(main, uses(names, 1)), (read, leaf("leaf"))]);
        assert_eq!(j.bodies.len(), usize::from(found), "{main} {names} {read}");
        assert_eq!(j.warnings, if found { &[][..] } else { &missing });
    }
    // Two files of one name: which is meant is not known.
    let j = join_trees(&[
        ("a.stp", uses("x.stp", 1)),
        ("x.stp", leaf("leaf")),
        ("./x.stp", leaf("leaf")),
    ]);
    assert_eq!(j.warnings, missing);
}

#[test]
fn the_product_of_a_file_with_several_is_found_by_number_then_name() {
    let mut library = ProductTree {
        parts: vec![part("nut", &[]), part("leaf", &[]), part("doc", &[])],
        instances: (0..3).map(|p| used(p, None, 0.0)).collect(),
        placed: vec![body(0), body(1)],
        ..ProductTree::default()
    };
    let mut main = uses("lib.stp", 1);
    let j = join_trees(&[("a.stp", main.clone()), ("lib.stp", library.clone())]);
    assert_eq!(j.instances[1].defined_by, [In { file: 1, index: 1 }]);
    assert_eq!((j.bodies.len(), j.warnings.len()), (1, 0));
    // The part number goes before the name.
    main.parts[1].part_number = "N-1".into();
    library.parts[0].part_number = "N-1".into();
    let j = join_trees(&[("a.stp", main), ("lib.stp", library.clone())]);
    assert_eq!(j.instances[1].defined_by, [In { file: 1, index: 0 }]);
    // Neither known: both products that hold something are the part's components.
    library.parts[1].name = "washer".into();
    let j = join_trees(&[("a.stp", uses("lib.stp", 1)), ("lib.stp", library)]);
    assert_eq!(
        j.warnings,
        [JoinWarning::SeveralProducts {
            part: LEAF,
            file: 1
        }]
    );
    let parents: Vec<_> = j.instances.iter().map(|i| i.parent).collect();
    assert_eq!(parents, [None, Some(0), Some(1), Some(1)]);
    assert_eq!(j.bodies.len(), 2);
}

/// What a part has in its own file is not joined to it a second time.
#[test]
fn bodies_and_components_do_not_stand_twice() {
    let mut main = uses("x.stp", 1);
    main.placed.push(body(1));
    let j = join_trees(&[("a.stp", main), ("x.stp", leaf("leaf"))]);
    assert_eq!(j.bodies.len(), 1);
    assert_eq!(
        j.warnings,
        [JoinWarning::OwnBodies {
            part: LEAF,
            file: 1
        }]
    );
    // The main file's root has a component and names the file of the whole assembly, which
    // has it too, beside a body of the root's own.
    let main = ProductTree {
        parts: vec![part("root", &["x.stp"]), part("leaf", &[])],
        instances: vec![used(0, None, 0.0), used(1, Some(0), 1.0)],
        placed: vec![body(1)],
        ..ProductTree::default()
    };
    let mut whole = main.clone();
    whole.parts[0].external_files.clear();
    whole.placed.insert(0, body(0));
    let j = join_trees(&[("a.stp", main), ("x.stp", whole)]);
    assert_eq!((j.instances.len(), j.bodies.len()), (2, 2));
    assert_eq!(
        j.warnings,
        [JoinWarning::ComponentsLeftOut {
            part: In { file: 0, index: 0 },
            file: 1
        }]
    );
}

/// Of two files that both say they are the part's shape one is joined, and the other is named.
#[test]
fn a_second_file_of_the_parts_shape_is_not_dropped_unsaid() {
    let mut main = uses("model.stp", 2);
    main.parts[1]
        .external_files
        .extend([external("other.stp", true), external("model.stp", true)]);
    let j = join_trees(&[
        ("a.stp", main),
        ("model.stp", leaf("leaf")),
        ("other.stp", leaf("leaf")),
    ]);
    assert!(j.bodies.len() == 2 && j.bodies.iter().all(|b| b.body.file == 1));
    let said = JoinWarning::AlsoRead {
        part: LEAF,
        file: 2,
    };
    assert_eq!(j.warnings, [said]);
}

/// Of a drawing and a model, both read, the model that says it is the shape is joined.
#[test]
fn the_file_that_defines_the_shape_goes_first() {
    let mut main = uses("model.stp", 2);
    main.parts[1]
        .external_files
        .insert(0, external("sheet.stp", false));
    let (sheet, model) = (leaf("sheet"), leaf("leaf"));
    let files = [
        ("a.stp", &main),
        ("sheet.stp", &sheet),
        ("model.stp", &model),
    ]
    .map(|(name, products)| ReadFile { name, products });
    let from = |j: &Joined| j.bodies.iter().map(|b| b.body.file).collect::<Vec<_>>();
    let j = join(&files, 0);
    assert_eq!(from(&j), [2, 2]);
    assert_eq!(j.warnings, []);
    // The caller's own rule is asked once for each file named, however often it is used.
    let mut asked = 0;
    let j = join_with(&files, 0, |from, f| {
        asked += 1;
        assert_eq!(from, 0);
        (f.name == "sheet.stp").then_some(1)
    });
    assert_eq!(asked, 2);
    assert_eq!(from(&j), [1, 1]);
    // The sheet may be no shape of the part's: said, since the model was not read.
    let said = JoinWarning::NotTheShape {
        part: LEAF,
        file: 1,
    };
    assert_eq!(j.warnings, [said]);
    // An index past the list is a file not read.
    let j = join_with(&files, 0, |_, _| Some(3));
    assert_eq!(j.warnings, [JoinWarning::Missing { part: LEAF }]);
}

/// A part placed nowhere keeps its joined body, with the cause and the file it is in.
#[test]
fn a_part_without_a_placement_keeps_its_joined_body() {
    let mut main = uses("x.stp", 1);
    let why = Unplaced::NoRelationship { occurrence: 5 };
    main.instances[1].world = World::Unplaced(why);
    let j = join_trees(&[("a.stp", main), ("x.stp", leaf("leaf"))]);
    assert_eq!(j.bodies.len(), 1);
    assert_eq!(j.bodies[0].place, Place::Unplaced { file: 0, why });
}

/// Files that each use the next one ten times are 10^n instances from n small files; and a
/// chain of files ends where a chain of sub-assemblies does.
#[test]
fn files_built_to_grow_without_end_are_cut_and_say_so() {
    let chain = |n: usize, times| -> Vec<(String, ProductTree)> {
        (0..n)
            .map(|k| (format!("{k}.stp"), uses(&format!("{}.stp", k + 1), times)))
            .collect()
    };
    let run = |files: &[(String, ProductTree)]| {
        let files: Vec<_> = files
            .iter()
            .map(|(name, products)| ReadFile { name, products })
            .collect();
        join(&files, 0)
    };
    let j = run(&chain(12, 10));
    assert_eq!(j.instances.len(), MAX_VISITS);
    assert!(j.warnings.contains(&JoinWarning::InstancesLeftOut));
    // Files that are each only the next one add no level, and are cut by their own number.
    let mut same = chain(40, 0);
    for (k, (_, tree)) in same.iter_mut().enumerate() {
        tree.parts[0] = part("root", &[&format!("{}.stp", k + 1)]);
    }
    let j = run(&same);
    assert_eq!(
        j.warnings,
        [JoinWarning::TooDeep {
            part: In { file: 32, index: 0 },
            file: 33
        }]
    );
    // One use of the next in each is one level more in each.
    let j = run(&chain(40, 1));
    assert_eq!(j.instances.len(), 33);
    assert_eq!(
        j.warnings,
        [JoinWarning::ComponentTooDeep {
            part: In { file: 32, index: 1 },
        }]
    );
    let mut many = chain(5, 10);
    many.push(("5.stp".into(), leaf("leaf")));
    let j = run(&many);
    assert_eq!(j.bodies.len(), scx_step::MAX_PLACED);
    assert_eq!(j.warnings, [JoinWarning::BodiesLeftOut]);
    assert_eq!(join(&[], 0), Joined::default());
}

/// Structure files with references and records damaged at random are read and joined or refused,
/// and what is joined points into the files.
#[test]
fn damaged_structure_files_do_no_harm() {
    let [plate, brick, pin] = solids();
    let parts = assembly(&plate, &brick, &pin);
    let names = FileNames::of_parts("root.stp", &parts);
    let text = split(&parts, &names).structure.into_parts().0.text;
    let lines: Vec<&str> = text.lines().collect();
    let first = lines.iter().position(|l| *l == "DATA;").unwrap() + 1;
    let count = lines.len() - first - 2;
    let mut state = 430_u64;
    let mut random = |n: usize| {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (state >> 33) as usize % n
    };
    let leaves = [leaf("Brick/1"), leaf("Pin")];
    let mut read_some = 0;
    for _ in 0..500 {
        let mut damaged: Vec<String> = lines.iter().map(|l| (*l).to_owned()).collect();
        for _ in 0..=random(6) {
            let at = first + random(count);
            let line = &mut damaged[at];
            match random(3) {
                // Another entity in place of one it names.
                0 => {
                    if let Some(r) = line.rfind('#').filter(|r| *r > 0) {
                        let end = line[r + 1..]
                            .find(|c: char| !c.is_ascii_digit())
                            .map_or(line.len(), |e| r + 1 + e);
                        line.replace_range(r + 1..end, &(1 + random(count)).to_string());
                    }
                }
                1 => line.clear(),
                _ => *line = line.replace("''", "$"),
            }
        }
        let Ok(parsed) = parse(&damaged.join("\n")) else {
            continue;
        };
        let Ok(read) = scx_step::read(&parsed.exchange, &ReadOptions::default()) else {
            continue;
        };
        read_some += 1;
        let files = [
            ("root.stp", &read.products),
            ("Brick_1.stp", &leaves[0]),
            ("Pin.stp", &read.products),
        ]
        .map(|(name, products)| ReadFile { name, products });
        let j = join(&files, 0);
        for (at, i) in j.instances.iter().enumerate() {
            assert!(i.parent.is_none_or(|p| p < at));
            let tree = files[i.instance.file].products;
            assert!(i.instance.index < tree.instances.len());
        }
        for b in &j.bodies {
            assert!(b.instance < j.instances.len());
            assert!(b.body.index < files[b.body.file].products.placed.len());
        }
    }
    assert!(read_some > 100, "{read_some}");
}

/// What a part says is looked at once, not at each of its uses: a long name against a file of
/// two products (100,000 looks at 256 KiB), and a long list of files none of which was read.
#[test]
fn a_part_used_very_often_is_looked_at_once() {
    let uses_of = |file: &str| uses(file, 90_000);
    let mut named = uses_of("lib.stp");
    named.parts[1].name = " ".repeat(1 << 18);
    let mut library = uses("low.stp", 1);
    library.instances[1].parent = None;
    library.parts[1].external_files.clear();
    let j = join_trees(&[("a.stp", named), ("lib.stp", library)]);
    assert!(j.warnings.contains(&JoinWarning::SeveralProducts {
        part: LEAF,
        file: 1
    }));
    let mut listed = uses_of("none.stp");
    listed.parts[1].external_files = vec![external("none.stp", false); 90_000];
    let j = join_trees(&[("a.stp", listed)]);
    assert_eq!(j.warnings, [JoinWarning::Missing { part: LEAF }]);
}

/// What a part's body carries comes back on that part's body, and nowhere else, when the assembly
/// is written as files, read and joined: its colour, a face's own colour, its layer, its material
/// and its PMI with the standard. Beside it stands a part of the same shape with none of these.
#[test]
fn colour_layer_material_and_pmi_come_back_on_their_parts_body() {
    let brick = block(BRICK);
    let top = |b: &Brep| {
        let on_top = |f: &scx_brep::Face<'_>| match f.surface() {
            Surface::Plane(p) => {
                (p.frame().origin().z - BRICK[2]).abs() < 1e-9 && {
                    (p.frame().z().z.abs() - 1.0).abs() < 1e-12
                }
            }
            _ => false,
        };
        b.faces().find(on_top).unwrap().id()
    };
    let red = Colour::new([1.0, 0.0, 0.0], 0.25, "Signal").unwrap();
    let green = [(top(&brick), Colour::opaque([0.0, 0.5, 0.0]).unwrap())];
    let steel = Material {
        name: "Steel".into(),
        density: 7.85,
    };
    let datum = Datum {
        letters: "A".into(),
        items: vec![On {
            body: 0,
            item: Item::Face(top(&brick)),
        }],
    };
    let parts = [
        Part {
            name: "asm",
            children: vec![child(1, at([9.0, 0.0, 0.0])), child(2, at([0.0; 3]))],
            ..Part::default()
        },
        Part {
            name: "rich",
            part_number: "R-1",
            bodies: vec![Body {
                colour: Some(&red),
                faces: &green,
                layer: "Rails",
                material: Some(&steel),
                ..Body::new("rich body", &brick)
            }],
            pmi: Pmi {
                standard: Some(Standard::Iso1101),
                datums: vec![datum.clone()],
                ..Pmi::default()
            },
            ..Part::default()
        },
        Part {
            name: "plain",
            bodies: vec![Body::new("plain body", &brick)],
            ..Part::default()
        },
    ];
    let names = FileNames::of_parts("asm.stp", &parts);
    let f = split(&parts, &names);
    let read = read_all(&f, &names);
    let exchanges: Vec<Exchange> = std::iter::once(&f.structure)
        .chain(f.parts.iter().map(|p| &p.written))
        .map(|w| w.clone().into_parts().0.exchange)
        .collect();
    let j = joined(&read);
    // The standard is a document reference in the part's file, and is no file to look for.
    assert_eq!(j.warnings, []);
    assert_eq!(j.bodies.len(), 2);

    let mut seen = Vec::new();
    for body in &j.bodies {
        let (file, ex) = (&read[body.body.file].1, &exchanges[body.body.file]);
        let used = &j.instances[body.instance];
        let user = &read[used.instance.file].1.read.products;
        let name = &user.parts[user.instances[used.instance.index].part].name;
        seen.push(name.as_str());
        let entity = file.read.products.placed[body.body.index].body;
        let built = file.built.iter().find(|b| b.entity == entity).unwrap();
        let look = presentation(ex);
        let pmi = pmi::read(ex);
        assert_eq!(pmi.skipped, vec![]);
        if name == "plain" {
            assert!(look.styles.is_empty() && look.layers.is_empty());
            assert!(material::read(ex).is_empty() && pmi.parts.is_empty());
            continue;
        }
        assert_eq!(name, "rich");
        let x = body.place.placed().unwrap().apply(Point3::ORIGIN).x;
        assert!((x - 9.0).abs() < 1e-12);

        let style = &look.styles[&entity];
        assert_eq!(
            (style.colour, style.name.as_deref(), style.opacity),
            ([1.0, 0.0, 0.0], Some("Signal"), Some(0.25))
        );
        let own_top = top(&built.body);
        let face = built.faces.iter().find(|f| f.1 == own_top).unwrap().0;
        assert_eq!(look.styles[&face].colour, [0.0, 0.5, 0.0]);
        assert_eq!(look.styles.len(), 2);

        let [layer] = &look.layers[..] else {
            panic!("{:?}", look.layers)
        };
        assert_eq!(
            (layer.name.as_str(), &layer.items),
            ("Rails", &vec![entity])
        );

        // The material is the part's, whose product the joined instance is defined by.
        let [defined] = used.defined_by[..] else {
            panic!("{used:?}")
        };
        assert_eq!(defined.file, body.body.file);
        let tree = &file.read.products;
        let part = &tree.parts[tree.instances[defined.index].part];
        assert_eq!(part.part_number, "R-1");
        assert_eq!(
            material::read(ex),
            [material::Stated {
                target: material::Target::Definition(part.definition),
                name: Some("Steel".into()),
                density: Some(7.85),
                name_too_long: false,
            }]
        );

        let [on_part] = &pmi.parts[..] else {
            panic!("{:?}", pmi.parts)
        };
        assert_eq!(on_part.pmi.standard, Some(Standard::Iso1101));
        let back = pmi::on_bodies(&pmi, &file.built).parts.remove(0);
        assert!(back.left.is_empty());
        let mut expected = datum.clone();
        expected.items[0].item = Item::Face(own_top);
        assert_eq!(back.pmi.datums, [expected]);
    }
    assert_eq!(seen, ["rich", "plain"]);
    // The structure file repeats none of it.
    let look = presentation(&exchanges[0]);
    assert!(look.styles.is_empty() && look.layers.is_empty());
    assert!(material::read(&exchanges[0]).is_empty());
    assert!(pmi::read(&exchanges[0]).parts.is_empty());
}

/// A chain of files that ends at a part with components gives a part that has its own only the
/// body: the restriction holds through every file on the way, not for the next one alone.
#[test]
fn components_do_not_come_back_through_a_second_file() {
    let mut main = uses("unused.stp", 1);
    main.parts = vec![part("root", &[]), part("sub", &["x.stp"]), part("own", &[])];
    main.instances.push(used(2, Some(1), 1.0));
    let mut on = leaf("sub");
    on.parts = vec![part("sub", &["y.stp"])];
    on.placed.clear();
    let mut whole = uses("unused.stp", 1);
    whole.parts = vec![part("sub", &[]), part("own", &[])];
    whole.placed = vec![body(0), body(1)];
    let j = join_trees(&[("a.stp", main), ("x.stp", on), ("y.stp", whole)]);
    assert_eq!(j.instances.len(), 3);
    assert_eq!(j.bodies.len(), 1);
    assert_eq!(j.bodies[0].body, In { file: 2, index: 0 });
    assert_eq!(
        j.warnings,
        [JoinWarning::ComponentsLeftOut {
            part: In { file: 1, index: 0 },
            file: 2
        }]
    );
}

/// The levels count across files: two chains of 20 in two files are cut where one of 40 in one
/// file is, and a part cut in one place stands whole where there is room.
#[test]
fn levels_are_counted_across_files() {
    let chain = |levels: usize, file: &[&str]| ProductTree {
        parts: (0..=levels)
            .map(|k| part("p", if k == levels { file } else { &[] }))
            .collect(),
        instances: (0..=levels)
            .map(|k| used(k, k.checked_sub(1), 1.0))
            .collect(),
        placed: vec![body(levels)],
        ..ProductTree::default()
    };
    let upper = |levels| {
        let mut upper = chain(levels, &["low.stp"]);
        upper.placed.clear();
        upper
    };
    let deepest = |j: &Joined| {
        let mut levels: Vec<usize> = Vec::new();
        for i in &j.instances {
            levels.push(i.parent.map_or(0, |p| levels[p] + 1));
        }
        levels.into_iter().max().unwrap()
    };
    // Exactly the 32 levels below the root that one file may have, and more.
    let j = join_trees(&[("a.stp", upper(12)), ("low.stp", chain(20, &[]))]);
    assert_eq!((deepest(&j), j.bodies.len(), j.warnings.len()), (32, 1, 0));
    let j = join_trees(&[("a.stp", upper(20)), ("low.stp", chain(20, &[]))]);
    assert_eq!((deepest(&j), j.bodies.len()), (32, 0));
    let part_13 = In { file: 1, index: 13 };
    assert_eq!(
        j.warnings,
        [JoinWarning::ComponentTooDeep { part: part_13 }]
    );
    // Used at the top as well, the same file is whole there.
    let mut both = upper(20);
    both.instances.push(used(20, Some(0), 1.0));
    let j = join_trees(&[("a.stp", both), ("low.stp", chain(20, &[]))]);
    assert_eq!((deepest(&j), j.bodies.len()), (32, 1));
    // Several products of a file are one level below the part, too.
    let mut library = chain(0, &[]);
    library.parts = vec![part("x", &[]), part("y", &[])];
    library.instances = vec![used(0, None, 0.0), used(1, None, 0.0)];
    library.placed = vec![body(0), body(1)];
    let j = join_trees(&[("a.stp", upper(32)), ("low.stp", library)]);
    assert_eq!((deepest(&j), j.bodies.len()), (32, 0));
}

/// A large file that is cut almost whole at each of very many places is not gone through at each.
#[test]
fn a_cut_file_is_not_gone_through_at_every_use() {
    let mut deep = uses("wide.stp", 0);
    deep.parts = (0..32)
        .map(|k| part("p", if k == 31 { &["wide.stp"] } else { &[] }))
        .collect();
    deep.instances = (0..31).map(|k| used(k, k.checked_sub(1), 1.0)).collect();
    let user = used(31, Some(30), 1.0);
    deep.instances.extend(vec![user; 40_000]);
    // One component, with very many components of its own.
    let mut wide = uses("none", 1);
    wide.parts[1].external_files.clear();
    let below = used(1, Some(1), 1.0);
    wide.instances.extend(vec![below; 90_000]);
    let j = join_trees(&[("a.stp", deep), ("wide.stp", wide)]);
    assert!(j.warnings.contains(&JoinWarning::ComponentTooDeep {
        part: In { file: 1, index: 1 }
    }));
}

/// Generated names never meet the structure file's, however that is written, nor each other.
#[test]
fn generated_names_are_apart_from_the_structure_files() {
    let brick = block(BRICK);
    let parts = brick_named("root", "asm", &brick);
    for structure in [
        "root.stp",
        "./root.stp",
        "Root.STP",
        "sub/root.stp",
        "sub\\.\\root.stp",
    ] {
        let names = FileNames::of_parts(structure, &parts);
        assert_eq!(names.parts[1], "root-2.stp", "{structure}");
        split(&parts, &names);
    }
}

/// Parts' names count from the structure file's folder, so there they are compared.
#[test]
fn a_parts_file_may_not_be_the_structure_file_from_its_folder() {
    let brick = block(BRICK);
    let parts = brick_named("brick", "asm", &brick);
    let try_names = |structure: &str, part: &str| {
        let names = FileNames {
            structure: structure.into(),
            parts: vec![String::new(), part.into()],
        };
        run(|cx| write_files(&parts, 0, &names, &WriteOptions::default(), cx)).map(|_| ())
    };
    let refused = Err(WriteError::FileName { part: Some(1) });
    assert_eq!(try_names("sub/root.stp", "root.stp"), refused);
    assert_eq!(try_names("sub/root.stp", "sub/root.stp"), Ok(()));
    // A file cannot be a folder of another, whichever is named first.
    assert_eq!(try_names("sub/root.stp", "root.stp/x.stp"), refused);
    assert_eq!(try_names("root.stp", "parts/root.stp"), Ok(()));
}

/// Every name is one a file system with 255 bytes for a name takes, numbered ones too.
#[test]
fn generated_names_are_short_enough_in_bytes() {
    let names = [
        "\u{754c}".repeat(84),
        "\u{20bb7}".repeat(300),
        "x".repeat(300),
    ];
    let parts: Vec<Part<'_>> = names
        .iter()
        .flat_map(|n| [n, n])
        .map(|name| Part {
            name,
            ..Part::default()
        })
        .collect();
    let made = FileNames::of_parts("a.stp", &parts).parts;
    for name in &made {
        assert!(name.len() <= 255 && name.ends_with(".stp"), "{name}");
    }
    assert!(made[0].starts_with("\u{754c}\u{754c}") && made[1].ends_with("-2.stp"));
}

/// A structure name that is no file's (a folder, a step up) still gives the parts names, and is
/// refused where the files are written.
#[test]
fn a_structure_name_that_is_no_file_is_refused_when_written() {
    let brick = block(BRICK);
    let parts = brick_named("brick", "asm", &brick);
    for structure in [
        "", " ", ".", "..", "/", "parts/", "parts\\", "parts/.", "parts/..", "../", "./", "a/ ./",
    ] {
        let names = FileNames::of_parts(structure, &parts);
        assert_eq!(names.structure, structure);
        assert_eq!(names.parts, ["asm.stp", "brick.stp"], "{structure:?}");
        let got = run(|cx| write_files(&parts, 0, &names, &WriteOptions::default(), cx));
        assert_eq!(
            got.map(|_| ()),
            Err(WriteError::FileName { part: None }),
            "{structure:?}"
        );
    }
}

/// Names that are one file where upper and lower case are alike are never two files' names, also
/// where a letter has two lower cases or an upper case of two letters.
#[test]
fn letters_with_several_lower_cases_are_one_name() {
    let brick = block(BRICK);
    for (a, b) in [
        ("\u{3a3}", "\u{3c2}"),
        ("\u{3c3}", "\u{3c2}"),
        ("OD\u{39f}\u{3a3}", "od\u{3bf}\u{3c3}"),
        ("\u{17f}", "S"),
        ("\u{b5}", "\u{3bc}"),
        ("stra\u{df}e", "STRASSE"),
        ("\u{df}", "\u{1e9e}"),
        ("\u{1e9e}", "ss"),
        ("\u{212a}", "k"),
        ("\u{c4}", "\u{e4}"),
    ] {
        let parts = brick_named(a, b, &brick);
        let names = FileNames::of_parts("structure.stp", &parts);
        // The root of `brick_named` is the second name, and comes first.
        assert_eq!(names.parts, [format!("{b}.stp"), format!("{a}-2.stp")]);
        split(&parts, &names);
        let names = FileNames {
            structure: format!("{a}.stp"),
            parts: vec![String::new(), format!("{b}.stp")],
        };
        let got = run(|cx| write_files(&parts, 0, &names, &WriteOptions::default(), cx));
        assert_eq!(
            got.map(|_| ()),
            Err(WriteError::FileName { part: Some(1) }),
            "{a} {b}"
        );
    }
}

/// A location from a drive or a root is found as it is, from whatever folder it is named; one
/// from the folder of a file that lies at a root stays at that root.
#[test]
fn a_location_from_a_drive_or_a_root_is_found_as_it_is() {
    for (main, names, read, found) in [
        ("a.stp", "C:\\parts\\bolt.stp", "C:\\parts\\bolt.stp", true),
        (
            "sub/a.stp",
            "C:\\parts\\bolt.stp",
            "C:\\parts\\bolt.stp",
            true,
        ),
        (
            "sub/a.stp",
            "c:/parts/./bolt.stp",
            "C:\\parts\\bolt.stp",
            true,
        ),
        ("D:\\x\\a.stp", "C:\\bolt.stp", "C:/bolt.stp", true),
        ("sub/a.stp", "/parts/bolt.stp", "/parts/bolt.stp", true),
        ("C:\\x\\a.stp", "bolt.stp", "C:\\x\\bolt.stp", true),
        ("C:\\x\\a.stp", "..\\bolt.stp", "C:\\bolt.stp", true),
        ("C:\\a.stp", "bolt.stp", "C:\\bolt.stp", true),
        ("/a.stp", "bolt.stp", "/bolt.stp", true),
        // A root has nothing above it, and a drive is no folder that a step up leaves.
        ("a.stp", "C:\\..\\bolt.stp", "C:\\bolt.stp", true),
        ("a.stp", "C:\\..\\bolt.stp", "bolt.stp", false),
        ("a.stp", "C:\\bolt.stp", "D:\\bolt.stp", false),
        ("a.stp", "C:\\bolt.stp", "bolt.stp", false),
        // Without a separator it is no path from the drive's root, and stays a name.
        ("sub/a.stp", "C:bolt.stp", "sub/C:bolt.stp", true),
        ("sub/a.stp", "C:bolt.stp", "C:\\bolt.stp", false),
    ] {
        let j = join_trees(&[(main, uses(names, 1)), (read, leaf("leaf"))]);
        assert_eq!(j.bodies.len(), usize::from(found), "{main} {names} {read}");
    }
}
