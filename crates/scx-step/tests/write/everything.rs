// Written for solidcorex. Apache-2.0.
//! One assembly with every record the writer has (PF8600): written, read back into the writer's
//! own input, and written again as the same records ([`same_file`]). A record one of the two sides
//! loses, changes or puts on another item makes the second file another one.

use std::collections::BTreeMap;

use super::pmi::{cylinders, every_kind, plane};
use super::same_file::differences;
use super::*;
use scx_brep::FaceId;
use scx_num::math::Affine;
use scx_step::attributes::{self, Item as AttributeItem, Limits, On as AttributeOn, Reason, Value};
use scx_step::ids::{self, FileTarget, Relationship, Role, Version};
use scx_step::pmi::{Item, On, Pmi, Record, on_bodies, read as read_pmi};
use scx_step::write::Attribute;
use scx_step::write::{Identifier, Ids, LengthUnit, Target as Stands};

/// A body as the writer takes it, with what it borrows.
struct OwnBody {
    name: String,
    body: Brep,
    colour: Option<Colour>,
    faces: Vec<(FaceId, Colour)>,
    layer: String,
    material: Option<Material>,
    named: Vec<(FaceId, String)>,
    attributes: Vec<(FaceId, OwnAttribute)>,
}

/// A user attribute: its name, its value and its group.
#[derive(Clone)]
struct OwnAttribute(String, Value, String);

impl OwnAttribute {
    fn given(&self) -> Attribute<'_> {
        Attribute {
            group: &self.2,
            ..Attribute::new(&self.0, self.1.clone())
        }
    }
}

/// A child: a part, its placement, its name, its designator, its attributes and its own material.
struct OwnChild {
    part: usize,
    placement: Frame,
    name: String,
    designator: String,
    attributes: Vec<OwnAttribute>,
    material: Option<Material>,
}

/// A part likewise.
pub(super) struct OwnPart {
    name: String,
    part_number: String,
    revision: String,
    description: String,
    bodies: Vec<OwnBody>,
    children: Vec<OwnChild>,
    pmi: Pmi<On>,
    attributes: Vec<OwnAttribute>,
}

pub(super) fn write_all(parts: &[OwnPart]) -> String {
    write_with(parts, Ids::default())
}

/// The file of `parts` that carries `ids`, with nothing left out of it.
fn write_with(parts: &[OwnPart], ids: Ids) -> String {
    write_in(parts, ids, LengthUnit::Millimetre)
}

/// [`write_with`] with the lengths in `unit`.
pub(super) fn write_in(parts: &[OwnPart], ids: Ids, unit: LengthUnit) -> String {
    let mut names = Vec::new();
    for (part, p) in parts.iter().enumerate() {
        for (body, b) in p.bodies.iter().enumerate() {
            names.extend(b.named.iter().map(|(face, name)| FaceName {
                part,
                body,
                face: *face,
                name: name.clone(),
            }));
        }
    }
    let on_faces: Vec<Vec<Vec<(FaceId, Attribute<'_>)>>> = parts
        .iter()
        .map(|p| {
            let of = p.bodies.iter().map(|b| &b.attributes);
            of.map(|l| l.iter().map(|(f, a)| (*f, a.given())).collect())
                .collect()
        })
        .collect();
    let parts: Vec<Part<'_>> = parts
        .iter()
        .zip(&on_faces)
        .map(|(p, on_faces)| Part {
            name: &p.name,
            part_number: &p.part_number,
            revision: &p.revision,
            description: &p.description,
            bodies: p
                .bodies
                .iter()
                .zip(on_faces)
                .map(|(b, on_faces)| Body {
                    colour: b.colour.as_ref(),
                    faces: &b.faces,
                    layer: &b.layer,
                    material: b.material.as_ref(),
                    face_attributes: on_faces,
                    ..Body::new(&b.name, &b.body)
                })
                .collect(),
            children: p
                .children
                .iter()
                .map(|c| Child {
                    name: &c.name,
                    reference_designator: &c.designator,
                    attributes: c.attributes.iter().map(OwnAttribute::given).collect(),
                    material: c.material.as_ref(),
                    ..Child::new(c.part, c.placement)
                })
                .collect(),
            pmi: p.pmi.clone(),
            construction: Vec::new(),
            curves: Vec::new(),
            attributes: p.attributes.iter().map(OwnAttribute::given).collect(),
            ..Part::default()
        })
        .collect();
    let opts = WriteOptions::default()
        .named("machine")
        .naming_faces(names)
        .identifying(ids)
        .in_unit(unit);
    let w = run(|cx| write(&parts, 0, &opts, cx)).unwrap();
    assert_eq!(w.omitted, []);
    w.into_parts().0.text
}

/// A machine: a plate, and twice a unit of the same plate and of a group of a block and two
/// pins, once turned a quarter about z and once laid over. The plate has a part number, a
/// revision, a colour, a green hole, a named top and a layer it shares with the block; every
/// kind of PMI is on the group, whose pins are of two materials. The plate has a description and
/// attributes, on itself, on its top and on one of its places, which has a designator and is of
/// another material. So is one of the group, in the unit that is placed twice.
pub(super) fn machine() -> Vec<OwnPart> {
    let own = |name: &str, body: Brep| OwnBody {
        name: name.to_owned(),
        body,
        colour: None,
        faces: vec![],
        layer: String::new(),
        material: None,
        named: vec![],
        attributes: vec![],
    };
    let part = |name: &str, bodies, children| OwnPart {
        name: name.to_owned(),
        part_number: String::new(),
        revision: String::new(),
        description: String::new(),
        bodies,
        children,
        pmi: Pmi::default(),
        attributes: vec![],
    };
    let child = |part, placement, name: &str| OwnChild {
        part,
        placement,
        name: name.to_owned(),
        designator: String::new(),
        attributes: vec![],
        material: None,
    };
    let said = |name: &str, value, group: &str| OwnAttribute(name.into(), value, group.into());
    let of = |name: &str, density| Material {
        name: name.to_owned(),
        density,
    };
    let (x, y, z) = ([1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]);

    let hole = scx_make::cylinder(
        &at([20.0, 10.0, -1.0]),
        mm(4.0),
        mm(8.0),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let slab = block([0.0; 3], [60.0, 30.0, 5.0]);
    let slab = run(|cx| boolean(&slab, &hole, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let mut plate = own("Plate body", slab);
    plate.colour = Some(Colour::new([1.0, 0.0, 0.0], 0.25, "Signal").unwrap());
    let green = Colour::opaque([0.0, 0.5, 0.0]).unwrap();
    plate.faces = vec![(cylinders(&plate.body)[0].1, green)];
    plate.layer = "Sheets".to_owned();
    plate.material = Some(of("Steel", 7.85));
    let top = plane(&plate.body, 2, 5.0);
    plate.named = vec![(top, "Top".to_owned())];
    plate.attributes = vec![(top, said("finish", Value::Text("ground".into()), ""))];

    let (bodies, pmi) = every_kind();
    let mut group: Vec<OwnBody> = ["Block", "Pin 1", "Pin 2"]
        .into_iter()
        .zip(bodies)
        .map(|(name, body)| own(name, body))
        .collect();
    group[0].layer = "Sheets".to_owned();
    group[1].material = Some(of("Steel", 7.85));
    group[2].material = Some(of("Brass", 8.5));

    let mut parts = vec![
        part(
            "Machine",
            vec![],
            vec![
                child(2, at([0.0, 0.0, 100.0]), "low plate"),
                child(1, frame([200.0, 0.0, 0.0], z, y), "turned"),
                child(1, frame([0.0, 300.0, 0.0], x, y), "laid"),
            ],
        ),
        part(
            "Unit",
            vec![],
            vec![
                child(2, at([0.0, 0.0, 20.0]), "its plate"),
                child(3, frame([5.0, 6.0, 7.0], z, y), "its group"),
            ],
        ),
        part("Plate", vec![plate], vec![]),
        part("Group", group, vec![]),
    ];
    (parts[2].part_number, parts[2].revision) = ("P-100".to_owned(), "B".to_owned());
    parts[2].description = "Base plate".to_owned();
    parts[2].attributes = vec![
        said("drawing", Value::Text("D-7".into()), "Papers"),
        said("pieces", Value::Integer(3), ""),
    ];
    parts[0].children[0].designator = "PL1".to_owned();
    parts[0].children[0].attributes = vec![said("checked", Value::Boolean(true), "")];
    parts[0].children[0].material = Some(of("Zinc", 7.14));
    parts[1].children[1].material = Some(of("Iron", 7.87));
    parts[3].pmi = pmi;
    parts
}

fn placed(tree: &scx_step::ProductTree, instance: usize) -> Affine {
    *tree.instances[instance].world.placed().unwrap()
}

/// What `text` holds, as the writer's input: every part, with what the crate's readers find on
/// its items.
pub(super) fn read_all(text: &str) -> (Vec<OwnPart>, Import) {
    let (ex, imp) = read_back(text);
    assert!(imp.unbuilt.is_empty(), "{:?}", imp.unbuilt);
    // Nothing to say, so no unit taken on trust: neither the geometry's nor a property's.
    let report = &imp.read.report;
    assert_eq!(
        (&report.warnings[..], &report.assumed[..]),
        (&[][..], &[][..])
    );
    let look = presentation(&ex);
    let colour = |item: u64| {
        let s = look.styles.get(&item)?;
        let name = s.name.clone().unwrap_or_default();
        Some(Colour::new(s.colour, s.opacity.unwrap_or(1.0), name).unwrap())
    };
    let materials = material::read(&ex);
    let of_places = material::occurrences(&ex);
    let pmi = on_bodies(&read_pmi(&ex), &imp.built);
    assert_eq!((pmi.skipped, pmi.partial), (vec![], vec![]));
    let parts = pmi.parts;
    let read = attributes::read(&ex, &Limits::default());
    let lost = |l: &&attributes::LeftOut| l.reason != Reason::Material;
    assert_eq!(read.left_out.iter().find(lost), None);
    let said_of = |on: &AttributeOn| -> Vec<OwnAttribute> {
        let of = read.attributes.iter().filter(|a| a.on == *on);
        of.map(own_attribute).collect()
    };

    let tree = &imp.read.products;
    let own = (0..tree.parts.len()).map(|k| {
        let p = &tree.parts[k];
        let instance = tree.instances.iter().position(|i| i.part == k).unwrap();
        // The part's bodies, as indices into the bodies built.
        let built: Vec<usize> = tree
            .bodies_of(instance)
            .map(|b| imp.built.iter().position(|x| x.entity == b.body).unwrap())
            .collect();
        let bodies = built.iter().map(|&i| {
            let b = &imp.built[i];
            let stated = materials.iter().find(|m| match &m.target {
                Target::Definition(d) => *d == p.definition,
                Target::Items { items, .. } => items.contains(&b.entity),
            });
            let layer = look.layers.iter().find(|l| l.items.contains(&b.entity));
            OwnBody {
                name: b.name.clone(),
                body: b.body.clone(),
                colour: colour(b.entity),
                faces: b
                    .faces
                    .iter()
                    .filter_map(|(id, f)| Some((*f, colour(*id)?)))
                    .collect(),
                layer: layer.map(|l| l.name.clone()).unwrap_or_default(),
                material: stated.map(|m| Material {
                    name: m.name.clone().unwrap(),
                    density: m.density.unwrap(),
                }),
                named: b
                    .faces
                    .iter()
                    .map(|(id, f)| (*f, get(&ex, *id).params()[0].as_str().unwrap().to_owned()))
                    .collect(),
                attributes: read
                    .attributes
                    .iter()
                    .filter_map(|a| {
                        let AttributeOn::Shape { items, .. } = &a.on else {
                            return None;
                        };
                        let on =
                            |(id, _): &&(u64, FaceId)| items.contains(&AttributeItem::Face(*id));
                        Some((b.faces.iter().find(on)?.1, own_attribute(a)))
                    })
                    .collect(),
            }
        });
        let own_pmi = parts
            .iter()
            .find(|q| rid(&get(&ex, q.shape).params()[2]) == p.definition);
        let pmi = own_pmi.map_or_else(Pmi::default, |q| {
            assert_eq!(q.left, []);
            let (own, _) = q.pmi.map(|o: &On| -> Result<Vec<On>, ()> {
                let body = built.iter().position(|i| *i == o.body).unwrap();
                Ok(vec![On {
                    body,
                    item: o.item.clone(),
                }])
            });
            own
        });
        let back = placed(tree, instance).inverse().unwrap();
        let children = tree
            .instances
            .iter()
            .enumerate()
            .filter(|(_, i)| i.parent == Some(instance))
            .map(|(n, i)| {
                let a = back * placed(tree, n);
                let o = a.translation_part();
                let f = frame([o.x, o.y, o.z], arr(a.z_axis()), arr(a.x_axis()));
                let by = i.by.as_ref().unwrap();
                let own = of_places.iter().find(|m| m.occurrence == by.entity);
                OwnChild {
                    part: i.part,
                    placement: f,
                    name: by.name.clone(),
                    designator: by.reference_designator.clone().unwrap_or_default(),
                    attributes: said_of(&AttributeOn::Occurrence(by.entity)),
                    material: own.map(|m| Material {
                        name: m.name.clone().unwrap(),
                        density: m.density.unwrap(),
                    }),
                }
            })
            .collect();
        OwnPart {
            name: p.name.clone(),
            part_number: p.part_number.clone(),
            revision: p.revision.clone(),
            description: p.product_description.clone(),
            bodies: bodies.collect(),
            children,
            pmi,
            attributes: said_of(&AttributeOn::Part(p.definition)),
        }
    });
    (own.collect(), imp)
}

fn own_attribute(a: &attributes::Attribute) -> OwnAttribute {
    let group = a.group.as_deref().unwrap_or_default();
    OwnAttribute(a.name.to_string(), a.value.clone(), group.to_owned())
}

/// An identifier on everything of `parts` that takes one: each part and its version, each use of
/// a part, each body, each of its faces and edges, and each PMI record; and one split.
fn identified(parts: &[OwnPart]) -> Ids {
    let mut on = Vec::new();
    for (part, p) in parts.iter().enumerate() {
        on.extend([Stands::Product { part }, Stands::Version { part }]);
        on.extend((0..p.children.len()).map(|child| Stands::Occurrence { part, child }));
        for (body, b) in p.bodies.iter().enumerate() {
            on.push(Stands::Body { part, body });
            let faces = b.body.faces().map(|f| Item::Face(f.id()));
            let edges = b.body.edges().map(|e| Item::Edge(e.id()));
            on.extend(faces.chain(edges).map(|item| Stands::Item {
                part,
                on: On { body, item },
            }));
        }
        let records = (0..p.pmi.datums.len())
            .map(Record::Datum)
            .chain((0..p.pmi.dimensions.len()).map(Record::Dimension))
            .chain((0..p.pmi.tolerances.len()).map(Record::Tolerance))
            .chain((0..p.pmi.targets.len()).map(Record::Target));
        on.extend(records.map(|record| Stands::Record { part, record }));
    }
    let uuid = |k: usize| format!("{k:08x}-1111-4222-8333-444444444444");
    Ids {
        identifiers: on
            .into_iter()
            .enumerate()
            .map(|(k, t)| Identifier {
                uuid: uuid(k),
                version: if k % 2 == 0 { Version::V4 } else { Version::V5 },
                on: vec![t],
            })
            .collect(),
        relationships: vec![Relationship {
            uuid: uuid(1_000_000),
            uuid_1: uuid(1_000_001),
            uuid_2: uuid(3),
            role: Role::Split,
        }],
    }
}

/// The identifiers of the file `ex`, on the parts [`read_all`] gives of it.
fn read_ids(ex: &Exchange, imp: &Import) -> Ids {
    let got = ids::read(ex);
    assert_eq!(got.notes, []);
    let on_bodies = ids::on_bodies(&got.identifiers, &imp.built);
    let tree = &imp.read.products;
    let part_of = |d: u64| tree.parts.iter().position(|p| p.definition == d).unwrap();
    // What a file's entity is of the parts: a body or a use, by the first use of its part.
    let (mut bodies, mut built) = (BTreeMap::new(), BTreeMap::new());
    let mut uses = BTreeMap::new();
    for part in 0..tree.parts.len() {
        let first = tree.instances.iter().position(|i| i.part == part).unwrap();
        for (body, b) in tree.bodies_of(first).enumerate() {
            bodies.insert(b.body, (part, body));
            let at = imp.built.iter().position(|x| x.entity == b.body).unwrap();
            built.insert(at, (part, body));
        }
        let below = tree.instances.iter().filter(|i| i.parent == Some(first));
        for (child, i) in below.enumerate() {
            uses.insert(i.by.as_ref().unwrap().entity, (part, child));
        }
    }
    let mut records = BTreeMap::new();
    for q in read_pmi(ex).parts {
        let part = part_of(rid(&get(ex, q.shape).params()[2]));
        let of = q.ids.records().into_iter();
        records.extend(of.map(|(e, record)| (e, Stands::Record { part, record })));
    }
    let on = |t: &FileTarget| match *t {
        FileTarget::Product(shape) => Stands::Product {
            part: part_of(rid(&get(ex, shape).params()[2])),
        },
        FileTarget::Version(d) => Stands::Version { part: part_of(d) },
        FileTarget::Occurrence(e) => {
            let (part, child) = uses[&e];
            Stands::Occurrence { part, child }
        }
        FileTarget::Geometry { item, aspect: None } => {
            let (part, body) = bodies[&item];
            Stands::Body { part, body }
        }
        FileTarget::Face(_) | FileTarget::Edge(_) => {
            let [on] = on_bodies.target(t) else {
                panic!("{t:?}")
            };
            let (part, body) = built[&on.body];
            Stands::Item {
                part,
                on: On {
                    body,
                    item: on.item.clone(),
                },
            }
        }
        FileTarget::Pmi(e) => records[&e].clone(),
        _ => panic!("{t:?}"),
    };
    Ids {
        identifiers: got
            .identifiers
            .iter()
            .map(|i| Identifier {
                uuid: i.uuid.clone(),
                version: i.version,
                on: i.on.iter().map(on).collect(),
            })
            .collect(),
        relationships: got.relationships.into_iter().map(|r| r.1).collect(),
    }
}

/// `v` with no negative zero, which would be another text.
fn arr(v: Vec3) -> V {
    [v.x + 0.0, v.y + 0.0, v.z + 0.0]
}

/// The machine's file says all of it: read back and written again it is the same records, and its
/// bodies stand where the placements put them, by hand.
#[test]
fn an_assembly_with_every_record_reads_back_and_writes_the_same_records() {
    let text = write_all(&machine());
    let (parts, imp) = read_all(&text);
    let again = write_all(&parts);
    let ex = |text: &str| parse(text).unwrap().exchange;
    assert_eq!(differences(&ex(&text), &ex(&again)), Vec::<String>::new());
    // With every line at unit speed the bytes are the same too.
    assert_eq!(write_all(&read_all(&again).0), again);

    // The plate three times and the group's three bodies twice.
    let tree = &imp.read.products;
    assert_eq!((imp.built.len(), tree.placed.len()), (4, 9));
    // The plate's corner (60, 30, 5): lifted by 100; in the unit it is (60, 30, 25), which the
    // quarter turn about z takes to (200 - 30, 60, 25), and laying the unit over (its z along x,
    // its x along y, so its y along z) to (25, 300 + 60, 30).
    let plate = imp.built.iter().find(|b| b.name == "Plate body").unwrap();
    let mut corners: Vec<V> = tree
        .placements_of(plate.entity)
        .map(|p| {
            let c = p
                .world
                .placed()
                .unwrap()
                .apply(Point3::new(60.0, 30.0, 5.0));
            [c.x, c.y, c.z]
        })
        .collect();
    corners.sort_by(|a, b| a[0].total_cmp(&b[0]));
    let by_hand = [
        [25.0, 360.0, 30.0],
        [60.0, 30.0, 105.0],
        [170.0, 60.0, 25.0],
    ];
    for (c, h) in corners.iter().zip(by_hand) {
        assert!((0..3).all(|i| (c[i] - h[i]).abs() < 1e-9), "{c:?} {h:?}");
    }
    assert_eq!(corners.len(), 3);
}

/// The machine again, with an identifier on everything that takes one: they come back on the same
/// things, and written again from what was read they stand on the same records.
#[test]
fn an_assembly_with_an_identifier_on_everything_writes_the_same_records_again() {
    let parts = machine();
    let given = identified(&parts);
    let text = write_with(&parts, given.clone());
    let ex = |text: &str| parse(text).unwrap().exchange;
    let first = ex(&text);
    let (back, imp) = read_all(&text);
    let found = read_ids(&first, &imp);

    let of = |ids: &Ids| -> Vec<(String, Version)> {
        let all = ids.identifiers.iter();
        all.map(|i| (i.uuid.clone(), i.version)).collect()
    };
    assert_eq!(of(&found), of(&given));
    assert_eq!(found.relationships, given.relationships);
    // The faces and edges of a body read back have ids of their own; the second file compares
    // those by what they are.
    for (f, g) in found.identifiers.iter().zip(&given.identifiers) {
        match (&f.on[0], &g.on[0]) {
            (Stands::Item { part: p, on: a }, Stands::Item { part: q, on: b }) => {
                assert_eq!((p, a.body), (q, b.body));
            }
            (a, b) => assert_eq!(a, b),
        }
    }
    let again = ex(&write_with(&back, found));
    assert_eq!(differences(&first, &again), Vec::<String>::new());
}
