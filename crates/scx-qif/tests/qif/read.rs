// Written for solidcorex. Apache-2.0.
//! A part read back: bodies to their closed-form volumes, identifiers and requirements to what
//! was written, and what cannot be read by name.

use std::collections::BTreeMap;
use std::f64::consts::{FRAC_PI_2, PI};

use scx_brep::{Brep, Document, Entity, compound};
use scx_mass::{RelAccuracy, volume};
use scx_num::error::ErrorKind;
use scx_p21::units::Units;
use scx_qif::read::{Model, NotRead, ReadError, ReadOptions, Unread, model};
use scx_qif::{
    Body, EntityId, Header, Identified, LengthUnit, Mark, Part, Requirements, Uuid, write,
};
use scx_step::pmi::{
    Compartment, Datum, DatumRef, Dimension, Item, Limits, Location, Material, Measured, On, Pmi,
    Qualifier, Record, Size, Standard, Target, TargetKind, TargetShape, Tolerance, ToleranceKind,
    Zone,
};
use scx_step::{Built, Note, SolidOrSheet};
use scx_surface::Surface;

use crate::bodies::{self, V, all, block, edge_at, frame, run};
use crate::model::{certified, document, kept, uuid};
use crate::scale::extent;
use crate::tree::Node;

pub fn read(text: &str) -> Model {
    run(|cx| model(text.as_bytes(), &ReadOptions::default(), cx)).unwrap()
}

pub fn text_of(part: &Part<'_>) -> (String, Vec<EntityId>) {
    let w = run(|cx| write(&document(), &Header::default(), part, cx)).unwrap();
    assert!(w.left_out().is_empty());
    let entities = w.entities.clone();
    (certified(w), entities)
}

pub fn plain(name: &str, body: &Brep) -> String {
    text_of(&Part::new(name, vec![Body::new(name, body)])).0
}

pub fn vol(b: &Brep) -> f64 {
    let accuracy = RelAccuracy::new(1e-9).unwrap();
    run(|cx| volume(b, accuracy, cx.scratch, &mut cx.budget(), cx.stop))
        .unwrap()
        .value
}

/// Whether two documents have the same elements with the same text, numbers to 1e-12 of the
/// models' size (about 10 mm).
fn same_but_rounding(name: &str, a: &str, b: &str) {
    let split = |t: &str| -> Vec<String> {
        t.split(|c: char| c.is_whitespace() || matches!(c, '<' | '>' | '"'))
            .map(str::to_owned)
            .collect()
    };
    let (a, b) = (split(a), split(b));
    assert_eq!(a.len(), b.len(), "{name}");
    for (x, y) in a.iter().zip(&b) {
        if x != y {
            let (p, q): (f64, f64) = (x.parse().unwrap(), y.parse().unwrap());
            assert!((p - q).abs() < 1e-11, "{name}: {x} {y}");
        }
    }
}

/// The build took the document as it is: no finding, and nothing healed, such as a face whose
/// side contradicts its loops.
fn as_written(name: &str, built: &Built) {
    assert!(built.findings.list.is_empty(), "{name}");
    assert_eq!(built.notes, [], "{name}");
}

/// The volume of each solid of [`all`], from its measures.
pub fn truth(name: &str) -> f64 {
    match name {
        "block" => 6000.0,
        "cylinder" => 20.0 * PI,
        "frustum" | "widening" => PI * 4.0 / 3.0 * (9.0 + 3.0 + 1.0),
        "cone" => 12.0 * PI,
        "ball" => 4.0 / 3.0 * PI * 2.5 * 2.5 * 2.5,
        "torus" => 2.0 * PI * PI * 5.0 * 1.5 * 1.5,
        // The hole's cylinder and the corner outside the round are missing.
        "plate" => 12000.0 - 160.0 * PI - 10.0 * (25.0 - 25.0 * PI / 4.0),
        // The plane z = 20 + y takes the wedge where y < 0 off the top: 2 r^3 / 3.
        "mitred" => 180.0 * PI - 18.0,
        "hollow" => 1000.0 - 64.0,
        other => panic!("{other}"),
    }
}

/// Every body comes back as it was: a solid to its volume, a sheet as a sheet, whole and with no
/// finding, and written again it is the same model.
#[test]
fn bodies_come_back_to_their_volumes() {
    for (name, body, form) in all() {
        let text = plain(name, &body);
        let m = read(&text);
        assert_eq!(m.skipped, [], "{name}");
        assert_eq!(m.passed_over, [""; 0], "{name}");
        assert_eq!((m.name.as_str(), &m.document), (name, &document()));
        let [b] = m.bodies.as_slice() else {
            panic!("{name}: {} bodies", m.bodies.len())
        };
        assert_eq!(b.name, name);
        as_written(name, &b.built);
        assert_eq!(b.built.body.faces().count(), body.faces().count(), "{name}");
        if form == "SHEET" {
            assert_eq!(b.built.kind, SolidOrSheet::Sheet);
        } else {
            assert_eq!(b.built.kind, SolidOrSheet::Solid);
            let (v, t) = (vol(&b.built.body), truth(name));
            assert!((v - t).abs() <= 1e-7 * t, "{name}: {v} {t}");
        }
        // Reading and writing settle: what is read writes a document that reads the same.
        let again = plain(name, &b.built.body);
        let twice = read(&again);
        same_but_rounding(name, &plain(name, &twice.bodies[0].built.body), &again);
    }
}

/// The identifiers come back on the entities at the same places, and the numbers are the
/// document's.
#[test]
fn identifiers_come_back_on_their_entities() {
    let body = bodies::plate();
    let mut entities: Vec<Entity> = Vec::new();
    entities.extend(body.faces().map(|f| Entity::Face(f.id())));
    entities.extend(body.edges().map(|e| Entity::Edge(e.id())));
    entities.extend(body.vertices().map(|v| Entity::Vertex(v.id())));
    let solid = body.regions().find(|r| r.is_solid()).unwrap();
    entities.push(Entity::Region(solid.id()));
    entities.push(Entity::Shell(solid.shells().next().unwrap().id()));
    let named: Vec<Identified> = entities
        .iter()
        .enumerate()
        .map(|(k, e)| Identified {
            entity: *e,
            uuid: uuid(k),
        })
        .collect();
    let part = Part::new("Plate", vec![Body::new("Plate", &body).identified(&named)])
        .identified(uuid(999))
        .numbered("P-100", "B");
    let (text, numbers) = text_of(&part);
    let m = read(&text);
    assert_eq!(m.uuid, Some(uuid(999)));
    assert_eq!((m.number.as_str(), m.version.as_str()), ("P-100", "B"));
    let b = &m.bodies[0];
    assert_eq!(b.identifiers.len(), named.len());
    let place = |body: &Brep, e: Entity| -> (usize, V) {
        let middle = |ends: Vec<V>| {
            let n = ends.len() as f64;
            [0, 1, 2].map(|i| ends.iter().map(|p| p[i]).sum::<f64>() / n)
        };
        let at = |v: scx_brep::Vertex<'_>| {
            let p = v.point();
            [p.x, p.y, p.z]
        };
        match e {
            Entity::Region(_) => (0, [0.0; 3]),
            Entity::Shell(_) => (1, [0.0; 3]),
            Entity::Face(f) => {
                let f = body.face(f).unwrap();
                (2, middle(f.uses().map(|u| at(u.start())).collect()))
            }
            Entity::Edge(e) => {
                let e = body.edge(e).unwrap();
                (3, middle(vec![at(e.start()), at(e.end())]))
            }
            Entity::Vertex(v) => (4, at(body.vertex(v).unwrap())),
        }
    };
    for (k, e) in entities.iter().enumerate() {
        let i = b.identifiers.iter().find(|i| i.uuid == uuid(k)).unwrap();
        let (a, c) = (place(&body, *e), place(&b.built.body, i.entity));
        assert_eq!(a.0, c.0);
        let off = (0..3).map(|i| (a.1[i] - c.1[i]).abs()).fold(0.0, f64::max);
        assert!(off < 1e-9, "{e:?}: {a:?} {c:?}");
        let number = numbers.iter().find(|n| n.entity == *e).unwrap().id;
        let read = b.entities.iter().find(|n| n.entity == i.entity).unwrap().id;
        assert_eq!(number, read);
    }
}

fn on(item: Item) -> On {
    On { body: 0, item }
}

/// The records of the plate: every kind of dimension, tolerance and target QIF has.
pub fn requirements(body: &Brep) -> Requirements {
    let plane = |axis: usize, at: f64| {
        let f = body.faces().find(|f| {
            matches!(f.surface(), Surface::Plane(_))
                && f.uses().all(|u| {
                    let p = u.start().point();
                    ([p.x, p.y, p.z][axis] - at).abs() < 1e-9
                })
        });
        f.unwrap().id()
    };
    let cylinder = |r: f64| {
        body.faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(c) if c.radius().mm() == r))
            .unwrap()
            .id()
    };
    let (bottom, top) = (
        on(Item::Face(plane(2, 0.0))),
        on(Item::Face(plane(2, 10.0))),
    );
    let (left, front) = (on(Item::Face(plane(0, 0.0))), on(Item::Face(plane(1, 0.0))));
    let (hole, round) = (cylinder(4.0), on(Item::Face(cylinder(5.0))));
    let (axis, hole) = (on(Item::Centre(hole)), on(Item::Face(hole)));
    let foot = on(Item::Edge(edge_at(body, [40.0, 15.0, 0.0])));
    let rim = on(Item::Edge(edge_at(body, [24.0, 15.0, 10.0])));
    let dimension = |measured, value, limits, qualifier| Dimension {
        limits,
        qualifier,
        ..Dimension::new(measured, value)
    };
    let size = |size, items| Measured::Size { size, items };
    let within = |upper, lower| Some(Limits::Deviations { upper, lower });
    let datum = |letters: &str, items| Datum {
        letters: letters.to_owned(),
        items,
    };
    let to = |letters: &str, material: Option<Material>| DatumRef {
        modifiers: material.into_iter().map(Into::into).collect(),
        ..DatumRef::new(letters)
    };
    let abc = vec![
        to("A", None).into(),
        Compartment::new(vec![to("B", None), to("C", Some(Material::Least))]),
    ];
    let tolerance = |kind: ToleranceKind, on: &On| Tolerance {
        name: format!("{kind:?} 1"),
        datums: if kind.takes_no_datums() {
            Vec::new()
        } else {
            abc.clone()
        },
        ..Tolerance::new(kind, 0.1, vec![on.clone()])
    };
    let mut tolerances: Vec<Tolerance<On>> = [
        ToleranceKind::Straightness,
        ToleranceKind::Flatness,
        ToleranceKind::Roundness,
        ToleranceKind::Cylindricity,
        ToleranceKind::LineProfile,
        ToleranceKind::SurfaceProfile,
        ToleranceKind::Parallelism,
        ToleranceKind::Perpendicularity,
        ToleranceKind::Angularity,
        ToleranceKind::Coaxiality,
        ToleranceKind::Concentricity,
        ToleranceKind::Symmetry,
        ToleranceKind::CircularRunout,
        ToleranceKind::TotalRunout,
    ]
    .into_iter()
    .map(|k| {
        tolerance(
            k,
            if k == ToleranceKind::LineProfile {
                &rim
            } else {
                &hole
            },
        )
    })
    .collect();
    let mut position = tolerance(ToleranceKind::Position, &hole);
    position.zone = Zone::Diameter;
    position.modifiers = vec![Material::Maximum.into()];
    let mut second = position.clone();
    second.name = String::new();
    second.value_mm = 0.05;
    second.datums.truncate(1);
    let mut third = second.clone();
    third.value_mm = 0.02;
    third.modifiers.clear();
    third.datums.clear();
    second.lower = vec![third];
    position.lower = vec![second];
    tolerances.push(position);
    let at = frame([10.0, 20.0, 0.0], [0.0, 0.0, -1.0], [0.0, 1.0, 0.0]);
    let placed = |shape| TargetKind::Placed {
        shape,
        at,
        on: vec![bottom.clone()],
        movable: None,
    };
    let kinds = [
        placed(TargetShape::Line { length: 6.0 }),
        placed(TargetShape::Rectangle {
            length: 8.0,
            width: 2.0,
        }),
        TargetKind::Area(vec![bottom.clone()]),
        TargetKind::Curve(vec![foot.clone()]),
    ];
    let pmi = Pmi {
        standard: Some(Standard::Asme2009),
        datums: vec![
            datum("A", vec![bottom.clone()]),
            datum("B", vec![left.clone()]),
            datum("C", vec![front.clone()]),
        ],
        dimensions: vec![
            dimension(
                size(Size::Diameter, vec![hole.clone()]),
                8.0,
                within(0.05, -0.02),
                None,
            ),
            dimension(size(Size::Radius, vec![round.clone()]), 5.0, None, None),
            dimension(
                size(Size::Diameter, vec![hole.clone()]),
                8.0,
                Some(Limits::Fit {
                    deviation: "H".to_owned(),
                    grade: "7".to_owned(),
                }),
                None,
            ),
            dimension(
                Measured::Pattern {
                    size: Size::Radius,
                    features: vec![vec![round.clone()], vec![hole.clone()]],
                },
                5.0,
                None,
                None,
            ),
            dimension(
                size(Size::Thickness, vec![bottom.clone(), top.clone()]),
                10.0,
                None,
                None,
            ),
            dimension(
                size(Size::CurveLength, vec![foot.clone()]),
                30.0,
                None,
                None,
            ),
            dimension(
                Measured::Distance {
                    location: Location::Linear,
                    from: vec![left.clone()],
                    to: vec![axis.clone()],
                },
                20.0,
                None,
                Some(Qualifier::Theoretical),
            ),
            dimension(
                Measured::Angle {
                    from: vec![left.clone()],
                    to: vec![front.clone()],
                },
                FRAC_PI_2,
                within(0.01, -0.01),
                Some(Qualifier::Auxiliary),
            ),
        ],
        tolerances,
        targets: kinds
            .into_iter()
            .zip(1..)
            .map(|(kind, k)| Target {
                datum: "A".to_owned(),
                id: k.to_string(),
                kind,
            })
            .collect(),
        ..Pmi::default()
    };
    let mark = |record, designator: &str, k| Mark {
        record,
        designator: designator.to_owned(),
        uuid: Some(uuid(k)),
    };
    let marks = vec![
        mark(Record::Datum(1), "", 1),
        mark(Record::Target(2), "", 2),
        mark(Record::Dimension(0), "12.1", 3),
        mark(Record::Tolerance(14), "7", 4),
    ];
    Requirements { pmi, marks }
}

/// `pmi` with its items as the document's numbers, so that two bodies' records compare.
fn numbered(pmi: &Pmi<On>, entities: &[EntityId]) -> Pmi<(bool, u32)> {
    let numbers: BTreeMap<Entity, u32> = entities.iter().map(|e| (e.entity, e.id)).collect();
    let (out, left) = pmi.map(|on| {
        let (axis, e) = match on.item {
            Item::Face(f) => (false, Entity::Face(f)),
            Item::Centre(f) => (true, Entity::Face(f)),
            Item::Edge(e) => (false, Entity::Edge(e)),
            Item::Vertex(v) => (false, Entity::Vertex(v)),
            Item::CentreOf(_) | Item::Construction(_) | Item::Curves(_) | Item::Curve { .. } => {
                panic!("no element of a document is one")
            }
        };
        numbers.get(&e).map(|n| vec![(axis, *n)]).ok_or(e)
    });
    assert_eq!(left, []);
    let mut out = out;
    // The faces of one size are a set: its order says nothing.
    for d in &mut out.dimensions {
        if let Measured::Size { items, .. } = &mut d.measured {
            items.sort_unstable();
        }
    }
    out
}

/// Every record comes back as it was written, on the same faces and edges, with its designator
/// and identifier.
#[test]
fn requirements_come_back_as_they_were_written() {
    let body = bodies::plate();
    let r = requirements(&body);
    let part = Part::new("Plate", vec![Body::new("Plate", &body)]).requiring(r.clone());
    let w = run(|cx| write(&document(), &Header::default(), &part, cx)).unwrap();
    assert!(w.left_out().is_empty());
    let (entities, mut numbers) = (w.entities.clone(), w.requirements.clone());
    let text = kept("round_trip", certified(w));
    let m = read(&text);
    assert_eq!(m.skipped, []);
    let own = numbered(&r.pmi, &entities);
    let back = numbered(&m.requirements.pmi, &m.bodies[0].entities);
    assert_eq!(back.standard, own.standard);
    assert_eq!(back.datums, own.datums);
    assert_eq!(back.dimensions, own.dimensions);
    assert_eq!(back.tolerances, own.tolerances);
    assert_eq!(back.targets, own.targets);
    assert_eq!(m.requirements.marks, r.marks);
    let mut read = m.numbers.clone();
    read.sort_by_key(|n| n.1);
    numbers.sort_by_key(|n| n.1);
    assert_eq!(read, numbers);
}

/// A target that says no direction across its normal comes back at its place, along its normal.
#[test]
fn a_round_target_comes_back_at_its_place() {
    let body = bodies::plate();
    let mut r = requirements(&body);
    let TargetKind::Placed { at, on, .. } = r.pmi.targets[0].kind.clone() else {
        unreachable!()
    };
    r.marks.clear();
    let shapes = [
        TargetShape::Point,
        TargetShape::Circle { diameter: 3.0 },
        TargetShape::CircularCurve { diameter: 4.0 },
    ];
    for (t, shape) in r.pmi.targets.iter_mut().zip(shapes) {
        t.kind = TargetKind::Placed {
            shape,
            at,
            on: on.clone(),
            movable: Some([0.0, 0.0, 1.0]),
        };
    }
    let part = Part::new("Plate", vec![Body::new("Plate", &body)]).requiring(r);
    let m = read(&text_of(&part).0);
    for (t, truth) in m.requirements.pmi.targets.iter().zip(shapes) {
        let TargetKind::Placed {
            shape,
            at: a,
            movable,
            ..
        } = &t.kind
        else {
            panic!("{t:?}")
        };
        assert_eq!((*shape, *movable), (truth, Some([0.0, 0.0, 1.0])));
        assert!((a.origin() - at.origin()).length() < 1e-12);
        assert!(a.z().dot(*at.z()) > 1.0 - 1e-12);
    }
}

/// Lengths are in mm whatever the document's unit, and a document without one is read only
/// when the caller says what it means.
#[test]
fn a_model_in_inches_comes_in_millimetres() {
    let text = plain("block", &block([1.0, 2.0, 3.0], [10.0, 20.0, 30.0]));
    let inches = text
        .replace("<UnitName>mm</UnitName>", "<UnitName>inch</UnitName>")
        .replacen("0.001", "0.0254", 1);
    let v = vol(&read(&inches).bodies[0].built.body);
    let truth = 6000.0 * 25.4 * 25.4 * 25.4;
    assert!((v - truth).abs() < 1e-7 * truth, "{v}");
    let from = text.find("<FileUnits>").unwrap();
    let to = text.find("<Product>").unwrap();
    let bare = format!("{}{}", &text[..from], &text[to..]);
    let m = read(&bare);
    assert!(m.bodies.is_empty());
    assert_eq!(m.skipped[0].why, Unread::Unit);
    let mut opts = ReadOptions::default();
    opts.assume_units = Some(Units::default());
    let m = run(|cx| model(bare.as_bytes(), &opts, cx)).unwrap();
    assert!((vol(&m.bodies[0].built.body) - 6000.0).abs() < 1e-3);
}

/// The plate written in inches comes back in the same mm: its volume, its sizes and every value,
/// deviation and tolerance.
#[test]
fn a_part_written_in_inches_comes_back_in_the_same_millimetres() {
    let body = bodies::plate();
    let r = requirements(&body);
    let part = Part::new("Plate", vec![Body::new("Plate", &body)]).requiring(r.clone());
    let header = Header::default().in_unit(LengthUnit::Inch);
    let w = run(|cx| write(&document(), &header, &part, cx)).unwrap();
    let text = kept("inch_plate_all", certified(w));
    assert!(text.contains("<UnitName>inch</UnitName>"));
    let (inch, mm) = (read(&text), read(&text_of(&part).0));
    assert_eq!(inch.skipped, []);
    let b = &inch.bodies[0].built;
    as_written("plate", b);
    let (v, t) = (vol(&b.body), truth("plate"));
    assert!((v - t).abs() <= 1e-7 * t, "{v} {t}");
    let near = |a: f64, b: f64| assert!((a - b).abs() <= 1e-15 * (1.0 + b.abs()), "{a} {b}");
    let (p, q) = (&inch.requirements.pmi, &r.pmi);
    assert_eq!(p.dimensions.len(), q.dimensions.len());
    for (a, b) in p.dimensions.iter().zip(&q.dimensions) {
        near(a.value.unwrap(), b.value.unwrap());
        match (&a.limits, &b.limits) {
            (
                Some(Limits::Deviations { upper, lower }),
                Some(Limits::Deviations { upper: u, lower: l }),
            ) => {
                // Written no tighter than given, by a few units of the last digit; the reader's
                // roundings are within 4 / 2^53.
                let (out, tiny) = (1e-14, f64::EPSILON);
                assert!((-tiny..=out).contains(&(upper - u)), "{upper} {u}");
                assert!((-tiny..=out).contains(&(l - lower)), "{lower} {l}");
            }
            (a, b) => assert_eq!(a, b),
        }
    }
    assert_eq!(p.tolerances.len(), q.tolerances.len());
    for (a, b) in p.tolerances.iter().zip(&q.tolerances) {
        near(a.value_mm, b.value_mm);
    }
    // Written in mm again, it is the document it would have been.
    let again = |m: &Model| {
        let b = &m.bodies[0];
        let part = Part::new("Plate", vec![Body::new("Plate", &b.built.body)]);
        text_of(&part.requiring(m.requirements.clone())).0
    };
    same_but_rounding("plate", &again(&inch), &again(&mm));
}

/// The other ways the schema has to state the same solids: a sphere without loops, and a shell
/// turned as a whole.
#[test]
fn other_ways_to_state_a_solid_are_the_same_solid() {
    let ball = plain("ball", &bodies::ball(&bodies::tilted(), 2.5));
    let from = ball.find("<LoopIds n=\"1\">").unwrap();
    let to = from + ball[from..].find("</LoopIds>").unwrap() + "</LoopIds>".len();
    let bare = format!("{}{}", &ball[..from], &ball[to..]);
    let v = vol(&read(&bare).bodies[0].built.body);
    assert!((v - truth("ball")).abs() < 1e-7 * v, "{v}");

    let pin = plain("cylinder", &bodies::cylinder(&bodies::tilted(), 2.0, 5.0));
    let shell = pin.find("<Shell ").unwrap();
    let turned = |text: &str| {
        text.replace("turned=\"false\"", "turned=\"x\"")
            .replace("turned=\"true\"", "turned=\"false\"")
            .replace("turned=\"x\"", "turned=\"true\"")
    };
    // Every face turned and the shell too: twice is not at all. The edges' uses stay.
    let faces = pin.find("<FaceSet").unwrap();
    let all = format!(
        "{}{}{}",
        &pin[..faces],
        turned(&pin[faces..shell]),
        pin[shell..].replacen("<Shell ", "<Shell turned=\"true\" ", 1)
    );
    let m = read(&all);
    as_written("turned shell", &m.bodies[0].built);
    let v = vol(&m.bodies[0].built.body);
    assert!((v - truth("cylinder")).abs() < 1e-7 * v, "{v}");
}

/// `turnedV` turns a surface's own normal over: the face then says the other side, and its loop
/// runs the other way round.
#[test]
fn a_surface_turned_by_its_parameters_is_the_same_solid() {
    let pin = plain("cylinder", &bodies::cylinder(&bodies::tilted(), 2.0, 5.0));
    let root = Node::read(&pin);
    let wall = root.named("Cylinder23")[0].id();
    let faces = root.named("Face");
    let face = faces
        .iter()
        .find(|f| f.at("Surface").ids() == [wall])
        .unwrap();
    let mut text = pin.replacen("<Cylinder23Core>", "<Cylinder23Core turnedV=\"true\">", 1);
    // Without the rest the face contradicts its loop, which the build sees and heals.
    let half = read(&text);
    let healed = |n: &Note| matches!(n, Note::TurnedFace { .. });
    assert!(half.bodies[0].built.notes.iter().any(healed));
    let tag = format!("<Face id=\"{}\" turned=\"false\"", face.id());
    assert!(text.contains(&tag));
    text = text.replacen(&tag, &tag.replace("false", "true"), 1);
    for l in face.at("LoopIds").ids() {
        let from = text.find(&format!("<Loop id=\"{l}\"")).unwrap();
        let from = from + text[from..].find("<CoEdge>").unwrap();
        let to = from + text[from..].find("</CoEdges>").unwrap();
        let mut uses: Vec<String> = text[from..to]
            .split_inclusive("</CoEdge>")
            .filter(|u| u.contains("<CoEdge>"))
            .map(|u| {
                if u.contains("turned=\"true\"") {
                    u.replace("turned=\"true\"", "turned=\"false\"")
                } else {
                    u.replace("turned=\"false\"", "turned=\"true\"")
                }
            })
            .collect();
        uses.reverse();
        text.replace_range(from..to, &uses.concat());
    }
    let m = read(&text);
    assert_eq!(m.skipped, []);
    as_written("turnedV", &m.bodies[0].built);
    let v = vol(&m.bodies[0].built.body);
    assert!((v - truth("cylinder")).abs() < 1e-7 * v, "{v}");
}

/// A square sheet with a separate point and vertex for each end of each edge, as on
/// the reference planes of the NIST files in #1436. Edge 40 can run against its use.
pub fn separate_ends(turned: bool) -> String {
    let places = ["0 0 0", "10 0 0", "10 10 0", "0 10 0"];
    let mut points = String::new();
    let mut vertices = String::new();
    let mut curves = String::new();
    let mut edges = String::new();
    let mut uses = String::new();
    for i in 0..4 {
        let back = i == 0 && turned;
        let (a, b) = (2 * i, 2 * i + 1);
        let (p, q) = (places[i], places[(i + 1) % 4]);
        for (k, xyz) in [(a, p), (b, q)] {
            points += &format!(r#"<Point id="1{k}"><XYZ>{xyz}</XYZ></Point>"#);
            vertices += &format!(
                r#"<Vertex id="2{k}"><Attributes n="1"><AttributeQPId name="PersistentId">
                <Value>{}</Value></AttributeQPId></Attributes><Point><Id>1{k}</Id></Point></Vertex>"#,
                uuid(k)
            );
        }
        let (a, b, p, q) = if back { (b, a, q, p) } else { (a, b, p, q) };
        curves += &format!(
            r#"<Segment13 id="3{i}"><Segment13Core domain="0 1"><StartPoint>{p}</StartPoint>
            <EndPoint>{q}</EndPoint></Segment13Core></Segment13>"#
        );
        edges += &format!(
            r#"<Edge id="4{i}"><Curve><Id>3{i}</Id></Curve><VertexBeg><Id>2{a}</Id></VertexBeg>
            <VertexEnd><Id>2{b}</Id></VertexEnd></Edge>"#
        );
        uses += &format!(
            r#"<CoEdge><EdgeOriented turned="{back}"><Id>4{i}</Id></EdgeOriented></CoEdge>"#
        );
    }
    format!(
        r#"<QIFDocument xmlns="{}" versionQIF="3.0.0" idMax="54"><QPId>{}</QPId>
        <FileUnits><PrimaryUnits><LinearUnit><SIUnitName>meter</SIUnitName><UnitName>mm</UnitName>
        <UnitConversion><Factor>0.001</Factor></UnitConversion></LinearUnit></PrimaryUnits></FileUnits>
        <Product><GeometrySet><PointSet n="8">{points}</PointSet><Curve13Set n="4">{curves}</Curve13Set>
        <SurfaceSet n="1"><Plane23 id="50"><Plane23Core domainU="0 10" domainV="0 10">
        <Origin>0 0 0</Origin><DirU>1 0 0</DirU><DirV>0 1 0</DirV></Plane23Core></Plane23></SurfaceSet>
        </GeometrySet><TopologySet><VertexSet n="8">{vertices}</VertexSet><EdgeSet n="4">{edges}</EdgeSet>
        <LoopSet n="1"><Loop id="51" form="OUTER"><CoEdges n="4">{uses}</CoEdges></Loop></LoopSet>
        <FaceSet n="1"><Face id="52"><Surface><Id>50</Id></Surface><LoopIds n="1"><Id>51</Id></LoopIds>
        </Face></FaceSet><BodySet n="1"><Body id="53" form="SHEET"><FaceIds n="1"><Id>52</Id></FaceIds>
        </Body></BodySet></TopologySet><PartSet n="1"><Part id="54"><BodyIds n="1"><Id>53</Id></BodyIds>
        </Part></PartSet><RootPart><Id>54</Id></RootPart></Product></QIFDocument>"#,
        scx_qif::NAMESPACE,
        document()
    )
}

#[test]
fn both_numbers_and_identifiers_at_each_corner_survive() {
    for turned in [false, true] {
        let mut text = separate_ends(turned);
        if turned {
            text = text
                .replace(">mm<", ">inch<")
                .replace(">0.001<", ">0.0254<");
            text = put(&text, r#"<Point id="12">"#, "<XYZ>10 ", "<XYZ>1.0E1 ");
            text = text.replace(
                "<Product>",
                "<Product><Header><ScaleCoefficient>2</ScaleCoefficient>\
                <ModelTolerance>0.00072</ModelTolerance></Header>",
            );
        }
        let m = read(&text);
        assert_eq!(m.skipped, []);
        assert_eq!(m.bodies.len(), 1);
        let b = &m.bodies[0];
        as_written("square", &b.built);
        // Ten inches, stored twice as large.
        let side = if turned { 127.0 } else { 10.0 };
        let [low, high] = extent(&b.built.body);
        assert_eq!(low, [0.0; 3]);
        assert!((high[0] - side).abs() < 1e-12 && (high[1] - side).abs() < 1e-12);
        assert_eq!(b.built.kind, SolidOrSheet::Sheet);
        assert_eq!(b.built.body.vertices().count(), 4);
        assert_eq!(b.built.body.edges().count(), 4);
        let vertex = |id| {
            let at = b.entities.iter().find(|e| e.id == id).unwrap().entity;
            assert!(matches!(at, Entity::Vertex(_)));
            assert!(
                b.identifiers
                    .iter()
                    .any(|e| e.entity == at && e.uuid == uuid((id - 20) as usize))
            );
            at
        };
        assert_eq!(b.identifiers.len(), 8);
        assert_eq!(m.loop_joins.len(), 4);
        for gap in &m.loop_joins {
            assert_eq!(gap.loop_id, 51);
            assert_eq!(gap.distance_mm, 0.0.into());
            if turned {
                assert!((gap.model_tolerance_mm.unwrap() - 0.009144).abs() < 1e-16);
            } else {
                assert_eq!(gap.model_tolerance_mm, None);
            }
        }
        for (a, b) in [(27, 20), (21, 22), (23, 24), (25, 26)] {
            assert_eq!(vertex(a), vertex(b));
        }
    }
}

/// Four triangles in one plane. Each spoke has its own vertex number at the centre.
/// Opposite faces first give two disjoint pairs, then the third face connects them.
fn four_triangles(order: [usize; 4], centre: [&str; 4]) -> String {
    let rim = ["10 0 0", "0 10 0", "-10 0 0", "0 -10 0"];
    let mut points = String::new();
    let mut vertices = String::new();
    let mut curves = String::new();
    let mut edges = String::new();
    let mut loops = String::new();
    let mut faces = String::new();
    for i in 0..4 {
        let j = (i + 1) % 4;
        let (p, q) = (rim[i], rim[j]);
        for (k, xyz) in [(i, centre[i]), (i + 4, p)] {
            points += &format!(r#"<Point id="1{k}"><XYZ>{xyz}</XYZ></Point>"#);
            vertices += &format!(r#"<Vertex id="2{k}"><Point><Id>1{k}</Id></Point></Vertex>"#);
        }
        for (k, a, b, from, to) in [(i, i, i + 4, "0 0 0", p), (i + 4, i + 4, j + 4, p, q)] {
            curves += &format!(
                r#"<Segment13 id="3{k}"><Segment13Core domain="0 1"><StartPoint>{from}</StartPoint>
                <EndPoint>{to}</EndPoint></Segment13Core></Segment13>"#
            );
            edges += &format!(
                r#"<Edge id="4{k}"><Curve><Id>3{k}</Id></Curve><VertexBeg><Id>2{a}</Id></VertexBeg>
                <VertexEnd><Id>2{b}</Id></VertexEnd></Edge>"#
            );
        }
        loops += &format!(
            r#"<Loop id="6{i}" form="OUTER"><CoEdges n="3">
            <CoEdge><EdgeOriented><Id>4{i}</Id></EdgeOriented></CoEdge>
            <CoEdge><EdgeOriented><Id>4{}</Id></EdgeOriented></CoEdge>
            <CoEdge><EdgeOriented turned="true"><Id>4{j}</Id></EdgeOriented></CoEdge>
            </CoEdges></Loop>"#,
            i + 4
        );
        faces += &format!(
            r#"<Face id="7{i}"><Surface><Id>50</Id></Surface>
            <LoopIds n="1"><Id>6{i}</Id></LoopIds></Face>"#
        );
    }
    let ids = order.map(|i| format!("<Id>7{i}</Id>")).concat();
    format!(
        r#"<QIFDocument xmlns="{}" versionQIF="3.0.0" idMax="81"><QPId>{}</QPId>
        <FileUnits><PrimaryUnits><LinearUnit><SIUnitName>meter</SIUnitName><UnitName>mm</UnitName>
        <UnitConversion><Factor>0.001</Factor></UnitConversion></LinearUnit></PrimaryUnits></FileUnits>
        <Product><Header><ModelTolerance>0.0000015</ModelTolerance></Header>
        <GeometrySet><PointSet n="8">{points}</PointSet><Curve13Set n="8">{curves}</Curve13Set>
        <SurfaceSet n="1"><Plane23 id="50"><Plane23Core domainU="-10 10" domainV="-10 10">
        <Origin>0 0 0</Origin><DirU>1 0 0</DirU><DirV>0 1 0</DirV></Plane23Core></Plane23></SurfaceSet>
        </GeometrySet><TopologySet><VertexSet n="8">{vertices}</VertexSet><EdgeSet n="8">{edges}</EdgeSet>
        <LoopSet n="4">{loops}</LoopSet><FaceSet n="4">{faces}</FaceSet>
        <BodySet n="1"><Body id="80" form="SHEET"><FaceIds n="4">{ids}</FaceIds></Body></BodySet>
        </TopologySet><PartSet n="1"><Part id="81"><BodyIds n="1"><Id>80</Id></BodyIds></Part></PartSet>
        <RootPart><Id>81</Id></RootPart></Product></QIFDocument>"#,
        scx_qif::NAMESPACE,
        document()
    )
}

#[test]
fn a_later_face_connects_two_groups_of_coincident_vertices() {
    let mut opts = ReadOptions::default();
    opts.build.close_gaps = false;
    for order in [[0, 1, 2, 3], [0, 2, 1, 3]] {
        let sheet = |centre| {
            let text = four_triangles(order, centre);
            run(|cx| model(text.as_bytes(), &opts, cx)).unwrap()
        };
        let m = sheet(["0 0 0"; 4]);
        assert_eq!(m.skipped, [], "{order:?}");
        assert_eq!(m.bodies.len(), 1);
        let b = &m.bodies[0];
        assert_eq!(b.built.kind, SolidOrSheet::Sheet);
        assert_eq!(b.built.body.faces().count(), 4);
        assert_eq!(b.built.body.vertices().count(), 5);
        let at = |id| b.entities.iter().find(|e| e.id == id).unwrap().entity;
        assert!(matches!(at(20), Entity::Vertex(_)));
        for id in 21..=23 {
            assert_eq!(at(id), at(20));
        }
        assert_eq!(m.loop_joins.len(), 4);
        for (gap, i) in m.loop_joins.iter().zip(order) {
            assert_eq!(gap.vertices, [20 + ((i + 1) % 4) as u32, 20 + i as u32]);
            assert_eq!(gap.distance_mm, 0.0.into());
        }

        // Every adjacent pair is 1e-6 mm apart, yet the opposite vertices 20 and 22
        // are 2e-6 mm apart. A chain of joins would exceed the file's 1.5e-6 mm.
        let open = sheet(["0 0 0", "0.000001 0 0", "0.000002 0 0", "0.000001 0 0"]);
        assert!(open.bodies.is_empty());
        assert!(open.loop_joins.is_empty());
        assert!(matches!(open.skipped[0].why, Unread::Unbuilt(_)));
    }
}

#[test]
fn the_second_vertex_at_a_join_still_counts_towards_accuracy() {
    let text = separate_ends(false);
    let stated = text.replace(r#"<Vertex id="20">"#, r#"<Vertex id="20" tolerance="0.1">"#);
    let m = read(&stated);
    assert_eq!(m.bodies.len(), 1);
    assert_eq!(m.skipped.len(), 1);
    assert_eq!(
        m.skipped[0].why,
        Unread::Accuracy {
            stated: 0.1,
            applied: 0.05
        }
    );
}

/// The first edge runs backwards. Put a gap at the last-to-first join. Its 3D curve
/// still meets the last edge exactly. The coordinate tolerance is in the product header.
fn at_closure(gap: &str, tolerance: &str) -> String {
    let header = format!(
        "<Product><Header><ScaleCoefficient>2</ScaleCoefficient>\
        <ModelTolerance>{tolerance}</ModelTolerance></Header>"
    );
    let text = separate_ends(true).replace("<Product>", &header);
    put(
        &text,
        r#"<Point id="10">"#,
        "<XYZ>0 ",
        &format!("<XYZ>{gap} "),
    )
}

#[test]
fn the_file_must_cover_the_gap_strictly_and_the_reader_reports_its_size() {
    // All three gaps are below the default build tolerance. Only the first is below
    // the distance at which the file says two coordinates are distinct.
    let m = read(&at_closure("0.000001", "0.000002"));
    assert_eq!(m.skipped, []);
    assert_eq!(m.bodies.len(), 1);
    assert_eq!(m.loop_joins.len(), 4);
    let joined = m.loop_joins[0];
    assert_eq!(joined.vertices, [27, 20]);
    assert!(joined.distance_mm.lo > 0.0);
    assert!(joined.distance_mm.lo <= 5e-7 && 5e-7 <= joined.distance_mm.hi);
    assert!(joined.distance_mm.hi < 1e-6);
    assert_eq!(joined.model_tolerance_mm, Some(1e-6));
    for gap in ["0.000002", "0.000003"] {
        let m = read(&at_closure(gap, "0.000002"));
        assert!(m.bodies.is_empty());
        assert!(m.loop_joins.is_empty());
        let Unread::FileLoopGap(why) = m.skipped[0].why else {
            panic!("{:?}", m.skipped)
        };
        assert_eq!(why.loop_id, 51);
        assert_eq!(why.vertices, [27, 20]);
        assert_eq!(why.model_tolerance_mm, Some(1e-6));
        let mm = gap.parse::<f64>().unwrap() / 2.0;
        assert!(why.distance_mm.lo <= mm && mm <= why.distance_mm.hi);
    }
}

#[test]
fn a_gap_or_a_wrong_direction_does_not_close_a_loop() {
    let text = separate_ends(true);
    let gap = put(&text, r#"<Point id="10">"#, "<XYZ>0 ", "<XYZ>0.000001 ");
    // These coordinates round to the same double as the preceding end.
    let rounded = put(
        &text,
        r#"<Point id="12">"#,
        "<XYZ>10 ",
        "<XYZ>10.0000000000000001 ",
    );
    // Reversing the use opens the loop by 10 mm. The pcurve writer sees it
    // before the structure check, but the file still tells us which ends differ.
    let wrong = put(&text, "<EdgeOriented", "true", "false");
    for (open, pair) in [(gap, [27, 20]), (rounded, [21, 22]), (wrong, [27, 21])] {
        let m = read(&open);
        assert!(m.bodies.is_empty());
        assert!(m.loop_joins.is_empty());
        assert_eq!(m.skipped.len(), 1);
        let Unread::FileLoopGap(why) = m.skipped[0].why else {
            panic!("{:?}", m.skipped)
        };
        assert_eq!(why.loop_id, 51);
        assert_eq!(why.vertices, pair);
        if pair == [27, 21] {
            assert!(why.distance_mm.lo <= 10.0 && 10.0 <= why.distance_mm.hi);
        }
        assert_eq!(why.model_tolerance_mm, None);
    }
}

/// What a body or requirement refers to in vain is named, and the rest is read.
#[test]
fn what_cannot_be_read_is_named_and_the_rest_is_read() {
    let (a, b) = (block([0.0; 3], [1.0; 3]), block([5.0; 3], [2.0; 3]));
    let (text, entities) = text_of(&Part::new(
        "Two",
        vec![Body::new("a", &a), Body::new("b", &b)],
    ));
    let face = entities
        .iter()
        .find(|e| e.body == 0 && matches!(e.entity, Entity::Face(_)))
        .unwrap()
        .id;
    let other = entities
        .iter()
        .find(|e| e.body == 1 && matches!(e.entity, Entity::Face(_)))
        .unwrap()
        .id;
    // The second body's shell names a face of the first.
    let shell = text.rfind("<Shell ").unwrap();
    let (one, two) = text.split_at(shell);
    let stolen = two.replacen(&format!("<Id>{other}</Id>"), &format!("<Id>{face}</Id>"), 1);
    let m = read(&format!("{one}{stolen}"));
    assert_eq!(m.bodies.len(), 1);
    assert_eq!(m.skipped.len(), 1);
    assert_eq!(m.skipped[0].element, "Body");
    assert_eq!(m.skipped[0].why, Unread::Shared(face));

    let change = |from: &str, to: &str| {
        assert!(text.contains(from), "{from}");
        let m = read(&text.replacen(from, to, 1));
        assert_eq!((m.bodies.len(), m.skipped.len()), (1, 1), "{from}");
        m.skipped[0].why.clone()
    };
    assert_eq!(
        change("<Surface>\n", "<Surface><Id>4000000</Id>\n"),
        Unread::Repeated("Id")
    );
    let from = text.find("<Surface>").unwrap();
    let to = from + text[from..].find("</Surface>").unwrap();
    let nowhere = format!("{}<Surface><Id>4000000</Id>{}", &text[..from], &text[to..]);
    let m = read(&nowhere);
    assert_eq!((m.bodies.len(), m.skipped.len()), (1, 1));
    assert_eq!(m.skipped[0].why, Unread::Reference(4_000_000));
    assert_eq!(change("<StartPoint>", "<StartPoint>1 "), Unread::Number);
    assert_eq!(change("<StartPoint>", "<StartPoint>INF "), Unread::Number);
    assert_eq!(change("<DirU>1 0 0", "<DirU>0 0 0"), Unread::Degenerate);
    let binary = plain("patch", &bodies::patch());
    let binary = binary
        .replacen("<CPs ", "<CPsBinary ", 1)
        .replacen("</CPs>", "</CPsBinary>", 1);
    let m = read(&binary);
    assert!(m.bodies.is_empty());
    // The curves of the sheet's edges come first, or its net.
    assert_eq!(m.skipped[0].why, Unread::Binary);
}

/// A spline whose numbers do not fit together is refused before anything is made of them.
#[test]
fn a_spline_that_does_not_fit_together_is_refused() {
    let text = plain("patch", &bodies::patch());
    for (from, to) in [
        ("<OrderV>2", "<OrderV>4000000000"),
        ("<OrderV>2", "<OrderV>1"),
        ("<OrderU>3", "<OrderU>2"),
        (">0 0 1 1</KnotsV>", ">0 1 0 1</KnotsV>"),
        (">0 0 1 1</KnotsV>", ">0 0 1</KnotsV>"),
        (">1 2 1 1 2 1</Weights>", ">1 2 1 1 -2 1</Weights>"),
        (">1 2 1 1 2 1</Weights>", ">1 2 1 1 2</Weights>"),
    ] {
        assert!(text.contains(from), "{from}");
        let m = read(&text.replacen(from, to, 1));
        assert_eq!(m.skipped[0].why, Unread::Spline, "{to}");
    }
}

/// No damage makes the reader panic, and a document cut off is refused.
#[test]
fn damaged_models_are_refused_or_read_and_never_panic() {
    let body = bodies::plate();
    let part = Part::new("Plate", vec![Body::new("Plate", &body)]).requiring(requirements(&body));
    let text = text_of(&part).0;
    let bytes = text.as_bytes();
    let read = |b: &[u8]| run(|cx| model(b, &ReadOptions::default(), cx));
    for n in (0..text.trim_end().len()).step_by(997) {
        assert!(read(&bytes[..n]).is_err(), "{n}");
    }
    let mut rng = scx_base::hash::Rng::new(0x5149_4601);
    let mut readable = 0;
    for _ in 0..300 {
        let mut b = bytes.to_vec();
        for _ in 0..1 + rng.next_u64() % 4 {
            let at = (rng.next_u64() % b.len() as u64) as usize;
            if let Some(k) = (at..b.len()).find(|k| b[*k].is_ascii_digit()) {
                b[k] = b"0123456789"[(rng.next_u64() % 10) as usize];
            }
        }
        readable += usize::from(read(&b).is_ok());
    }
    assert!(readable > 100, "{readable}");
}

/// Groups that hold each other end, and a feature that names nothing is no feature.
#[test]
fn groups_in_a_circle_end() {
    let body = bodies::plate();
    let mut r = requirements(&body);
    r.marks.clear();
    r.pmi.dimensions.retain(|d| {
        matches!(
            d.measured,
            Measured::Size {
                size: Size::Thickness,
                ..
            }
        )
    });
    r.pmi.tolerances.clear();
    r.pmi.targets.clear();
    r.pmi.datums.clear();
    let part = Part::new("Plate", vec![Body::new("Plate", &body)]).requiring(r);
    let text = text_of(&part).0;
    let from = text.find("<GroupFeatureNominal id=\"").unwrap();
    let id: String = text[from..]
        .chars()
        .skip_while(|c| !c.is_ascii_digit())
        .take_while(char::is_ascii_digit)
        .collect();
    let list = from + text[from..].find("<FeatureNominalIds n=\"2\">").unwrap();
    let mut own = text.clone();
    own.insert_str(
        list + "<FeatureNominalIds n=\"2\">".len(),
        &format!("<Id>{id}</Id>"),
    );
    let m = read(&own);
    assert_eq!(m.skipped, []);
    assert_eq!(m.requirements.pmi.dimensions.len(), 1);
}

#[test]
fn what_is_no_model_is_refused_by_name() {
    let e = run(|cx| model(b"<a/>", &ReadOptions::default(), cx)).unwrap_err();
    assert_eq!(e, ReadError::NotQif);
    assert_eq!(e.kind(), ErrorKind::Refused);
    // A plan alone has no part.
    let text = format!(
        "<QIFDocument xmlns=\"http://qifstandards.org/xsd/qif3\" versionQIF=\"3.0.0\" idMax=\"1\">\
         <QPId>{}</QPId><Rules/></QIFDocument>",
        document()
    );
    let m = read(&text);
    assert!(m.bodies.is_empty() && m.uuid.is_none());
    assert_eq!(m.passed_over, ["Rules"]);
    assert_eq!(Uuid::new(document().as_str()).unwrap(), m.document);
}

/// A cone stated from its wide end, which this crate never writes, is the same cone.
#[test]
fn a_cone_that_narrows_along_its_axis_is_the_same_cone() {
    let text = plain("frustum", &bodies::cone(&bodies::tilted(), [3.0, 1.0], 4.0));
    let root = Node::read(&text);
    let c = root.named("Cone23Core")[0];
    let number = |n: &str| c.at(n).number();
    let (o, z) = (
        c.at("Axis/AxisPoint").point(),
        c.at("Axis/Direction").point(),
    );
    let far = [0, 1, 2].map(|i| o[i] + number("Length") * z[i]);
    let list = |v: V| format!("{} {} {}", v[0], v[1], v[2]);
    let mut turned = text.clone();
    for (name, own, new) in [
        ("AxisPoint", &c.at("Axis/AxisPoint").text, list(far)),
        (
            "Direction",
            &c.at("Axis/Direction").text,
            list(z.map(|x| -x)),
        ),
        (
            "DiameterBottom",
            &c.at("DiameterBottom").text,
            c.at("DiameterTop").text.clone(),
        ),
        (
            "DiameterTop",
            &c.at("DiameterTop").text,
            c.at("DiameterBottom").text.clone(),
        ),
    ] {
        let from = format!("<{name}>{own}</{name}>");
        assert!(turned.contains(&from), "{from}");
        turned = turned.replacen(&from, &format!("<{name}>{new}</{name}>"), 1);
    }
    let m = read(&turned);
    as_written("narrowing", &m.bodies[0].built);
    let v = vol(&m.bodies[0].built.body);
    assert!((v - truth("frustum")).abs() < 1e-7 * v, "{v}");
}

/// Limits come as deviations from the target, a unit of a value's own is followed, and what a
/// record has no place for is named beside it.
#[test]
fn other_ways_to_state_a_requirement_are_the_same_requirement() {
    let body = bodies::plate();
    let mut r = requirements(&body);
    r.marks.clear();
    r.pmi.dimensions.truncate(1);
    r.pmi
        .tolerances
        .retain(|t| t.kind == ToleranceKind::Position);
    r.pmi.targets.clear();
    let part = Part::new("Plate", vec![Body::new("Plate", &body)]).requiring(r);
    let text = text_of(&part).0;
    let change = |all: &[(&str, &str)]| {
        let mut t = text.clone();
        for (from, to) in all {
            assert!(t.contains(from), "{from}");
            t = t.replacen(from, to, 1);
        }
        read(&t)
    };
    let deviations = |m: &Model| match m.requirements.pmi.dimensions[0].limits {
        Some(Limits::Deviations { upper, lower }) => (upper, lower),
        ref other => panic!("{other:?}"),
    };
    let m = change(&[
        ("<MaxValue>0.05", "<MaxValue>8.05"),
        ("<MinValue>-0.02", "<MinValue>7.98"),
        ("<DefinedAsLimit>false", "<DefinedAsLimit>true"),
    ]);
    let (upper, lower) = deviations(&m);
    assert!((upper - 0.05).abs() < 1e-12 && (lower + 0.02).abs() < 1e-12);

    let m = change(&[(
        "<MaterialCondition>MAXIMUM</MaterialCondition>",
        "<MaterialCondition>MAXIMUM</MaterialCondition>\
         <ProjectedToleranceZoneValue>5</ProjectedToleranceZoneValue>",
    )]);
    assert_eq!(m.requirements.pmi.tolerances.len(), 1);
    assert_eq!(m.skipped.len(), 1);
    assert_eq!(m.skipped[0].element, "ProjectedToleranceZoneValue");

    // What says something else than any record can is not read at all.
    for (from, to) in [
        (
            "<MaterialCondition>MAXIMUM",
            "<MaterialCondition>MAXIMUM_RPR",
        ),
        ("<ToleranceValue>0.1", "<ToleranceValue>-0.1"),
        (
            "<ToleranceValue>0.1",
            "<ToleranceValue linearUnit=\"inch\">0.1",
        ),
    ] {
        let m = change(&[(from, to)]);
        assert!(m.requirements.pmi.tolerances.is_empty(), "{to}");
        assert_eq!(m.requirements.pmi.dimensions.len(), 1);
        assert_eq!(m.skipped[0].element, "PositionCharacteristicNominal");
    }
}

/// A `Body` of a closed shell and an open one is a body for each piece the build makes of it: the
/// closed surface, and the sheet beside it. Each has its own identifiers.
#[test]
fn every_piece_of_a_body_is_read() {
    let skin = bodies::emptied(&block([20.0, 0.0, 0.0], [1.0, 2.0, 3.0]));
    let patch = bodies::patch();
    let both = compound(&[&skin, &patch], &Document::default()).unwrap().0;
    let named: Vec<Identified> = both
        .faces()
        .enumerate()
        .map(|(k, f)| Identified {
            entity: Entity::Face(f.id()),
            uuid: uuid(k),
        })
        .collect();
    let part = Part::new("Both", vec![Body::new("Both", &both).identified(&named)]);
    let (text, numbers) = text_of(&part);
    let root = Node::read(&text);
    assert_eq!(root.named("Body").len(), 1);
    let closed: Vec<_> = root
        .named("Shell")
        .iter()
        .map(|s| s.given("closed"))
        .collect();
    assert_eq!(closed.len(), 2);
    assert!(closed.contains(&Some("true")) && closed.contains(&Some("false")));

    let m = read(&text);
    assert_eq!(m.skipped, []);
    let mut faces: Vec<usize> = Vec::new();
    for (k, b) in m.bodies.iter().enumerate() {
        assert_eq!(
            (b.name.as_str(), b.id),
            ("Both", root.named("Body")[0].id())
        );
        assert_eq!(b.built.kind, SolidOrSheet::Sheet);
        assert!(b.entities.iter().all(|e| e.body == k));
        faces.push(b.built.body.faces().count());
        assert_eq!(b.identifiers.len(), b.built.body.faces().count());
    }
    faces.sort_unstable();
    assert_eq!(faces, [1, 6]);
    // Every face, by its number and its identifier.
    let mut found: Vec<(u32, Uuid)> = Vec::new();
    for b in &m.bodies {
        for i in &b.identifiers {
            let id = b.entities.iter().find(|e| e.entity == i.entity).unwrap().id;
            found.push((id, i.uuid.clone()));
        }
    }
    found.sort();
    let mut own: Vec<(u32, Uuid)> = named
        .iter()
        .map(|i| {
            let n = numbers.iter().find(|n| n.entity == i.entity).unwrap();
            (n.id, i.uuid.clone())
        })
        .collect();
    own.sort();
    assert_eq!(found, own);
}

/// The document of a body with a distance between two of its items, and what of `from` is `to`.
fn distance(body: &Brep, ends: &[Item; 2], value: f64, from: &str, to: &str) -> Model {
    let text = distance_text(body, ends, value);
    assert!(text.contains(from), "{from}");
    read(&text.replacen(from, to, 1))
}

fn distance_text(body: &Brep, ends: &[Item; 2], value: f64) -> String {
    let [from_item, to_item] = ends;
    let pmi = Pmi {
        dimensions: vec![Dimension::new(
            Measured::Distance {
                location: Location::Linear,
                from: vec![on(from_item.clone())],
                to: vec![on(to_item.clone())],
            },
            value,
        )],
        ..Pmi::default()
    };
    let r = Requirements {
        pmi,
        marks: Vec::new(),
    };
    text_of(&Part::new("Plate", vec![Body::new("Plate", body)]).requiring(r)).0
}

/// 3 mm along x between two corners that are 4 mm apart in y as well are no distance of 5 mm. A
/// record has no direction, so such a distance is named, whatever else would say it is one.
#[test]
fn a_distance_along_a_direction_is_not_read_as_a_straight_one() {
    let body = block([0.0; 3], [3.0, 4.0, 5.0]);
    let corner = |x: f64, y: f64| {
        let v = body.vertices().find(|v| {
            let p = v.point();
            [p.x, p.y, p.z] == [x, y, 0.0]
        });
        Item::Vertex(v.unwrap().id())
    };
    let ends = [corner(0.0, 0.0), corner(3.0, 4.0)];
    let mode = "<AnalysisMode>THREEDIMENSIONAL</AnalysisMode>";
    let along = |v: &str, mode: &str| {
        format!("<AnalysisVector>{v}</AnalysisVector><AnalysisMode>{mode}</AnalysisMode>")
    };
    let m = distance(&body, &ends, 5.0, mode, mode);
    assert_eq!(m.requirements.pmi.dimensions[0].value, Some(5.0));
    assert_eq!(m.skipped, []);
    for (value, to, why) in [
        (3.0, along("1 0 0", "ONEDIMENSIONAL"), "ONEDIMENSIONAL"),
        (5.0, along("0 0 1", "TWODIMENSIONAL"), "TWODIMENSIONAL"),
    ] {
        let m = distance(&body, &ends, value, mode, &to);
        assert!(m.requirements.pmi.dimensions.is_empty(), "{to}");
        let [s] = m.skipped.as_slice() else {
            panic!("{:?}", m.skipped)
        };
        assert_eq!(s.element, "DistanceBetweenCharacteristicNominal");
        assert_eq!(s.why, Unread::Kind(why.to_owned()));
    }
    // Along the normal of a plane it is the distance of the record, whichever way it points.
    let side = |x: f64| {
        let f = body
            .faces()
            .find(|f| f.uses().all(|u| u.start().point().x == x));
        Item::Face(f.unwrap().id())
    };
    let sides = [side(0.0), side(3.0)];
    let written = "<AnalysisMode>ONEDIMENSIONAL</AnalysisMode>";
    let m = distance(&body, &sides, 3.0, written, written);
    assert_eq!(
        (m.requirements.pmi.dimensions.len(), m.skipped.len()),
        (1, 0)
    );
    let text = distance_text(&body, &sides, 3.0);
    let from = text.find("<AnalysisVector>").unwrap();
    let to = from + text[from..].find("</AnalysisVector>").unwrap() + "</AnalysisVector>".len();
    let m = read(&text.replace(&text[from..to], "<AnalysisVector>0 1 0</AnalysisVector>"));
    assert_eq!(
        (m.requirements.pmi.dimensions.len(), m.skipped.len()),
        (0, 1)
    );
}

/// What a characteristic says of its kind that no record holds is named: another way to take an
/// angle, a zone that it holds in alone, the angle of an angularity.
#[test]
fn what_a_characteristic_says_beside_its_value_is_named() {
    let body = bodies::plate();
    let part = Part::new("Plate", vec![Body::new("Plate", &body)]).requiring(requirements(&body));
    let text = text_of(&part).0;
    let whole = read(&text);
    assert_eq!(whole.skipped, []);
    let count = |m: &Model| {
        let pmi = &m.requirements.pmi;
        pmi.dimensions.len() + pmi.tolerances.len()
    };
    let change = |kind: &str, at: &str, to: &str| {
        let from = text
            .find(&format!("<{kind}CharacteristicNominal "))
            .unwrap();
        let k = from + text[from..].find(at).unwrap();
        let m = read(&format!("{}{to}{}", &text[..k], &text[k + at.len()..]));
        let [s] = m.skipped.as_slice() else {
            panic!("{kind}: {:?}", m.skipped)
        };
        (count(&whole) - count(&m), s.element.clone(), s.why.clone())
    };
    let kind = |k: &str| Unread::Kind(k.to_owned());
    // Not read: it would be another requirement.
    assert_eq!(
        change(
            "AngleBetween",
            "<AnalysisMode>THREEDIMENSIONAL",
            "<AnalysisVector>0 0 1</AnalysisVector><AnalysisMode>TWODIMENSIONAL"
        ),
        (
            1,
            "AngleBetweenCharacteristicNominal".to_owned(),
            kind("TWODIMENSIONAL")
        )
    );
    let ids = "</FeatureNominalIds>";
    let zones = format!("{ids}<FeatureZoneIds n=\"1\"><Id>1</Id></FeatureZoneIds>");
    assert_eq!(
        change("Flatness", ids, &zones),
        (
            1,
            "FlatnessCharacteristicNominal".to_owned(),
            kind("FeatureZoneIds")
        )
    );
    // Read, and the rest named.
    let end = "</AngularityCharacteristicNominal>";
    let angle = format!("<Angle>0.5</Angle>{end}");
    assert_eq!(
        change("Angularity", end, &angle),
        (0, "Angle".to_owned(), kind("Angle"))
    );
}

/// Of a document of two parts only the one its `RootPart` names comes in, with its own bodies
/// and requirements. A body no part lists is named.
#[test]
fn the_bodies_and_requirements_are_the_chosen_parts() {
    let (a, b) = (bodies::plate(), block([90.0, 0.0, 0.0], [2.0; 3]));
    let bodies = vec![Body::new("a", &a), Body::new("b", &b)];
    let (text, _) = text_of(&Part::new("One", bodies).requiring(requirements(&a)));
    let root = Node::read(&text);
    let ids: Vec<u32> = root.named("Body").iter().map(|b| b.id()).collect();
    let own = root.at("Product/PartSet/Part").id();
    let list = |ids: &[u32]| {
        let each: String = ids.iter().map(|i| format!("<Id>{i}</Id>")).collect();
        format!("<BodyIds n=\"{}\">{each}</BodyIds>", ids.len())
    };
    let from = text.find("<BodyIds").unwrap();
    let to = text.find("</BodyIds>").unwrap() + "</BodyIds>".len();
    // The second part, `lists`, and what the first one lists of bodies.
    let two = |first: &str, lists: &str, chosen: u32| {
        let text = format!("{}{first}{}", &text[..from], &text[to..]);
        let part =
            format!("</Part><Part id=\"4000000\"><Header><Name>Two</Name></Header>{lists}</Part>");
        let text = text.replacen("</Part>", &part, 1);
        let root_part = text.rfind("<RootPart>").unwrap();
        let tail = text[root_part..].replacen(&own.to_string(), &chosen.to_string(), 1);
        read(&format!("{}{tail}", &text[..root_part]))
    };
    let names = |m: &Model| m.bodies.iter().map(|b| b.name.clone()).collect::<Vec<_>>();
    let records = |m: &Model| {
        let pmi = &m.requirements.pmi;
        [
            pmi.datums.len(),
            pmi.targets.len(),
            pmi.dimensions.len(),
            pmi.tolerances.len(),
        ]
    };
    let all = records(&read(&text));

    let m = two(&list(&ids[..1]), &list(&ids[1..]), own);
    assert_eq!((m.name.as_str(), names(&m)), ("One", vec!["a".to_owned()]));
    assert_eq!(records(&m), all);
    let [s] = m.skipped.as_slice() else {
        panic!("{:?}", m.skipped)
    };
    assert_eq!((s.element.as_str(), s.id), ("Part", Some(4_000_000)));

    // The other one: none of the first part's requirements.
    let m = two(&list(&ids[..1]), &list(&ids[1..]), 4_000_000);
    assert_eq!((m.name.as_str(), names(&m)), ("Two", vec!["b".to_owned()]));
    assert_eq!(records(&m), [0; 4]);
    assert_eq!(m.skipped.len(), 1);

    // Bodies that no part lists are nobody's, once there are two parts.
    let m = two("", "", own);
    assert_eq!(names(&m), [""; 0]);
    let unowned: Vec<_> = m
        .skipped
        .iter()
        .filter(|s| s.why == Unread::Unowned)
        .map(|s| s.id.unwrap())
        .collect();
    assert_eq!(unowned, ids);
    // With one part they are its own.
    let bare = format!("{}{}", &text[..from], &text[to..]);
    assert_eq!(names(&read(&bare)), ["a", "b"]);
}

/// Of several parts, a requirement that none lists and that is of the chosen one's body is read, and
/// named as listed by none. Of one part alone all are its own.
#[test]
fn a_requirement_that_no_part_lists_is_read_and_named() {
    let body = bodies::plate();
    let part = Part::new("One", vec![Body::new("a", &body)]).requiring(requirements(&body));
    let mut text = text_of(&part).0;
    let whole = read(&text);
    let root = Node::read(&text);
    let lists = [
        ("DatumDefinitionIds", "DatumDefinition"),
        ("DatumTargetDefinitionIds", "DatumTarget"),
        ("CharacteristicNominalIds", "DiameterCharacteristicNominal"),
    ];
    let mut want = Vec::new();
    for (list, element) in lists {
        let id = root.at("Product/PartSet/Part").at(list).ids()[0];
        let start = text.find("<PartSet").unwrap();
        let start = start + text[start..].find(&format!("<{list}")).unwrap();
        let own = text[start..].replacen(&format!("<Id>{id}</Id>"), "", 1);
        text.replace_range(start.., &own);
        want.push((Some(id), element.to_owned(), Unread::Unowned));
    }
    let m = read(&text);
    assert_eq!(m.skipped, []);
    assert_eq!(m.requirements, whole.requirements);
    let two = "</Part><Part id=\"4000000\"><Header><Name>Two</Name></Header></Part>";
    let m = read(&text.replacen("</Part>", two, 1));
    assert_eq!(m.requirements, whole.requirements);
    let said = m.skipped.iter().filter(|s| s.element != "Part");
    let said: Vec<_> = said
        .map(|s| (s.id, s.element.clone(), s.why.clone()))
        .collect();
    assert_eq!(said, want);
}

/// A cylinder in several faces, here above and below a groove, is at the end of a distance by its
/// one axis, as a whole one is, and is written that way again. Faces of two cylinders have none.
#[test]
fn a_cylinder_in_bands_is_measured_from_its_axis() {
    let up = |x: f64, z: f64| frame([x, 10.0, z], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let mut body = block([0.0; 3], [60.0, 20.0, 10.0]);
    for (x, z, r, h) in [
        (15.0, -1.0, 3.0, 12.0),
        (45.0, -1.0, 3.0, 12.0),
        (15.0, 6.0, 5.0, 2.0),
    ] {
        body = bodies::cut(&body, &bodies::cylinder(&up(x, z), r, h));
    }
    let hole = |body: &Brep, x: f64| {
        let on_axis = |s: &Surface| match s {
            Surface::Cylinder(c) => {
                (c.frame().origin().x - x).abs() < 1e-9 && c.radius().mm() == 3.0
            }
            _ => false,
        };
        let mut faces: Vec<_> = body
            .faces()
            .filter(|f| on_axis(f.surface()))
            .map(|f| f.id())
            .collect();
        faces.sort_unstable();
        faces
    };
    let side = body
        .faces()
        .find(|f| f.uses().all(|u| u.start().point().x == 0.0));
    let ends = [
        Item::Face(side.unwrap().id()),
        Item::CentreOf(hole(&body, 15.0)),
    ];
    let text = distance_text(&body, &ends, 15.0);
    assert!(text.contains("<AnalysisMode>ONEDIMENSIONAL<"));
    let end = |m: &Model| match &m.requirements.pmi.dimensions[0].measured {
        Measured::Distance { to, .. } => to.clone(),
        other => panic!("{other:?}"),
    };
    let m = read(&text);
    assert_eq!(m.skipped, []);
    let back = &m.bodies[0].built.body;
    let bands = hole(back, 15.0);
    assert_eq!(bands.len(), 2);
    let [on] = end(&m).try_into().unwrap();
    let On {
        item: Item::CentreOf(mut faces),
        ..
    } = on
    else {
        panic!("{on:?}")
    };
    faces.sort_unstable();
    assert_eq!(faces, bands);
    // What was read is written, and is the same again.
    let part = Part::new("Plate", vec![Body::new("Plate", back)]);
    let again = read(&text_of(&part.requiring(m.requirements.clone())).0);
    assert_eq!((end(&again).len(), again.skipped.len()), (1, 0));
    assert!(matches!(end(&again)[0].item, Item::CentreOf(_)));

    // With the other hole's face in the list it is no one cylinder.
    let root = Node::read(&text);
    let cylinder = root.named("CylinderFeatureNominal")[0];
    let ids = cylinder.at("EntityInternalIds").ids();
    let whole = hole(back, 45.0)[0];
    let numbers = &m.bodies[0].entities;
    let other = numbers.iter().find(|e| e.entity == Entity::Face(whole));
    let list = format!("<Id>{}</Id>", ids[0]);
    let more = format!("{list}<Id>{}</Id>", other.unwrap().id);
    let text = put(&text, "<CylinderFeatureNominal ", &list, &more);
    let m = read(&straight(&text));
    let to = end(&m);
    assert_eq!(to.len(), 3);
    assert!(to.iter().all(|on| matches!(on.item, Item::Face(_))));
}

/// A distance along a direction is judged where the two holes have their walls: the same holes read
/// the same from wherever along its axis the one that leans by `5e-7` is stated.
#[test]
fn a_direction_between_axes_is_that_of_their_walls() {
    for lean in [0.0, 5e-7] {
        let mut body = block([0.0; 3], [60.0, 20.0, 10.0]);
        for (x, z, r, h, lean) in [
            (15.0, -1.0, 3.0, 12.0, 0.0),
            (45.0, -1.0, 3.0, 12.0, lean),
            (15.0, 6.0, 5.0, 2.0, 0.0),
        ] {
            let at = frame([x, 10.0 + lean * z, z], [0.0, lean, 1.0], [1.0, 0.0, 0.0]);
            body = bodies::cut(&body, &bodies::cylinder(&at, r, h));
        }
        let hole = |x: f64| {
            let of = |s: &Surface| match s {
                Surface::Cylinder(c) => {
                    (c.frame().origin().x - x).abs() < 1e-9 && c.radius().mm() == 3.0
                }
                _ => false,
            };
            let faces = body.faces().filter(|f| of(f.surface()));
            faces.map(|f| f.id()).collect::<Vec<_>>()
        };
        let ends = [Item::CentreOf(hole(15.0)), Item::Centre(hole(45.0)[0])];
        let swapped = [ends[1].clone(), ends[0].clone()];
        for (ends, order) in [(ends, "banded first"), (swapped, "banded last")] {
            let text = distance_text(&body, &ends, 30.0);
            let space = if text.contains("<AnalysisVector>") {
                straight(&text)
            } else {
                text
            };
            for h in [0.0, 1e3, 1e5, 1e6] {
                let space = stated_from(&space, 45.0, [45.0, 10.0 - lean * h, -h], h + 20.0);
                let says = |text: &str| {
                    let m = read(text);
                    assert_eq!(m.bodies.len(), 1);
                    (m.requirements.pmi.dimensions.len(), m.skipped.len())
                };
                let along = |v: &str| {
                    let mode = "<AnalysisMode>THREEDIMENSIONAL<";
                    let one = "<AnalysisMode>ONEDIMENSIONAL<";
                    let one = format!("<AnalysisVector>{v}</AnalysisVector>{one}");
                    assert!(space.contains(mode));
                    says(&space.replacen(mode, &one, 1))
                };
                let case = format!("lean {lean}, {order}, from {h}");
                assert_eq!(says(&space), (1, 0), "in space, {case}");
                assert_eq!(along("1 0 0"), (1, 0), "along x, {case}");
                assert_eq!(along("-1 0 0"), (1, 0), "against x, {case}");
                // The way between the places the two are stated from, for a height of 1e6.
                let off = "0.99986114002893 -0.0166643523338155 0";
                assert_eq!(along(off), (0, 1), "askew, {case}");
            }
        }
    }
}

/// Along a hole's own axis no plane is at a distance from it.
#[test]
fn a_direction_along_an_axis_is_no_distance_to_it() {
    let hole = frame([15.0, 10.0, -1.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let block = block([0.0; 3], [60.0, 20.0, 10.0]);
    let body = bodies::cut(&block, &bodies::cylinder(&hole, 3.0, 12.0));
    let wall = body
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .unwrap()
        .id();
    for (k, way, read_as) in [(0, "1 0 0", (1, 0)), (2, "0 0 1", (0, 1))] {
        let flat = body.faces().find(|f| {
            f.uses().all(|u| {
                let p = u.start().point();
                [p.x, p.y, p.z][k] == 0.0
            })
        });
        let ends = [Item::Face(flat.unwrap().id()), Item::Centre(wall)];
        let text = distance_text(&body, &ends, 15.0);
        let text = if text.contains("<AnalysisVector>") {
            straight(&text)
        } else {
            text
        };
        let one = format!("<AnalysisVector>{way}</AnalysisVector><AnalysisMode>ONEDIMENSIONAL<");
        let m = read(&text.replacen("<AnalysisMode>THREEDIMENSIONAL<", &one, 1));
        let got = (m.requirements.pmi.dimensions.len(), m.skipped.len());
        assert_eq!(got, read_as, "{way}");
    }
}

/// The shapes at the two ends have to say one direction among themselves, as a record does not have
/// the one the document states: that each is within a millionth of that is not enough.
#[test]
fn a_direction_is_that_of_the_shapes_at_both_ends_together() {
    /// A wall across x, or a pin across it, that leans by so much.
    #[derive(Clone, Copy, Debug)]
    enum End {
        Wall(f64),
        Pin(f64),
    }
    use End::{Pin, Wall};
    let says = |ends: [&[End]; 2]| {
        let mut bodies = Vec::new();
        let [from, to] = ends.map(|end| {
            let made = end.iter().map(|e| {
                let o = [20.0 * bodies.len() as f64, 0.0, 0.0];
                let body = match *e {
                    Wall(t) => {
                        let at = frame(o, [0.0, 0.0, 1.0], [1.0, t, 0.0]);
                        bodies::block_at(&at, [5.0; 3])
                    }
                    Pin(t) => {
                        let at = frame(o, [t, 1.0, 0.0], [0.0, 0.0, 1.0]);
                        bodies::cylinder(&at, 2.0, 5.0)
                    }
                };
                let is = |f: &scx_brep::Face<'_>| match (e, f.surface()) {
                    (Wall(_), Surface::Plane(p)) => p.frame().z().x.abs() > 0.9,
                    (Pin(_), Surface::Cylinder(_)) => true,
                    _ => false,
                };
                let face = body.faces().find(is).unwrap().id();
                let item = match e {
                    Wall(_) => Item::Face(face),
                    Pin(_) => Item::Centre(face),
                };
                bodies.push(body);
                let body = bodies.len() - 1;
                On { body, item }
            });
            made.collect::<Vec<_>>()
        });
        let location = Location::Linear;
        let measured = Measured::Distance { location, from, to };
        let pmi = Pmi {
            dimensions: vec![Dimension::new(measured, 20.0)],
            ..Pmi::default()
        };
        let marks = Vec::new();
        let all = bodies.iter().map(|b| Body::new("One", b)).collect();
        let part = Part::new("Parts", all).requiring(Requirements { pmi, marks });
        let text = text_of(&part).0;
        let text = if text.contains("<AnalysisVector>") {
            straight(&text)
        } else {
            text
        };
        let mode = "<AnalysisMode>THREEDIMENSIONAL<";
        assert!(text.contains(mode));
        let one = "<AnalysisVector>1 0 0</AnalysisVector><AnalysisMode>ONEDIMENSIONAL<";
        let m = read(&text.replacen(mode, one, 1));
        let found = (m.requirements.pmi.dimensions.len(), m.skipped.len());
        assert!(matches!(found, (1, 0) | (0, 1)), "{ends:?}: {found:?}");
        found.0 == 1
    };
    let t = 9e-7;
    let mut wrong = Vec::new();
    for (from, to, want) in [
        (&[Wall(t)][..], &[Wall(t)][..], true),
        (&[Wall(0.0)], &[Wall(t)], true),
        (&[Wall(t)], &[Wall(-t)], false),
        (&[Wall(t)], &[Pin(-t)], true),
        (&[Wall(0.0)], &[Pin(t)], true),
        (&[Wall(t)], &[Pin(t)], false),
        // Whichever of several is first.
        (&[Wall(0.0), Wall(t)], &[Wall(t)], true),
        (&[Wall(0.0), Wall(t)], &[Wall(-t)], false),
        (&[Wall(t), Wall(-t)], &[Wall(0.0)], false),
        (&[Wall(0.0), Wall(t)], &[Pin(-t)], true),
        (&[Wall(0.0), Wall(t)], &[Pin(t)], false),
    ] {
        let mut back = from.to_vec();
        back.reverse();
        for ends in [[from, to], [to, from], [&back, to], [to, &back]] {
            if says(ends) != want {
                wrong.push(format!("{ends:?}"));
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// `text`, whose cylinder surface nearest to `x` is stated from `at`, with this `length`.
fn stated_from(text: &str, x: f64, at: [f64; 3], length: f64) -> String {
    let root = Node::read(text);
    let all = root.named("Cylinder23");
    let place = |s: &Node| s.at("Cylinder23Core/Axis/AxisPoint").point()[0];
    let far = |s: &&&Node| (place(s) - x).abs();
    let own = all.iter().min_by(|a, b| far(a).total_cmp(&far(b))).unwrap();
    let start = text
        .find(&format!("<Cylinder23 id=\"{}\"", own.id()))
        .unwrap();
    let mut wall = text[start..].to_owned();
    let point = format!("{} {} {}", at[0], at[1], at[2]);
    for (name, to) in [("AxisPoint", point), ("Length", length.to_string())] {
        let from = wall.find(&format!("<{name}>")).unwrap() + name.len() + 2;
        let end = wall.find(&format!("</{name}>")).unwrap();
        wall.replace_range(from..end, &to);
    }
    format!("{}{wall}", &text[..start])
}

/// The document of a block with three bores of radius 3 one above the other, wider between them, and
/// a distance of 15 from its side to the lowest; and the numbers of the bores' faces from the
/// bottom up. `bores` has where the axis of each is at height 0, on x, and how much it leans.
fn bands(bores: [(f64, f64); 3]) -> (String, [u32; 3]) {
    let frame_at = |x: f64, lean: f64, z: f64| {
        let o = [x + lean * z, 10.0, z];
        frame(o, [lean, 0.0, 1.0], [1.0, 0.0, 0.0])
    };
    let mut body = block([0.0; 3], [60.0, 20.0, 120.0]);
    for ((x, lean), z) in bores.into_iter().zip([-1.0, 50.0, 110.0]) {
        body = bodies::cut(&body, &bodies::cylinder(&frame_at(x, lean, z), 3.0, 11.0));
    }
    for (z, h) in [(8.0, 45.0), (58.0, 55.0)] {
        body = bodies::cut(&body, &bodies::cylinder(&frame_at(15.0, 0.0, z), 5.0, h));
    }
    let side = body
        .faces()
        .find(|f| f.uses().all(|u| u.start().point().x == 0.0));
    let mut walls: Vec<_> = body
        .faces()
        .filter_map(|f| match f.surface() {
            Surface::Cylinder(c) if c.radius().mm() == 3.0 => Some((c.frame().origin().z, f.id())),
            _ => None,
        })
        .collect();
    walls.sort_by(|a, b| a.0.total_cmp(&b.0));
    let walls: Vec<_> = walls.into_iter().map(|w| w.1).collect();
    assert_eq!(walls.len(), 3);
    let first = Item::Centre(walls[0]);
    let text = distance_text(&body, &[Item::Face(side.unwrap().id()), first], 15.0);
    // The other two by their places, as the document has no feature of them.
    let root = Node::read(&text);
    let id = |k: usize| {
        let surface = root.named("Cylinder23");
        let z = |s: &Node| s.at("Cylinder23Core/Axis/AxisPoint").point()[2];
        let r = |s: &Node| s.at("Cylinder23Core/Diameter").number();
        let mut own: Vec<_> = surface.iter().filter(|s| r(s) == 6.0).collect();
        own.sort_by(|a, b| z(a).total_cmp(&z(b)));
        let own = own[k].id();
        let faces = root.named("Face");
        let on = |f: &&&Node| f.at("Surface/Id").text.parse() == Ok(own);
        faces.iter().find(on).unwrap().id()
    };
    let ids = [id(0), id(1), id(2)];
    (text, ids)
}

/// `text`, whose one cylinder feature lists `ids`, as a straight distance.
fn with_bands(text: &str, ids: &[u32]) -> String {
    let start = text.find("<CylinderFeatureNominal ").unwrap();
    let from = start + text[start..].find("<EntityInternalIds").unwrap();
    let end = "</EntityInternalIds>";
    let to = from + text[from..].find(end).unwrap() + end.len();
    let each: String = ids.iter().map(|i| format!("<Id>{i}</Id>")).collect();
    let list = format!("<EntityInternalIds n=\"{}\">{each}{end}", ids.len());
    straight(&format!("{}{list}{}", &text[..from], &text[to..]))
}

/// `text` with its one distance taken in space.
fn straight(text: &str) -> String {
    let from = text.find("<AnalysisVector>").unwrap();
    let to = text.find("</AnalysisVector>").unwrap() + "</AnalysisVector>".len();
    let text = format!("{}{}", &text[..from], &text[to..]);
    text.replacen("ONEDIMENSIONAL", "THREEDIMENSIONAL", 1)
}

/// What the document `text` measures its distance to.
fn far_end(text: &str) -> Vec<On> {
    let m = read(text);
    assert_eq!(m.skipped, []);
    match &m.requirements.pmi.dimensions[0].measured {
        Measured::Distance { to, .. } => to.clone(),
        other => panic!("{other:?}"),
    }
}

/// What [`far_end`] is with the bands `ids` in each order of the three.
fn in_each_order(text: &str, ids: [u32; 3]) -> [Vec<On>; 6] {
    let orders = [
        [0, 1, 2],
        [0, 2, 1],
        [1, 0, 2],
        [1, 2, 0],
        [2, 0, 1],
        [2, 1, 0],
    ];
    orders.map(|order| far_end(&with_bands(text, &order.map(|k| ids[k]))))
}

/// Bands whose axes are one, or nearly, are one axis, and that is one item in whatever order the
/// document lists them.
#[test]
fn bands_of_one_cylinder_are_one_item_in_any_order() {
    let (text, ids) = bands([(15.0, 0.0), (15.0 - 2e-6, 0.0), (15.0 + 2e-6, 0.0)]);
    let all = in_each_order(&text, ids);
    assert!(matches!(&all[0][..], [On { item: Item::CentreOf(f), .. }] if f.len() == 3));
    assert!(all.iter().all(|to| *to == all[0]), "{all:?}");
}

/// Two bands each near a third are not near each other: the three stay faces, whichever is first.
#[test]
fn bands_near_a_third_alone_are_no_one_cylinder_in_any_order() {
    let off = 7.5e-6;
    let (text, ids) = bands([(15.0, 0.0), (15.0 - off, 0.0), (15.0 + off, 0.0)]);
    let all = in_each_order(&text, ids);
    let faces = |to: &Vec<On>| {
        let faces = to.iter().filter(|on| matches!(on.item, Item::Face(_)));
        faces.count()
    };
    assert_eq!(all.each_ref().map(faces), [3; 6], "{all:?}");
}

/// Axes are compared where the bands have their walls, not where their surfaces are stated from.
/// The top one leans by 5e-7 about a place at the bottom: at its wall it is 5.5e-5 mm away.
#[test]
fn bands_that_lean_apart_stay_faces_wherever_they_are_stated_from() {
    let (text, ids) = bands([(15.0, 0.0), (15.0, 0.0), (15.0, 5e-7)]);
    // The same wall, whose surface is stated from where the two axes meet.
    let low = stated_from(&text, 15.001, [15.0, 10.0, 0.0], 120.0);
    let mut wrong = Vec::new();
    for (from, text) in [("its wall", &text), ("the bottom", &low)] {
        for ids in [[ids[0], ids[2]], [ids[2], ids[0]]] {
            let to = far_end(&with_bands(text, &ids));
            if to.len() != 2 || !to.iter().all(|on| matches!(on.item, Item::Face(_))) {
                wrong.push((from, ids));
            }
        }
        // The two that do not lean are one.
        let to = far_end(&with_bands(text, &ids[..2]));
        assert!(matches!(
            &to[..],
            [On {
                item: Item::CentreOf(_),
                ..
            }]
        ));
    }
    assert_eq!(wrong, []);
}

/// A distance from a hole to itself is none, in whatever order its two features list its bands, or
/// if one lists some of them only. To another hole it is one.
#[test]
fn a_hole_in_bands_is_at_no_distance_from_itself() {
    let (text, ids) = bands([(15.0, 0.0); 3]);
    let root = Node::read(&text);
    let (plane, own) = (
        root.named("PlaneFeatureNominal")[0].id(),
        root.named("CylinderFeatureNominal")[0].id(),
    );
    let chamber = root.named("Cylinder23").into_iter().find_map(|s| {
        let wide = s.at("Cylinder23Core/Diameter").number() == 10.0;
        let on = |f: &&&Node| f.at("Surface/Id").text.parse() == Ok(s.id());
        wide.then(|| root.named("Face").iter().find(on).map(|f| f.id()))?
    });
    // The plane's feature as a second one of the cylinder's, which lists `from`.
    let between = |from: &[u32], to: &[u32]| {
        let text = with_bands(&text, from);
        let piece = |name: &str| {
            let (head, tail) = (format!("<{name} "), format!("</{name}>"));
            let from = text.find(&head).unwrap();
            from..from + text[from..].find(&tail).unwrap() + tail.len()
        };
        let copy = text[piece("CylinderFeatureNominal")].replacen(
            &format!("id=\"{own}\""),
            &format!("id=\"{plane}\""),
            1,
        );
        let mut text = text.clone();
        text.replace_range(piece("PlaneFeatureNominal"), &copy);
        // The cylinder's own is the one with its number.
        let start = text
            .find(&format!("<CylinderFeatureNominal id=\"{own}\""))
            .unwrap();
        let tail = &text[start..];
        let (a, b) = (
            tail.find("<EntityInternalIds").unwrap(),
            tail.find("</EntityInternalIds>").unwrap(),
        );
        let each: String = to.iter().map(|i| format!("<Id>{i}</Id>")).collect();
        let list = format!("<EntityInternalIds n=\"{}\">{each}", to.len());
        text.replace_range(start + a..start + b, &list);
        read(&text)
    };
    let [a, b, c] = ids;
    for (from, to) in [
        (vec![a, b], vec![a, b]),
        (vec![a, b], vec![b, a]),
        (vec![b, a], vec![a, b]),
        (vec![a, b, c], vec![c, a, b]),
        (vec![a, b], vec![b, c]),
        (vec![a, b], vec![a]),
    ] {
        let m = between(&from, &to);
        assert!(m.requirements.pmi.dimensions.is_empty(), "{from:?} {to:?}");
        let why = Unread::Undecided("FeatureNominalPairs");
        assert!(names(&m, "DistanceBetweenCharacteristicNominal", &why));
    }
    // Two other walls, which are not the same.
    for from in [[a, b], [b, a]] {
        let m = between(&from, &[chamber.unwrap()]);
        assert_eq!(m.skipped, []);
        assert_eq!(m.requirements.pmi.dimensions.len(), 1);
    }
}

/// Many requirements on one element of many children end: what is followed counts, and what is
/// beyond the bound is named.
#[test]
fn many_requirements_on_one_large_definition_end() {
    let body = bodies::plate();
    let mut r = requirements(&body);
    r.marks.clear();
    r.pmi.datums.clear();
    r.pmi.targets.clear();
    r.pmi.tolerances.clear();
    r.pmi.dimensions.truncate(1);
    let part = Part::new("Plate", vec![Body::new("Plate", &body)]).requiring(r);
    let text = text_of(&part).0;
    // The definition gets twenty thousand empty children, the nominal ten thousand copies.
    let filler = "<Description/>".repeat(20_000);
    let text = text.replacen("<Tolerance>", &format!("{filler}<Tolerance>"), 1);
    let from = text.find("<DiameterCharacteristicNominal ").unwrap();
    let end = "</DiameterCharacteristicNominal>";
    let to = from + text[from..].find(end).unwrap() + end.len();
    let one = &text[from..to];
    let id = one.split('"').nth(1).unwrap();
    let many: String = (100_000..110_000)
        .map(|n| one.replacen(&format!("\"{id}\""), &format!("\"{n}\""), 1))
        .collect();
    let m = read(&format!("{}{many}{}", &text[..to], &text[to..]));
    let dimensions = m.requirements.pmi.dimensions.len();
    assert!(dimensions > 1000 && dimensions < 10_000, "{dimensions}");
    // The standard is named too: it is looked for last.
    assert_eq!(dimensions + m.skipped.len(), 10_001 + 1);
    assert!(m.skipped.iter().all(|s| s.why == Unread::Limit));
}

/// The same with one long number: every look at it counts, byte for byte.
#[test]
fn many_requirements_on_one_long_number_end() {
    let body = bodies::plate();
    let mut r = requirements(&body);
    r.marks.clear();
    r.pmi.datums.clear();
    r.pmi.targets.clear();
    r.pmi.dimensions.clear();
    r.pmi
        .tolerances
        .retain(|t| t.kind == ToleranceKind::Flatness);
    assert_eq!(r.pmi.tolerances.len(), 1);
    let value = r.pmi.tolerances[0].value_mm;
    let part = Part::new("Plate", vec![Body::new("Plate", &body)]).requiring(r);
    let text = text_of(&part).0;
    let long = 1 << 20;
    let end = "</ToleranceValue>";
    let text = text.replacen(end, &format!("{}{end}", "0".repeat(long)), 1);
    let from = text.find("<FlatnessCharacteristicNominal ").unwrap();
    let end = "</FlatnessCharacteristicNominal>";
    let to = from + text[from..].find(end).unwrap() + end.len();
    let one = &text[from..to];
    let id = one.split('"').nth(1).unwrap();
    let many: String = (100_000..105_000)
        .map(|n| one.replacen(&format!("\"{id}\""), &format!("\"{n}\""), 1))
        .collect();
    let m = read(&format!("{}{many}{}", &text[..to], &text[to..]));
    let tolerances = &m.requirements.pmi.tolerances;
    // The first is as good as any: digits of nothing change no value.
    assert_eq!(tolerances[0].value_mm, value);
    let most = scx_qif::read::MAX_WORK / long + 1;
    assert!(tolerances.len() <= most, "{}", tolerances.len());
    assert_eq!(tolerances.len() + m.skipped.len(), 5001 + 1);
    assert!(m.skipped.iter().all(|s| s.why == Unread::Limit));
}

/// A tolerance of zero at a material condition comes back, and a negative one is none.
#[test]
fn a_zero_tolerance_comes_back() {
    let body = bodies::plate();
    let mut r = requirements(&body);
    r.marks.clear();
    r.pmi.dimensions.clear();
    r.pmi.targets.clear();
    r.pmi
        .tolerances
        .retain(|t| t.kind == ToleranceKind::Position);
    let t = &mut r.pmi.tolerances[0];
    (t.value_mm, t.modifiers) = (0.0, vec![Material::Maximum.into()]);
    let part = Part::new("Plate", vec![Body::new("Plate", &body)]).requiring(r);
    let text = text_of(&part).0;
    let m = read(&text);
    assert_eq!(m.skipped, []);
    let t = &m.requirements.pmi.tolerances[0];
    assert_eq!((t.value_mm, t.material()), (0.0, Some(Material::Maximum)));
    let m = read(&text.replacen("<ToleranceValue>0<", "<ToleranceValue>-1<", 1));
    assert!(m.requirements.pmi.tolerances.is_empty());
    assert_eq!(m.skipped[0].why, Unread::Number);
}

/// A target on faces or an edge has no place for the direction it moves in: the target is read,
/// and that it moves is named.
#[test]
fn a_movable_target_on_faces_or_an_edge_says_what_is_left_out() {
    let body = bodies::plate();
    let mut r = requirements(&body);
    let fixed = |t: &Target<On>| matches!(t.kind, TargetKind::Area(_) | TargetKind::Curve(_));
    r.marks.clear();
    r.pmi.dimensions.clear();
    r.pmi.tolerances.clear();
    r.pmi.targets.retain(fixed);
    let area = r
        .pmi
        .targets
        .iter()
        .any(|t| matches!(t.kind, TargetKind::Area(_)));
    let curve = r
        .pmi
        .targets
        .iter()
        .any(|t| matches!(t.kind, TargetKind::Curve(_)));
    assert!(area && curve);
    let part = Part::new("Plate", vec![Body::new("Plate", &body)]).requiring(r.clone());
    let text = text_of(&part).0;
    assert_eq!(read(&text).skipped, []);
    let end = "</DatumTarget>";
    let moving = "<MovableDatumTarget><DatumTargetTranslationDirection>0 0 1\
                  </DatumTargetTranslationDirection></MovableDatumTarget>";
    let m = read(&text.replace(end, &format!("{moving}{end}")));
    assert_eq!(m.requirements.pmi.targets.len(), r.pmi.targets.len());
    assert!(m.requirements.pmi.targets.iter().all(fixed));
    assert_eq!(m.skipped.len(), r.pmi.targets.len());
    let targets: Vec<u32> = Node::read(&text)
        .named("DatumTarget")
        .iter()
        .map(|t| t.id())
        .collect();
    for (s, id) in m.skipped.iter().zip(targets) {
        assert_eq!((s.element.as_str(), s.id), ("MovableDatumTarget", Some(id)));
    }
}

/// A body of many pieces is taken apart once, not once for each piece: every shell is found on
/// its own piece.
#[test]
fn every_shell_of_many_pieces_is_found() {
    let cubes: Vec<Brep> = (0..40)
        .map(|k| bodies::emptied(&block([3.0 * f64::from(k), 0.0, 0.0], [1.0; 3])))
        .collect();
    let patch = bodies::patch();
    let all: Vec<&Brep> = cubes.iter().chain([&patch]).collect();
    let body = compound(&all, &Document::default()).unwrap().0;
    let text = plain("Many", &body);
    let root = Node::read(&text);
    let m = read(&text);
    assert_eq!(m.skipped, []);
    assert_eq!(m.bodies.len(), 41);
    let mut found = Vec::new();
    for b in &m.bodies {
        let own: Vec<u32> = b
            .entities
            .iter()
            .filter(|e| matches!(e.entity, Entity::Shell(_)))
            .map(|e| e.id)
            .collect();
        assert_eq!(own.len(), 1);
        found.extend(own);
    }
    found.sort_unstable();
    let shells: Vec<u32> = root.named("Shell").iter().map(|s| s.id()).collect();
    assert_eq!(found, shells);
}

/// A datum without its feature is not read, and then neither is what refers to it: every letter
/// of a record read is a datum's of the same part.
#[test]
fn what_refers_to_a_datum_that_is_not_read_is_not_read() {
    let body = bodies::plate();
    let part = Part::new("Plate", vec![Body::new("Plate", &body)]).requiring(requirements(&body));
    let text = text_of(&part).0;
    let label = text.find("<DatumLabel>A</DatumLabel>").unwrap();
    let from = label + text[label..].find("<FeatureNominalIds").unwrap();
    let end = "</FeatureNominalIds>";
    let to = from + text[from..].find(end).unwrap() + end.len();
    let m = read(&format!("{}{}", &text[..from], &text[to..]));
    let pmi = &m.requirements.pmi;
    let letters: Vec<&str> = pmi.datums.iter().map(|d| d.letters.as_str()).collect();
    assert_eq!(letters, ["B", "C"]);
    assert!(pmi.targets.is_empty());
    // The four forms have no datum, and every other tolerance has A.
    assert_eq!(pmi.tolerances.len(), 4);
    assert!(pmi.tolerances.iter().all(|t| t.kind.takes_no_datums()));
    assert_eq!(pmi.dimensions.len(), 8);
    // The datum, its four targets, eleven tolerances.
    assert_eq!(m.skipped.len(), 16);
    // What is read can be written.
    let again = Part::new("Plate", vec![Body::new("Plate", &m.bodies[0].built.body)])
        .requiring(m.requirements.clone());
    text_of(&again);
}

/// `text` with the first `from` after the first `after` made `to`.
pub fn put(text: &str, after: &str, from: &str, to: &str) -> String {
    let start = text.find(after).unwrap_or_else(|| panic!("{after}"));
    let k = start + text[start..].find(from).unwrap_or_else(|| panic!("{from}"));
    format!("{}{to}{}", &text[..k], &text[k + from.len()..])
}

pub fn plate_text() -> String {
    let body = bodies::plate();
    let part = Part::new("Plate", vec![Body::new("Plate", &body)]).requiring(requirements(&body));
    text_of(&part).0
}

/// How many datums, targets, dimensions and tolerances are read.
pub fn records(m: &Model) -> usize {
    let pmi = &m.requirements.pmi;
    pmi.datums.len() + pmi.targets.len() + pmi.dimensions.len() + pmi.tolerances.len()
}

pub fn names(m: &Model, element: &str, why: &Unread) -> bool {
    let same = |s: &NotRead| s.element == element && s.why == *why;
    m.skipped.iter().any(same)
}

/// What is unreadable, said twice or contradicts itself is named, never taken as absent and never
/// chosen from. The record is lost where it would be another one, and only there.
#[test]
fn what_contradicts_itself_in_a_requirement_is_named() {
    let text = plate_text();
    let all = records(&read(&text));
    let kind = |k: &str| Unread::Kind(k.to_owned());
    let nominal = |k: &str| format!("{k}CharacteristicNominal");
    // Where, what, by what; the element named, why, and whether the record is lost.
    for (after, from, to, element, why, lost) in [
        (
            "<DiameterCharacteristicDefinition ",
            "<DefinedAsLimit>false",
            "<DefinedAsLimit>maybe",
            nominal("Diameter"),
            kind("maybe"),
            true,
        ),
        (
            "<FlatnessCharacteristicDefinition ",
            "<ToleranceValue",
            "<ToleranceValue>1</ToleranceValue><ToleranceValue",
            nominal("Flatness"),
            Unread::Repeated("ToleranceValue"),
            true,
        ),
        (
            "<FlatnessCharacteristicDefinition ",
            "<ToleranceValue>0.1",
            "<ToleranceValue>1e-400",
            nominal("Flatness"),
            Unread::Number,
            true,
        ),
        (
            "<SurfaceProfileCharacteristicDefinition ",
            "</SurfaceProfileCharacteristicDefinition>",
            "<OuterDisposition>0.1</OuterDisposition></SurfaceProfileCharacteristicDefinition>",
            nominal("SurfaceProfile"),
            kind("OuterDisposition"),
            true,
        ),
        (
            "<PositionCharacteristicDefinition ",
            "<ZoneShape>",
            "<ZoneShape/><ZoneShape>",
            nominal("Position"),
            Unread::Repeated("ZoneShape"),
            true,
        ),
        (
            "<PositionCharacteristicDefinition ",
            "<ZoneShape>",
            "<ZoneShape><PlanarZone/>",
            nominal("Position"),
            Unread::Undecided("ZoneShape"),
            true,
        ),
        (
            "<DatumReferenceFrame ",
            "<SimpleDatum>",
            "<CompoundDatum/><SimpleDatum>",
            nominal("Parallelism"),
            Unread::Undecided("CompoundDatum"),
            true,
        ),
        (
            "<FlatnessCharacteristicDefinition ",
            "</FlatnessCharacteristicDefinition>",
            "<StatisticalCharacteristic>true</StatisticalCharacteristic>\
             </FlatnessCharacteristicDefinition>",
            "StatisticalCharacteristic".to_owned(),
            kind("StatisticalCharacteristic"),
            false,
        ),
        (
            "<FlatnessCharacteristicNominal ",
            "</FeatureNominalIds>",
            "</FeatureNominalIds><EntityInternalIds n=\"1\"><Id>4000000</Id></EntityInternalIds>",
            "EntityInternalIds".to_owned(),
            Unread::Undecided("EntityInternalIds"),
            false,
        ),
        (
            "<FlatnessCharacteristicNominal ",
            "<FeatureNominalIds n=\"1\"><Id",
            "<FeatureNominalIds n=\"1\"><Id asmPathId=\"1\"",
            nominal("Flatness"),
            kind("asmPathId"),
            true,
        ),
        (
            "<DatumTargetIds",
            "<Id>",
            "<Id>4000000</Id><Id>",
            "DatumTargetIds".to_owned(),
            Unread::Reference(4_000_000),
            false,
        ),
    ] {
        // White space between the elements is the writer's.
        let flat: String = text.lines().map(str::trim).collect();
        let changed = put(&flat, after, from, to);
        let m = read(&changed);
        assert!(names(&m, &element, &why), "{element}: {:?}", m.skipped);
        assert_eq!(records(&m) < all, lost, "{element} {why:?}");
    }
    // A second datum without a first is not the first.
    let m = read(&text.replace(">PRIMARY<", ">TERTIARY<"));
    let gap = Unread::Undecided("Precedence");
    assert!(m.skipped.iter().any(|s| s.why == gap), "{:?}", m.skipped);
    for t in &m.requirements.pmi.tolerances {
        assert!(t.datums.is_empty() || m.skipped.iter().all(|s| s.why != gap));
    }
}

/// An identifier that is no UUID is named; what it is of is read.
#[test]
fn an_identifier_that_cannot_be_read_is_named() {
    let body = block([0.0; 3], [1.0; 3]);
    let named = [Identified {
        entity: Entity::Face(body.faces().next().unwrap().id()),
        uuid: uuid(7),
    }];
    let text = text_of(&Part::new(
        "B",
        vec![Body::new("B", &body).identified(&named)],
    ))
    .0;
    let id = uuid(7).to_string();
    assert_eq!(read(&text).bodies[0].identifiers.len(), 1);
    let m = read(&text.replace(&id, "none"));
    assert_eq!((m.bodies.len(), m.bodies[0].identifiers.len()), (1, 0));
    let why = Unread::Uuid("none".to_owned());
    assert!(names(&m, "PersistentId", &why), "{:?}", m.skipped);

    let m = read(&put(
        &text,
        "<PartSet",
        "</Header>",
        "</Header><UUID>none</UUID>",
    ));
    assert_eq!((m.bodies.len(), m.uuid.clone()), (1, None));
    assert!(names(&m, "UUID", &why), "{:?}", m.skipped);
    // Attributes other than identifiers are passed over by name.
    assert_eq!(m.passed_over, [""; 0]);
    let other = text.replace("name=\"PersistentId\"", "name=\"Colour\"");
    assert_eq!(read(&other).passed_over, ["Attributes"]);
}

/// Which shell of a solid is outside, and whether it is solid, the document has to say.
#[test]
fn a_body_that_contradicts_itself_is_not_read() {
    let text = plain("hollow", &bodies::hollow());
    let v = vol(&read(&text).bodies[0].built.body);
    assert!((v - truth("hollow")).abs() < 1e-7 * v, "{v}");
    let why = |text: &str| {
        let m = read(text);
        assert!(m.bodies.is_empty());
        m.skipped[0].why.clone()
    };
    let form = Unread::Undecided("form");
    assert_eq!(
        why(&text.replace("form=\"OUTER\"", "form=\"UNKNOWN\"")),
        form
    );
    assert_eq!(why(&text.replace("form=\"INNER\"", "form=\"OUTER\"")), form);
    let open = put(&text, "<Shell ", "closed=\"true\"", "closed=\"false\"");
    assert_eq!(why(&open), Unread::Undecided("closed"));
    let odd = put(&text, "<Shell ", "closed=\"true\"", "closed=\"yes\"");
    assert_eq!(why(&odd), Unread::Kind("yes".to_owned()));
    // A body that says it is solid says so of a shell that does not say.
    let silent = text.replace("closed=\"true\"", "");
    assert_eq!(read(&silent).bodies.len(), 1);
    // A wire beside the shells is named.
    let wire = put(&text, "<EdgeIds", "<Id>", "<Id>4000000</Id><Id>");
    let m = read(&wire);
    assert_eq!(m.bodies.len(), 1);
    assert!(names(&m, "EdgeIds", &Unread::Kind("EdgeIds".to_owned())));
}

/// Of two parts none is chosen where the document names none.
#[test]
fn a_part_is_not_guessed() {
    let text = plate_text();
    let from = text.find("<RootPart>").unwrap();
    let to = text.find("</RootPart>").unwrap() + "</RootPart>".len();
    let bare = format!("{}{}", &text[..from], &text[to..]);
    let m = read(&bare);
    assert_eq!((m.bodies.len(), m.skipped.len()), (1, 0));
    let two = bare.replacen(
        "</Part>",
        "</Part><Part id=\"4000000\"><Header><Name>Two</Name></Header></Part>",
        1,
    );
    let m = read(&two);
    assert_eq!((m.bodies.len(), records(&m), m.name.as_str()), (0, 0, ""));
    let why = Unread::Undecided("RootPart");
    assert_eq!(m.skipped.iter().filter(|s| s.why == why).count(), 2);
    // A root that is no part is named; the only part is read.
    let odd = put(&text, "<RootPart>", "<Id>", "<Id>4000000</Id><Id>");
    let m = read(&odd);
    assert_eq!(m.bodies.len(), 1);
    assert!(
        names(&m, "RootPart", &Unread::Repeated("Id")),
        "{:?}",
        m.skipped
    );
}

/// The geometry is in the primary unit, by the rules of the results' units.
#[test]
fn a_unit_that_does_not_say_its_size_makes_no_body() {
    let text = plate_text();
    let linear = |to: &str| put(&text, "<LinearUnit>", "<UnitName>mm</UnitName>", to);
    for name in ["degree", "inch"] {
        let m = read(&linear(&format!("<UnitName>{name}</UnitName>")));
        assert!(m.bodies.is_empty(), "{name}");
        assert_eq!(m.skipped[0].why, Unread::Unit, "{name}");
    }
    // Without a factor the name says it.
    let from = text.find("<LinearUnit>").unwrap();
    let to = from + text[from..].find("</LinearUnit>").unwrap();
    let bare = format!(
        "{}<LinearUnit><UnitName>inch</UnitName>{}",
        &text[..from],
        &text[to..]
    );
    let m = read(&bare);
    let v = vol(&m.bodies[0].built.body);
    let t = truth("plate") * 25.4 * 25.4 * 25.4;
    assert!((v - t).abs() < 1e-7 * t, "{v} {t}");
}

/// The caller's limits hold for the model too: the document is refused, or what is beyond them
/// named.
#[test]
fn the_limits_are_the_callers() {
    let text = plate_text();
    let with = |set: &dyn Fn(&mut ReadOptions)| {
        let mut opts = ReadOptions::default();
        set(&mut opts);
        run(|cx| model(text.as_bytes(), &opts, cx))
    };
    let len = text.len();
    assert!(with(&|o| o.limits.bytes = len).is_ok());
    assert!(with(&|o| o.limits.bytes = len - 1).is_err());
    assert!(with(&|o| o.limits.nodes = 100).is_err());
    let e = with(&|o| o.limits.elements = 100).unwrap_err();
    assert_eq!(e, ReadError::TooManyElements);
    let m = with(&|o| o.limits.work = 100).unwrap();
    assert!(m.bodies.is_empty());
    assert_eq!(m.skipped[0].why, Unread::Limit);
}

/// The sizes of a sphere and each standard come back; one that is none of them, or two years of
/// one, are named.
#[test]
fn spherical_sizes_and_standards_come_back() {
    let ball = bodies::ball(&bodies::tilted(), 2.5);
    let items = vec![on(Item::Face(ball.faces().next().unwrap().id()))];
    let sized = |size, value| {
        let items = items.clone();
        Dimension::new(Measured::Size { size, items }, value)
    };
    for standard in [
        None,
        Some(Standard::Asme2009),
        Some(Standard::Asme1994),
        Some(Standard::Iso1101),
    ] {
        let mut r = Requirements::new();
        r.pmi.standard.clone_from(&standard);
        r.pmi.dimensions = vec![
            sized(Size::SphericalDiameter, 5.0),
            sized(Size::SphericalRadius, 2.5),
        ];
        let part = Part::new("Ball", vec![Body::new("Ball", &ball)]).requiring(r.clone());
        let (text, entities) = text_of(&part);
        let m = read(&text);
        assert_eq!(m.skipped, []);
        let back = numbered(&m.requirements.pmi, &m.bodies[0].entities);
        assert_eq!(back, numbered(&r.pmi, &entities));
        if standard == Some(Standard::Asme2009) {
            for (to, why) in [
                ("Y14.5-2018", Unread::Kind("Y14.5-2018".to_owned())),
                ("Y14.5-2009 2018", Unread::Undecided("Year")),
            ] {
                let m = read(&put(&text, "<Standard ", "ASME Y14.5-2009", to));
                assert_eq!(m.requirements.pmi.standard, None);
                assert!(names(&m, "FormalStandardId", &why), "{:?}", m.skipped);
            }
        }
    }
}

/// The last corner lies beside the end of the edge before it, and its own edge ends there with it.
/// A gap the file covers is not hidden in the body: the one vertex is as inaccurate as it is far
/// from that edge. Past the 0.05 mm that a build may allow, the file's word closes nothing.
#[test]
fn a_covered_gap_beside_the_curve_is_the_vertexs_stated_accuracy() {
    let beside = |gap: &str, tolerance: &str| {
        let text = put(
            &at_closure("0", tolerance),
            r#"<Point id="10">"#,
            "<XYZ>0 0 ",
            &format!("<XYZ>0 {gap} "),
        );
        let end = "<EndPoint>0 0 0</EndPoint>";
        assert!(text.contains(end));
        read(&text.replacen(end, &format!("<EndPoint>0 {gap} 0</EndPoint>"), 1))
    };
    for gap in ["0.0002", "0.02"] {
        let m = beside(gap, "0.04");
        assert_eq!(m.skipped, []);
        let built = &m.bodies[0].built;
        assert!(built.findings.is_clean(), "{:?}", built.findings.list);
        assert_eq!(built.raised.len(), 1);
        let stated: Vec<f64> = built
            .body
            .vertices()
            .filter_map(|v| v.accuracy())
            .map(|a| a.acc.length().mm())
            .collect();
        // Stored twice as large as it is.
        let far = gap.parse::<f64>().unwrap() / 2.0;
        assert!(
            matches!(stated[..], [a] if (a - far).abs() < 1e-5 * far),
            "{stated:?}"
        );
        let distance = m.loop_joins[0].distance_mm;
        assert!(distance.lo <= far && far <= distance.hi);
    }
    let m = beside("0.16", "0.2");
    assert!(m.bodies.is_empty() && m.loop_joins.is_empty());
    assert!(matches!(m.skipped[0].why, Unread::Unbuilt(_)));
}
