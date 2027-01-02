// Written for solidcorex (docs/research/100-step-pmi.md, PF2596). Ported from SolidCraft's
// STEP PMI tests: `kernel-solidcore` `step_in/pmi_tests.rs` and `step_out.rs`'s PMI tests, and
// the nine ignored `engine` `drawing_gdt_tests` `step_export_with_pmi_*` / `step_insert_with_pmi_*`
// as scx-step round trips. The truths are the file's own entity graph (what each usage names,
// what each relationship relates, the values written in the file's units) and the bodies'
// own geometry, never a number SolidCraft wrote.
//! AP242 semantic PMI written with a part and read back.

use super::*;
use scx_brep::{EdgeId, FaceId, VertexId};
use scx_step::attributes::{self, Value};
use scx_step::pmi::counts::{self, Count};
use scx_step::pmi::elements;
use scx_step::pmi::{
    Compartment, Datum, DatumRef, Dimension, FileItem, Item, Limits, Location, Material, Measured,
    On, Pmi, Qualifier, Read, Record, Size, Skip, Skipped, Standard, StandardSource, Target,
    TargetKind, TargetShape, Tolerance, ToleranceKind, Zone, on_bodies, read as read_pmi,
};
use scx_step::write::{Attribute, PmiCause};
use scx_surface::Surface;

#[path = "dimension_corners.rs"]
mod dimension_corners;
#[path = "dimensions.rs"]
mod dimensions;
#[path = "documents.rs"]
mod documents;
#[path = "drawn.rs"]
mod drawn;
#[path = "edition.rs"]
pub(super) mod edition;
#[path = "geometry.rs"]
mod geometry;
#[path = "ids.rs"]
mod ids;
#[path = "left_out.rs"]
mod left_out;
#[path = "losses.rs"]
mod losses;
#[path = "nets.rs"]
mod nets;
#[path = "placements.rs"]
mod placements;
#[path = "standard_numbers.rs"]
mod standard_numbers;
#[path = "standard_rounds.rs"]
mod standard_rounds;
#[path = "standards.rs"]
mod standards;
#[path = "tolerances.rs"]
mod tolerances;

/// The face of `b` on the plane `axis = v`.
pub(super) fn plane(b: &Brep, axis: usize, v: f64) -> FaceId {
    b.faces()
        .find(|f| match f.surface() {
            Surface::Plane(p) => {
                let (o, z) = (p.frame().origin(), *p.frame().z());
                let (o, z) = ([o.x, o.y, o.z], [z.x, z.y, z.z]);
                (o[axis] - v).abs() < 1e-9 && (z[axis].abs() - 1.0).abs() < 1e-12
            }
            _ => false,
        })
        .unwrap()
        .id()
}

/// The cylinder faces of `b`, by their axis's x.
pub(super) fn cylinders(b: &Brep) -> Vec<(f64, FaceId)> {
    let mut v: Vec<(f64, FaceId)> = b
        .faces()
        .filter_map(|f| match f.surface() {
            Surface::Cylinder(c) => Some((c.frame().origin().x, f.id())),
            _ => None,
        })
        .collect();
    v.sort_by(|a, b| a.0.total_cmp(&b.0));
    v
}

fn point(b: &Brep, v: VertexId) -> V {
    let p = b.vertex(v).unwrap().point();
    [p.x, p.y, p.z]
}

/// The edge of `b` whose ends both pass `keep`.
fn edge(b: &Brep, keep: impl Fn(V) -> bool) -> EdgeId {
    b.edges()
        .find(|e| e.ends().iter().all(|v| keep(point(b, *v))))
        .unwrap()
        .id()
}

fn vertex(b: &Brep, at: V) -> VertexId {
    b.vertices()
        .find(|v| (0..3).all(|k| (point(b, v.id())[k] - at[k]).abs() < 1e-9))
        .unwrap()
        .id()
}

pub(super) fn on(body: usize, item: Item) -> On {
    On { body, item }
}

fn pin(x: f64) -> Brep {
    scx_make::cylinder(
        &at([x, 15.0, 0.0]),
        mm(5.0),
        mm(10.0),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body
}

pub(super) fn tol(
    kind: ToleranceKind,
    name: &str,
    value_mm: f64,
    zone: Zone,
    material: Option<Material>,
    datums: Vec<Compartment>,
    items: Vec<On>,
) -> Tolerance<On> {
    Tolerance {
        name: name.into(),
        zone,
        modifiers: material.into_iter().map(Into::into).collect(),
        datums,
        ..Tolerance::new(kind, value_mm, items)
    }
}

/// A compartment of the one datum `letters`.
fn to(letters: &str, material: Option<Material>) -> Compartment {
    one(letters, material).into()
}

pub(super) fn one(letters: &str, material: Option<Material>) -> DatumRef {
    DatumRef {
        modifiers: material.into_iter().map(Into::into).collect(),
        ..DatumRef::new(letters)
    }
}

fn dim(
    measured: Measured<On>,
    value: f64,
    limits: Option<Limits>,
    qualifier: Option<Qualifier>,
    datum: Option<&str>,
) -> Dimension<On> {
    Dimension {
        limits,
        qualifier,
        datum: datum.map(str::to_owned),
        ..Dimension::new(measured, value)
    }
}

/// A block and two pins, one part, and PMI of every kind the writer writes on them: datums on
/// a face and an edge, a size establishing a datum, form, orientation, location and runout
/// tolerances with zones and modifiers, a size of two like features, distances between faces,
/// edges, a vertex and a centre, an angle, a basic and a reference dimension, and a fit (the
/// pin's `every_kind`).
pub(super) fn every_kind() -> (Vec<Brep>, Pmi<On>) {
    let b = block([0.0; 3], [40.0, 30.0, 10.0]);
    let pins = [pin(60.0), pin(80.0)];
    let face = |axis, v| on(0, Item::Face(plane(&b, axis, v)));
    let side = |i: usize| cylinders(&pins[i])[0].1;
    let bottom = edge(&b, |p| p[2].abs() < 1e-9 && p[1].abs() < 1e-9);
    let top = edge(&b, |p| (p[2] - 10.0).abs() < 1e-9 && p[1].abs() < 1e-9);
    let corner = vertex(&b, [0.0; 3]);
    let pmi = Pmi {
        standard: Some(Standard::Asme2009),
        datums: vec![
            Datum {
                letters: "A".into(),
                items: vec![face(2, 0.0)],
            },
            Datum {
                letters: "B".into(),
                items: vec![on(0, Item::Edge(bottom))],
            },
        ],
        dimensions: vec![
            dim(
                Measured::Size {
                    size: Size::Diameter,
                    items: vec![on(1, Item::Face(side(0)))],
                },
                10.0,
                None,
                None,
                Some("C"),
            ),
            dim(
                Measured::Pattern {
                    size: Size::Radius,
                    features: vec![
                        vec![on(1, Item::Face(side(0)))],
                        vec![on(2, Item::Face(side(1)))],
                    ],
                },
                5.0,
                Some(Limits::Deviations {
                    upper: 0.1,
                    lower: -0.05,
                }),
                None,
                None,
            ),
            dim(
                Measured::Distance {
                    location: Location::Linear,
                    from: vec![face(1, 0.0)],
                    to: vec![face(1, 30.0)],
                },
                30.0,
                Some(Limits::Fit {
                    deviation: "h".into(),
                    grade: "7".into(),
                }),
                None,
                None,
            ),
            dim(
                Measured::Distance {
                    location: Location::Linear,
                    from: vec![on(0, Item::Edge(top))],
                    to: vec![face(2, 0.0)],
                },
                10.0,
                None,
                Some(Qualifier::Theoretical),
                None,
            ),
            dim(
                Measured::Distance {
                    location: Location::Linear,
                    from: vec![on(0, Item::Vertex(corner))],
                    to: vec![on(2, Item::Centre(side(1)))],
                },
                80.0,
                None,
                Some(Qualifier::Auxiliary),
                None,
            ),
            dim(
                Measured::Angle {
                    from: vec![face(2, 0.0)],
                    to: vec![face(0, 0.0)],
                },
                PI / 2.0,
                Some(Limits::Deviations {
                    upper: 0.5f64.to_radians(),
                    lower: -0.25f64.to_radians(),
                }),
                None,
                None,
            ),
        ],
        tolerances: vec![
            tol(
                ToleranceKind::Flatness,
                "F1",
                0.05,
                Zone::Width,
                None,
                vec![],
                vec![face(2, 0.0)],
            ),
            tol(
                ToleranceKind::Perpendicularity,
                "F2",
                0.1,
                Zone::Width,
                None,
                vec![to("A", None)],
                vec![face(0, 40.0)],
            ),
            tol(
                ToleranceKind::Position,
                "F3",
                0.2,
                Zone::Diameter,
                Some(Material::Maximum),
                vec![
                    to("A", None),
                    to("B", Some(Material::Least)),
                    to("C", Some(Material::Maximum)),
                ],
                vec![on(2, Item::Face(side(1)))],
            ),
            tol(
                ToleranceKind::CircularRunout,
                "F4",
                0.02,
                Zone::Width,
                None,
                vec![to("C", None)],
                vec![face(1, 0.0)],
            ),
            tol(
                ToleranceKind::Straightness,
                "F5",
                0.01,
                Zone::Width,
                None,
                vec![],
                vec![on(0, Item::Edge(top))],
            ),
            tol(
                ToleranceKind::Position,
                "F6",
                0.3,
                Zone::SphericalDiameter,
                None,
                vec![to("A", None)],
                vec![face(0, 0.0)],
            ),
        ],
        ..Pmi::default()
    };
    let [p0, p1] = pins;
    (vec![b, p0, p1], pmi)
}

/// Writes `bodies` as one part with `pmi`; one record that is not to be written refuses it.
pub(super) fn export(bodies: &[Brep], pmi: Pmi<On>) -> Result<Written, WriteError> {
    let opts = WriteOptions::default().refusing_unwritable();
    export_by(bodies, pmi, opts)
}

/// Writes `bodies` as one part with `pmi`, by `opts` without validation properties.
pub(super) fn export_by(
    bodies: &[Brep],
    pmi: Pmi<On>,
    opts: WriteOptions,
) -> Result<Written, WriteError> {
    let names = ["Block", "Pin", "Pin 2", "Body"];
    let bodies: Vec<Body<'_>> = bodies
        .iter()
        .zip(names.iter().cycle())
        .map(|(b, n)| Body::new(n, b))
        .collect();
    let part = Part {
        name: "Part",
        part_number: "",
        revision: "",
        bodies,
        children: Vec::new(),
        pmi,
        ..Part::default()
    };
    let opts = opts.without_validation();
    let written = run(|cx| write(&[part], 0, &opts, cx))?;
    let text = &written.clone().into_parts().0.text;
    let ex = parse(text).unwrap().exchange;
    assert_all_used(&read(&ex, &ReadOptions::default()).unwrap().report);
    Ok(written)
}

/// The first part of `read` on `built`, and what is left out of it.
fn first_on_bodies(read: &Read, built: &[scx_step::Built]) -> (Pmi<On>, Vec<(Record, FileItem)>) {
    let first = on_bodies(read, built).parts.remove(0);
    (first.pmi, first.left)
}

/// The first part's `pmi` on the file's entities the write gave for each item.
pub(super) fn on_file(w: &Written, pmi: &Pmi<On>) -> Pmi<FileItem> {
    on_file_of(w, 0, pmi)
}

/// The same of the part `part`.
fn on_file_of(w: &Written, part: usize, pmi: &Pmi<On>) -> Pmi<FileItem> {
    let (got, left) = pmi.map(|o: &On| -> Result<Vec<FileItem>, ()> {
        Ok(match &o.item {
            &Item::Face(f) => w.faces[part][o.body]
                .iter()
                .filter(|x| x.0 == f)
                .map(|x| FileItem::Face(x.1))
                .collect(),
            &Item::Centre(f) => w.faces[part][o.body]
                .iter()
                .filter(|x| x.0 == f)
                .map(|x| FileItem::Centre(x.1))
                .collect(),
            Item::CentreOf(faces) => vec![FileItem::CentreOf(
                faces
                    .iter()
                    .flat_map(|f| w.faces[part][o.body].iter().filter(move |x| x.0 == *f))
                    .map(|x| x.1)
                    .collect(),
            )],
            &Item::Edge(e) => w.edges[part][o.body]
                .iter()
                .filter(|x| x.0 == e)
                .map(|x| FileItem::Edge(x.1))
                .collect(),
            &Item::Vertex(v) => w.vertices[part][o.body]
                .iter()
                .filter(|x| x.0 == v)
                .map(|x| FileItem::Vertex(x.1))
                .collect(),
            Item::Construction(_) | Item::Curves(_) | Item::Curve { .. } => return Err(()),
        })
    });
    assert!(left.is_empty());
    got
}

pub(super) fn named<'e>(ex: &'e Exchange, kind: &str) -> Vec<(u64, &'e Instance)> {
    ex.instances().filter(|(_, e)| e.has(kind)).collect()
}

/// The items the usages of `aspect` name.
fn used(ex: &Exchange, aspect: u64) -> Vec<u64> {
    let mut out = Vec::new();
    for (_, u) in ex.instances() {
        if matches!(
            u.name(),
            "GEOMETRIC_ITEM_SPECIFIC_USAGE" | "ITEM_IDENTIFIED_REPRESENTATION_USAGE"
        ) && u.params()[2].as_ref_id() == Some(aspect)
        {
            match &u.params()[4] {
                Param::Typed { name, value } if name == "SET_REPRESENTATION_ITEM" => {
                    out.extend(value.as_list().unwrap().iter().map(rid));
                }
                p => out.push(rid(p)),
            }
        }
    }
    out
}

fn kind(ex: &Exchange, id: u64) -> &str {
    get(ex, id).name()
}

/// The value of a measure item, as written.
fn value(ex: &Exchange, id: u64) -> f64 {
    get(ex, id).record("MEASURE_WITH_UNIT").unwrap()[0]
        .as_f64()
        .unwrap()
}

/// The pin's `the_pmi_the_writer_writes_reads_back_as_given`: everything written reads back as
/// given, on the file's own `ADVANCED_FACE`, `EDGE_CURVE` and `VERTEX_POINT` ids, with nothing
/// left out.
#[test]
fn the_pmi_written_reads_back_as_given_on_the_files_entities() {
    let (bodies, pmi) = every_kind();
    let w = export(&bodies, pmi.clone()).unwrap();
    let got = read_pmi(&parse(&w.clone().into_parts().0.text).unwrap().exchange);
    assert_eq!(got.skipped, vec![]);
    assert_eq!(got.parts.len(), 1);
    assert_eq!(got.parts[0].pmi, on_file(&w, &pmi));
    // circular_runout_tolerance has no attribute of its own in the long form (SolidCraft
    // writes a trailing `$`): name, description, magnitude, target, datum system.
    let ex = w.clone().into_parts().0.exchange;
    let runout = named(&ex, "CIRCULAR_RUNOUT_TOLERANCE");
    assert_eq!(runout.len(), 1);
    assert_eq!(runout[0].1.params().len(), 5);
}

/// User attributes on every face the records are on, and on the part, change nothing of the PMI:
/// each record reads back as given, none is listed as skipped or read in part, and the import
/// calls nothing unused.
#[test]
fn attributes_beside_pmi_leave_its_records_as_they_are() {
    let (bodies, pmi) = every_kind();
    let coated = |b: &Brep| {
        let faces = b.faces().map(|f| f.id());
        let coat = Value::Text("ZnNi".into());
        faces
            .map(|f| (f, Attribute::new("coating", coat.clone())))
            .collect::<Vec<_>>()
    };
    let coats: Vec<_> = bodies.iter().map(coated).collect();
    let part = Part {
        name: "Part",
        bodies: bodies
            .iter()
            .zip(&coats)
            .map(|(b, face_attributes)| Body {
                face_attributes,
                ..Body::new("Body", b)
            })
            .collect(),
        attributes: vec![Attribute::new("checked", Value::Boolean(true))],
        pmi: pmi.clone(),
        ..Part::default()
    };
    let opts = WriteOptions::default().refusing_unwritable();
    let w = run(|cx| write(&[part], 0, &opts, cx)).unwrap();
    let ex = parse(&w.clone().into_parts().0.text).unwrap().exchange;
    let got = read_pmi(&ex);
    assert_eq!((got.skipped, got.partial), (vec![], vec![]));
    assert_eq!(got.parts.len(), 1);
    assert_eq!(got.parts[0].pmi, on_file(&w, &pmi));
    assert_all_used(&read(&ex, &ReadOptions::default()).unwrap().report);
    let found = attributes::read(&ex, &attributes::Limits::default());
    let faces: usize = coats.iter().map(Vec::len).sum();
    assert_eq!(found.attributes.len(), faces + 1);
    assert_eq!(found.left_out, []);
}

/// The pin's `the_pmi_of_an_export_reads_back_on_the_imported_bodies` and the gdt test
/// `step_insert_with_pmi_brings_the_datums_and_frames_an_export_wrote_back_in`: export,
/// import, read: every record comes back on the imported items that came from the ones it was
/// written on, and writes again as it was.
#[test]
fn the_pmi_of_a_write_comes_back_on_the_imported_bodies_and_writes_again() {
    let (bodies, pmi) = every_kind();
    let w = export(&bodies, pmi.clone()).unwrap();
    let (ex, imp) = read_back(&w.clone().into_parts().0.text);
    let got = read_pmi(&ex);
    let (back, left) = first_on_bodies(&got, &imp.built);
    assert_eq!(left, vec![]);
    // Each imported item named by the file entity it came from.
    let (to_file, _) = back.map(|o: &On| -> Result<Vec<FileItem>, ()> {
        let b = &imp.built[o.body];
        Ok(match &o.item {
            &Item::Face(f) => b
                .faces
                .iter()
                .filter(|x| x.1 == f)
                .map(|x| FileItem::Face(x.0))
                .collect(),
            Item::CentreOf(_) | Item::Construction(_) | Item::Curves(_) | Item::Curve { .. } => {
                unreachable!("none is written here")
            }
            &Item::Centre(f) => b
                .faces
                .iter()
                .filter(|x| x.1 == f)
                .map(|x| FileItem::Centre(x.0))
                .collect(),
            &Item::Edge(e) => b
                .edges
                .iter()
                .filter(|x| x.1 == e)
                .map(|x| FileItem::Edge(x.0))
                .collect(),
            &Item::Vertex(v) => b
                .vertices
                .iter()
                .filter(|x| x.1 == v)
                .map(|x| FileItem::Vertex(x.0))
                .collect(),
        })
    });
    assert_eq!(to_file, on_file(&w, &pmi));
    // The imported bodies with what came back write the same records again.
    let built: Vec<Brep> = imp.built.iter().map(|b| b.body.clone()).collect();
    let again = export(&built, back).unwrap();
    let reread = read_pmi(&parse(&again.clone().into_parts().0.text).unwrap().exchange);
    assert_eq!(reread.skipped, vec![]);
    let p = &reread.parts[0].pmi;
    assert_eq!(
        p.datums
            .iter()
            .map(|d| d.letters.as_str())
            .collect::<Vec<_>>(),
        ["A", "B"]
    );
    assert_eq!(
        p.dimensions[0].datum.as_deref(),
        Some("C"),
        "datum C is its size's"
    );
    assert_eq!(
        p.tolerances
            .iter()
            .map(|t| t.name.as_str())
            .collect::<Vec<_>>(),
        ["F1", "F2", "F3", "F4", "F5", "F6"]
    );
    assert_eq!(p.dimensions.len(), pmi.dimensions.len());
}

/// An application holds the PMI on items of its own, here names it gives to faces, edges, a vertex
/// and an axis. Its records go onto the bodies for the write, and what the file brings back goes
/// onto its names again: the same records, whatever they hold. Among them are a composite
/// tolerance of three frames, a zone of unknown form, a common datum and two datum targets.
#[test]
fn an_applications_own_items_come_back_from_a_file_as_they_were() {
    use std::collections::BTreeMap;

    let (bodies, mut given) = every_kind();
    let at = |axis, v| on(0, Item::Face(plane(&bodies[0], axis, v)));
    let position = |name: &str, value, datums, lower| Tolerance {
        lower,
        ..tol(
            ToleranceKind::Position,
            name,
            value,
            Zone::Diameter,
            None,
            datums,
            vec![at(0, 40.0)],
        )
    };
    let common = Compartment::new(vec![one("A", None), one("B", None)]);
    let bottom = position("bottom", 0.1, vec![], vec![]);
    let middle = position("middle", 0.2, vec![to("A", None)], vec![bottom]);
    let whole = position("top", 0.4, vec![common], vec![middle]);
    let unknown = Tolerance {
        zone: Zone::Unknown,
        lower: vec![],
        ..position("unknown zone", 0.3, vec![to("A", None)], vec![])
    };
    given.tolerances.extend([whole, unknown]);
    let shapes = [
        TargetShape::Point,
        TargetShape::Rectangle {
            length: 6.0,
            width: 3.0,
        },
    ];
    for (id, x, shape) in [("1", 10.0, shapes[0]), ("2", 25.0, shapes[1])] {
        given.targets.push(Target {
            datum: "A".into(),
            id: id.into(),
            kind: TargetKind::Placed {
                shape,
                at: frame([x, 15.0, 0.0], [0.0, 0.0, -1.0], [1.0, 0.0, 0.0]),
                on: vec![at(2, 0.0)],
                movable: None,
            },
        });
    }

    // Every item the records name, by a name of the application's.
    let mut names = BTreeMap::<On, String>::new();
    let (mine, left) = given.map(|o| -> Result<Vec<String>, ()> {
        let n = names.len();
        let name = names
            .entry(o.clone())
            .or_insert_with(|| format!("item {n}"));
        Ok(vec![name.clone()])
    });
    assert_eq!(left, vec![]);
    let item: BTreeMap<&str, On> = names.iter().map(|(o, n)| (n.as_str(), o.clone())).collect();

    let (to_write, left) = mine.map(|n| {
        item.get(n.as_str())
            .map(|o| vec![o.clone()])
            .ok_or_else(|| n.clone())
    });
    assert_eq!(left, vec![]);
    assert_eq!(to_write, given);
    let w = export(&bodies, to_write).unwrap();
    let got = read_pmi(&parse(&w.clone().into_parts().0.text).unwrap().exchange);
    assert_eq!(got.skipped, vec![]);

    // The file's entities, by the application's names of what was written as them.
    let of_file: BTreeMap<FileItem, &String> = names
        .iter()
        .map(|(o, n)| {
            let single = Pmi {
                datums: vec![Datum {
                    letters: "A".into(),
                    items: vec![o.clone()],
                }],
                ..Pmi::default()
            };
            (on_file(&w, &single).datums[0].items[0].clone(), n)
        })
        .collect();
    assert_eq!(of_file.len(), names.len());
    let (back, left) = got.parts[0].pmi.map(|i| {
        of_file
            .get(i)
            .map(|n| vec![(*n).clone()])
            .ok_or_else(|| i.clone())
    });
    assert_eq!(left, vec![]);
    assert_eq!(back, mine);
}

/// The pin's `a_file_without_pmi_reads_none_and_what_cannot_be_read_is_listed`: a file with no
/// PMI reads as none; carried onto the block alone, what is on the pins is left out and said,
/// the rest still read.
#[test]
fn a_file_without_pmi_reads_none_and_what_did_not_come_in_is_listed() {
    let (bodies, pmi) = every_kind();
    let plain = export(&bodies, Pmi::default()).unwrap();
    assert_eq!(
        read_pmi(&parse(&plain.clone().into_parts().0.text).unwrap().exchange),
        Read::default()
    );
    let w = export(&bodies, pmi).unwrap();
    let (ex, imp) = read_back(&w.clone().into_parts().0.text);
    let block: Vec<_> = imp
        .built
        .into_iter()
        .filter(|b| b.faces.len() == 6)
        .collect();
    assert_eq!(block.len(), 1);
    let (back, left) = first_on_bodies(&read_pmi(&ex), &block);
    assert_eq!(back.datums.len(), 2);
    assert_eq!(
        back.tolerances
            .iter()
            .map(|t| t.name.as_str())
            .collect::<Vec<_>>(),
        ["F1", "F2", "F4", "F5", "F6"]
    );
    assert_eq!(back.dimensions.len(), 3);
    assert_eq!(left.len(), 4, "{left:?}");
    assert!(
        left.iter().any(|l| l.0 == Record::Tolerance(2)),
        "F3 is on a pin: {left:?}"
    );
}

/// gdt `step_export_with_pmi_writes_datums_and_frames_on_their_faces_and_lists_the_rest`:
/// datums and frames are written on the faces they control (a position on a hole's cylinder
/// face, a datum on an edge's `EDGE_CURVE`), Ⓜ as a modifier, and the file still imports as
/// the same body. A datum's name is empty (WR4) and its letters its identification.
#[test]
fn datums_and_frames_are_written_on_their_faces_and_the_file_imports_the_same() {
    let plate = block([0.0; 3], [80.0, 40.0, 30.0]);
    let hole = scx_make::cylinder(
        &at([40.0, 20.0, -1.0]),
        mm(6.0),
        mm(32.0),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let b = run(|cx| boolean(&plate, &hole, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let face = |axis, v| on(0, Item::Face(plane(&b, axis, v)));
    let pmi = Pmi {
        datums: vec![
            Datum {
                letters: "A".into(),
                items: vec![face(2, 0.0)],
            },
            Datum {
                letters: "B".into(),
                items: vec![face(0, 0.0)],
            },
            Datum {
                letters: "C".into(),
                items: vec![face(1, 0.0)],
            },
            Datum {
                letters: "D".into(),
                items: vec![on(
                    0,
                    Item::Edge(edge(&b, |p| {
                        (p[2] - 30.0).abs() < 1e-9 && (p[1] - 40.0).abs() < 1e-9
                    })),
                )],
            },
        ],
        tolerances: vec![
            tol(
                ToleranceKind::Flatness,
                "",
                0.05,
                Zone::Width,
                None,
                vec![],
                vec![face(2, 0.0)],
            ),
            tol(
                ToleranceKind::Perpendicularity,
                "",
                0.1,
                Zone::Width,
                None,
                vec![to("A", None)],
                vec![face(0, 0.0)],
            ),
            tol(
                ToleranceKind::Position,
                "",
                0.2,
                Zone::Diameter,
                Some(Material::Maximum),
                vec![to("A", None), to("B", None), to("C", None)],
                vec![on(0, Item::Face(cylinders(&b)[0].1))],
            ),
        ],
        ..Pmi::default()
    };
    let w = export(std::slice::from_ref(&b), pmi).unwrap();
    let ex = &w.clone().into_parts().0.exchange;
    for (entity, count) in [
        ("DATUM_FEATURE", 4),
        ("DATUM", 4),
        ("FLATNESS_TOLERANCE", 1),
        ("PERPENDICULARITY_TOLERANCE", 1),
        ("POSITION_TOLERANCE", 1),
        ("DATUM_SYSTEM", 2),
        ("DATUM_REFERENCE_COMPARTMENT", 4),
        ("TOLERANCE_ZONE", 1),
    ] {
        assert_eq!(named(ex, entity).len(), count, "{entity}");
    }
    assert!(
        w.clone()
            .into_parts()
            .0
            .text
            .contains("GEOMETRIC_TOLERANCE_WITH_MODIFIERS((.MAXIMUM_MATERIAL_REQUIREMENT.))")
    );
    for (_, d) in named(ex, "DATUM") {
        assert_eq!(d.params()[0].as_str(), Some(""), "WR4");
        assert_eq!(d.params()[3].as_enum(), Some("F"), "WR3");
    }
    // The position is on the hole's cylinder face; datum D on an EDGE_CURVE.
    let (_, pos) = named(ex, "POSITION_TOLERANCE")[0];
    let target = rid(&pos.record("GEOMETRIC_TOLERANCE").unwrap()[3]);
    let faces = used(ex, target);
    assert_eq!(faces.len(), 1);
    assert_eq!(
        kind(ex, rid(&get(ex, faces[0]).params()[2])),
        "CYLINDRICAL_SURFACE"
    );
    let d_feature = named(ex, "DATUM_FEATURE")[3].0;
    assert_eq!(
        used(ex, d_feature)
            .iter()
            .map(|i| kind(ex, *i))
            .collect::<Vec<_>>(),
        ["EDGE_CURVE"]
    );
    let (_, imp) = read_back(&w.clone().into_parts().0.text);
    assert_eq!(imp.built.len(), 1);
    close(measure(&imp.built[0].body).0, measure(&b).0, 1e-9);
    // Without PMI there is none.
    let plain = export(std::slice::from_ref(&b), Pmi::default()).unwrap();
    assert!(!plain.clone().into_parts().0.text.contains("DATUM"));
}

/// gdt `step_export_with_pmi_writes_datums_and_frames_on_edges_on_their_edge_curves`: a datum
/// and a straightness frame on model edges each have one usage, of an `EDGE_CURVE`, the
/// frame's a different one from the datum's.
#[test]
fn a_datum_and_a_frame_on_edges_are_written_on_their_edge_curves() {
    let b = block([0.0; 3], [40.0, 30.0, 10.0]);
    let left = edge(&b, |p| p[0].abs() < 1e-9 && p[1].abs() < 1e-9);
    let bottom = edge(&b, |p| p[2].abs() < 1e-9 && p[1].abs() < 1e-9);
    let pmi = Pmi {
        datums: vec![Datum {
            letters: "A".into(),
            items: vec![on(0, Item::Edge(left))],
        }],
        tolerances: vec![tol(
            ToleranceKind::Straightness,
            "",
            0.01,
            Zone::Width,
            None,
            vec![],
            vec![on(0, Item::Edge(bottom))],
        )],
        ..Pmi::default()
    };
    let w = export(std::slice::from_ref(&b), pmi).unwrap();
    let ex = &w.clone().into_parts().0.exchange;
    let datum = used(ex, named(ex, "DATUM_FEATURE")[0].0);
    let (_, t) = named(ex, "STRAIGHTNESS_TOLERANCE")[0];
    let frame = used(ex, rid(&t.params()[3]));
    assert_eq!((datum.len(), frame.len()), (1, 1));
    assert_ne!(datum, frame);
    for id in datum.iter().chain(&frame) {
        assert_eq!(kind(ex, *id), "EDGE_CURVE");
    }
    // The datum's edge is the one at x = 0, y = 0 running along z.
    let ends: Vec<V> = get(ex, datum[0]).params()[1..3]
        .iter()
        .map(|p| vertex_point(ex, rid(p)))
        .collect();
    assert!(
        ends.iter().all(|p| p[0].abs() < 1e-9 && p[1].abs() < 1e-9),
        "{ends:?}"
    );
}

fn vertex_point(ex: &Exchange, id: u64) -> V {
    super::vertex(ex, id)
}

/// gdt `step_export_with_pmi_writes_a_datum_on_a_size_as_a_size_with_datum_feature`: a datum
/// on a hole's Ø is one `DIMENSIONAL_SIZE_WITH_DATUM_FEATURE` whose `applies_to` is itself
/// (WR1), no separate datum feature or size, and a frame names that datum.
#[test]
fn a_datum_on_a_size_is_one_size_with_datum_feature_that_applies_to_itself() {
    let plate = block([0.0; 3], [80.0, 40.0, 30.0]);
    let hole = scx_make::cylinder(
        &at([40.0, 20.0, -1.0]),
        mm(6.0),
        mm(32.0),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let b = run(|cx| boolean(&plate, &hole, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let pmi = Pmi {
        dimensions: vec![dim(
            Measured::Size {
                size: Size::Diameter,
                items: vec![on(0, Item::Face(cylinders(&b)[0].1))],
            },
            12.0,
            None,
            None,
            Some("E"),
        )],
        tolerances: vec![tol(
            ToleranceKind::Perpendicularity,
            "",
            0.1,
            Zone::Width,
            None,
            vec![to("E", None)],
            vec![on(0, Item::Face(plane(&b, 2, 0.0)))],
        )],
        ..Pmi::default()
    };
    let w = export(std::slice::from_ref(&b), pmi.clone()).unwrap();
    let ex = &w.clone().into_parts().0.exchange;
    let sized = named(ex, "DIMENSIONAL_SIZE_WITH_DATUM_FEATURE");
    let [(id, e)] = sized.as_slice() else {
        panic!("one: {}", w.clone().into_parts().0.text)
    };
    assert_eq!(e.params()[4].as_ref_id(), Some(*id), "applies_to is itself");
    assert_eq!(e.params()[5].as_str(), Some("diameter"));
    assert_eq!(e.params()[3].as_enum(), Some("T"));
    assert_eq!(
        ex.instances()
            .filter(|(_, e)| e.name() == "DATUM_FEATURE")
            .count(),
        0
    );
    assert_eq!(
        ex.instances()
            .filter(|(_, e)| e.name() == "DIMENSIONAL_SIZE")
            .count(),
        0
    );
    assert_eq!(named(ex, "DATUM").len(), 1);
    let got = read_pmi(ex);
    assert_eq!(got.skipped, vec![]);
    assert_eq!(got.parts[0].pmi.dimensions[0].datum.as_deref(), Some("E"));
    assert_eq!(pmi.tolerances[0].datums, vec![to("E", None)]);
    assert_eq!(got.parts[0].pmi, on_file(&w, &pmi));
    assert_eq!(read_back(&w.clone().into_parts().0.text).1.built.len(), 1);
}

/// gdt `step_export_with_pmi_writes_an_angle_between_two_model_edges`: the 90° +0.5°/-0.25°
/// between a box's vertical side edge and its bottom front edge is an `ANGULAR_LOCATION`
/// between those very edges, value and limits in radians, `.SMALL.`.
#[test]
fn an_angle_between_two_edges_is_an_angular_location_in_radians() {
    let b = block([0.0; 3], [40.0, 30.0, 10.0]);
    let side = edge(&b, |p| p[0].abs() < 1e-9 && p[1].abs() < 1e-9);
    let bottom = edge(&b, |p| p[2].abs() < 1e-9 && p[1].abs() < 1e-9);
    let pmi = Pmi {
        dimensions: vec![dim(
            Measured::Angle {
                from: vec![on(0, Item::Edge(side))],
                to: vec![on(0, Item::Edge(bottom))],
            },
            PI / 2.0,
            Some(Limits::Deviations {
                upper: 0.5f64.to_radians(),
                lower: -0.25f64.to_radians(),
            }),
            None,
            None,
        )],
        ..Pmi::default()
    };
    let w = export(std::slice::from_ref(&b), pmi).unwrap();
    let ex = &w.clone().into_parts().0.exchange;
    let (id, loc) = named(ex, "ANGULAR_LOCATION")[0];
    assert_eq!(loc.params()[4].as_enum(), Some("SMALL"));
    let ends: Vec<Vec<V>> = [2, 3]
        .iter()
        .map(|k| {
            let items = used(ex, rid(&loc.params()[*k]));
            assert_eq!(items.len(), 1);
            assert_eq!(kind(ex, items[0]), "EDGE_CURVE");
            get(ex, items[0]).params()[1..3]
                .iter()
                .map(|p| vertex_point(ex, rid(p)))
                .collect()
        })
        .collect();
    let vertical = |e: &Vec<V>| (e[0][2] - e[1][2]).abs() > 9.0;
    assert_eq!(ends.iter().map(vertical).collect::<Vec<_>>(), [true, false]);
    let (_, dcr) = named(ex, "DIMENSIONAL_CHARACTERISTIC_REPRESENTATION")
        .into_iter()
        .find(|(_, d)| rid(&d.params()[0]) == id)
        .unwrap();
    let nominal = rid(&get(ex, rid(&dcr.params()[1])).params()[1]
        .as_list()
        .unwrap()[0]);
    assert!(get(ex, nominal).has("PLANE_ANGLE_MEASURE_WITH_UNIT"));
    close(value(ex, nominal), PI / 2.0, 1e-15);
    let (_, range) = named(ex, "TOLERANCE_VALUE")[0];
    let limits: Vec<f64> = range.params().iter().map(|p| value(ex, rid(p))).collect();
    assert!(
        (limits[0] + 0.25f64.to_radians()).abs() < 1e-15
            && (limits[1] - 0.5f64.to_radians()).abs() < 1e-15,
        "{limits:?}"
    );
}

/// gdt `step_export_with_pmi_writes_plane_dimensions_on_their_faces_and_edges`: a hole's
/// Ø12 +0.1/-0.05 is a diameter size on its cylinder face, the 80 ±0.2 between the box's side
/// edges a linear distance between those edges, a corner-to-corner height a distance between
/// `VERTEX_POINT`s; then the Ø with class H7 is a limits-and-fits tolerance and a basic 80 is
/// qualified theoretical with no tolerance.
#[test]
fn plane_dimensions_are_written_on_their_faces_edges_and_vertices() {
    let plate = block([0.0; 3], [80.0, 40.0, 30.0]);
    let hole = scx_make::cylinder(
        &at([40.0, 20.0, -1.0]),
        mm(6.0),
        mm(32.0),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let b = run(|cx| boolean(&plate, &hole, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let left = edge(&b, |p| p[0].abs() < 1e-9 && p[1].abs() < 1e-9);
    let right = edge(&b, |p| (p[0] - 80.0).abs() < 1e-9 && p[1].abs() < 1e-9);
    let (low, high) = (vertex(&b, [0.0; 3]), vertex(&b, [0.0, 0.0, 30.0]));
    let hole_face = on(0, Item::Face(cylinders(&b)[0].1));
    let dims = |diameter: Option<Limits>, width: (Option<Limits>, Option<Qualifier>)| Pmi {
        dimensions: vec![
            dim(
                Measured::Size {
                    size: Size::Diameter,
                    items: vec![hole_face.clone()],
                },
                12.0,
                diameter,
                None,
                None,
            ),
            dim(
                Measured::Distance {
                    location: Location::Linear,
                    from: vec![on(0, Item::Edge(left))],
                    to: vec![on(0, Item::Edge(right))],
                },
                80.0,
                width.0,
                width.1,
                None,
            ),
            dim(
                Measured::Distance {
                    location: Location::Linear,
                    from: vec![on(0, Item::Vertex(low))],
                    to: vec![on(0, Item::Vertex(high))],
                },
                30.0,
                None,
                None,
                None,
            ),
        ],
        ..Pmi::default()
    };
    let w = export(
        std::slice::from_ref(&b),
        dims(
            Some(Limits::Deviations {
                upper: 0.1,
                lower: -0.05,
            }),
            (
                Some(Limits::Deviations {
                    upper: 0.2,
                    lower: -0.2,
                }),
                None,
            ),
        ),
    )
    .unwrap();
    let ex = &w.clone().into_parts().0.exchange;
    let sizes = named(ex, "DIMENSIONAL_SIZE");
    assert_eq!(sizes.len(), 1);
    assert_eq!(sizes[0].1.params()[1].as_str(), Some("diameter"));
    let faces = used(ex, rid(&sizes[0].1.params()[0]));
    assert!(!faces.is_empty() && faces.iter().all(|f| kind(ex, *f) == "ADVANCED_FACE"));
    let locations = named(ex, "DIMENSIONAL_LOCATION");
    assert_eq!(locations.len(), 2);
    for k in [2, 3] {
        let edges = used(ex, rid(&locations[0].1.params()[k]));
        assert_eq!(
            edges.iter().map(|i| kind(ex, *i)).collect::<Vec<_>>(),
            ["EDGE_CURVE"]
        );
        let corners = used(ex, rid(&locations[1].1.params()[k]));
        assert_eq!(
            corners.iter().map(|i| kind(ex, *i)).collect::<Vec<_>>(),
            ["VERTEX_POINT"]
        );
    }
    let xs: Vec<f64> = [2, 3]
        .iter()
        .map(|k| {
            vertex_point(
                ex,
                rid(&get(ex, used(ex, rid(&locations[0].1.params()[*k]))[0]).params()[1]),
            )[0]
        })
        .collect();
    assert_eq!(xs, [0.0, 80.0]);
    assert_eq!(named(ex, "PLUS_MINUS_TOLERANCE").len(), 2);
    let mut limits: Vec<f64> = named(ex, "TOLERANCE_VALUE")
        .iter()
        .flat_map(|(_, t)| {
            t.params()
                .iter()
                .map(|p| value(ex, rid(p)))
                .collect::<Vec<_>>()
        })
        .collect();
    limits.sort_by(f64::total_cmp);
    assert_eq!(limits, [-0.2, -0.05, 0.1, 0.2]);
    // H7 and a basic 80.
    let w = export(
        std::slice::from_ref(&b),
        dims(
            Some(Limits::Fit {
                deviation: "H".into(),
                grade: "7".into(),
            }),
            (None, Some(Qualifier::Theoretical)),
        ),
    )
    .unwrap();
    assert!(
        w.clone()
            .into_parts()
            .0
            .text
            .contains("LIMITS_AND_FITS('H','hole','7','')"),
        "{}",
        w.clone().into_parts().0.text
    );
    assert!(
        w.clone()
            .into_parts()
            .0
            .text
            .contains("DESCRIPTIVE_REPRESENTATION_ITEM('dimensional note','theoretical')")
    );
    assert_eq!(
        (
            w.clone()
                .into_parts()
                .0
                .text
                .matches("PLUS_MINUS_TOLERANCE(")
                .count(),
            w.clone()
                .into_parts()
                .0
                .text
                .matches("TOLERANCE_VALUE(")
                .count()
        ),
        (1, 0)
    );
    let got = read_pmi(&w.clone().into_parts().0.exchange);
    assert_eq!(got.skipped, vec![]);
    assert_eq!(
        got.parts[0].pmi.dimensions[1].qualifier,
        Some(Qualifier::Theoretical)
    );
}

/// The representation `rep`'s context, which must have its lengths in millimetres.
fn millimetres(ex: &Exchange, rep: u64) -> u64 {
    let ctx = rid(&get(ex, rep).params()[2]);
    let units = &get(ex, ctx).record("GLOBAL_UNIT_ASSIGNED_CONTEXT").unwrap()[0];
    let length = units
        .as_list()
        .unwrap()
        .iter()
        .map(|u| get(ex, rid(u)))
        .find(|u| u.has("LENGTH_UNIT"))
        .unwrap();
    let si = length.record("SI_UNIT").unwrap();
    assert_eq!(
        (si[0].as_enum(), si[1].as_enum()),
        (Some("MILLI"), Some("METRE"))
    );
    ctx
}

/// gdt `step_export_with_pmi_writes_a_distance_from_a_hole_s_centre_on_its_axis`: a distance
/// from a hole's centre to a side face ends on the hole's centre: a centre of symmetry derived
/// from its cylinder face and identified with the hole's axis, an `AXIS1_PLACEMENT` in
/// constructive geometry of the shape that holds the face (RP 4.1 §5.1.4). The plate stands
/// square at the origin, then off it with its z along (0.48, 0.6, 0.64): each time the axis is
/// the line through the plate's own (40, 15) along its z, in the file's millimetres, and the one
/// dimension reads back as written, on the file and on the imported body.
#[test]
fn a_distance_from_a_holes_centre_ends_on_the_axis_its_centre_is_identified_with() {
    let square = at([0.0; 3]);
    let turned = frame([100.0, -20.0, 7.0], [0.48, 0.6, 0.64], [0.8, 0.0, -0.6]);
    for place in [square, turned] {
        let cx = || PlainCx::new();
        let size = [80.0, 40.0, 30.0].map(mm);
        let plate = scx_make::block(&place, size, &mut cx().cx(&doc())).unwrap();
        let base = place.to_world(Point3::new(40.0, 15.0, -1.0));
        let foot = Frame::new(base, *place.z(), *place.x()).unwrap();
        let hole = scx_make::cylinder(&foot, mm(6.0), mm(32.0), &mut cx().cx(&doc())).unwrap();
        let b = run(|cx| boolean(&plate.body, &hole.body, BooleanOp::Subtract, cx))
            .unwrap()
            .body;
        // The side face the distance ends on: the plate's x = 0.
        let side = b
            .faces()
            .find(|f| match f.surface() {
                Surface::Plane(p) => {
                    let o = place.to_local(p.frame().origin());
                    let n = place.dir_to_local(*p.frame().z());
                    o.x.abs() < 1e-9 && (n.x.abs() - 1.0).abs() < 1e-12
                }
                _ => false,
            })
            .unwrap()
            .id();
        let pmi = Pmi {
            dimensions: vec![dim(
                Measured::Distance {
                    location: Location::Linear,
                    from: vec![on(0, Item::Centre(cylinders(&b)[0].1))],
                    to: vec![on(0, Item::Face(side))],
                },
                40.0,
                None,
                None,
                None,
            )],
            ..Pmi::default()
        };
        let w = export(std::slice::from_ref(&b), pmi.clone()).unwrap();
        let file = w.clone().into_parts().0;
        let ex = &file.exchange;
        let (_, loc) = named(ex, "DIMENSIONAL_LOCATION")[0];
        let centre = rid(&loc.params()[2]);
        assert_eq!(kind(ex, centre), "CENTRE_OF_SYMMETRY");
        let [(_, derive)] = named(ex, "SHAPE_ASPECT_DERIVING_RELATIONSHIP")[..] else {
            panic!("one derivation");
        };
        assert_eq!(rid(&derive.params()[2]), centre);
        let source = used(ex, rid(&derive.params()[3]));
        let [face] = source[..] else {
            panic!("one face: {source:?}");
        };
        let surface = get(ex, rid(&get(ex, face).params()[2]));
        assert_eq!(surface.name(), "CYLINDRICAL_SURFACE");

        // The centre's own usage: the axis, an item of the constructive geometry, which the
        // representation holding the face's solid is related to, in one context.
        let [(axis, placed)] = named(ex, "AXIS1_PLACEMENT")[..] else {
            panic!("one axis");
        };
        assert_eq!(used(ex, centre), [axis]);
        let [(rep, held)] = named(ex, "CONSTRUCTIVE_GEOMETRY_REPRESENTATION")[..] else {
            panic!("one constructive representation");
        };
        let items = |e: &Instance| -> Vec<u64> {
            e.params()[1].as_list().unwrap().iter().map(rid).collect()
        };
        assert_eq!(items(held), [axis]);
        let by = named(ex, "GEOMETRIC_ITEM_SPECIFIC_USAGE");
        let usage = by.iter().find(|u| rid(&u.1.params()[2]) == centre);
        assert_eq!(rid(&usage.unwrap().1.params()[3]), rep);
        let [(_, tie)] = named(ex, "CONSTRUCTIVE_GEOMETRY_REPRESENTATION_RELATIONSHIP")[..] else {
            panic!("one relationship");
        };
        let shape = rid(&tie.params()[2]);
        assert_eq!(rid(&tie.params()[3]), rep);
        assert_eq!(kind(ex, shape), "ADVANCED_BREP_SHAPE_REPRESENTATION");
        let [(solid, _)] = named(ex, "MANIFOLD_SOLID_BREP")[..] else {
            panic!("one solid");
        };
        assert!(items(get(ex, shape)).contains(&solid));
        assert_eq!(millimetres(ex, rep), millimetres(ex, shape));

        // The line: through the plate's (40, 15), along its z.
        let point = reals(&get(ex, rid(&placed.params()[1])).params()[1]);
        let along = reals(&get(ex, rid(&placed.params()[2])).params()[1]);
        let local = place.to_local(Point3::new(point[0], point[1], point[2]));
        let dir = place.dir_to_local(Vec3::new(along[0], along[1], along[2]));
        assert!((local.x - 40.0).abs() < 1e-9, "{local:?}");
        assert!((local.y - 15.0).abs() < 1e-9, "{local:?}");
        assert!(
            dir.x.abs() < 1e-12 && dir.y.abs() < 1e-12 && (dir.z.abs() - 1.0).abs() < 1e-12,
            "{dir:?}"
        );

        // Read back: the one dimension, on the file's entities and on the imported body, where
        // the centre's face has the same axis.
        let got = read_pmi(ex);
        assert_eq!(got.skipped, vec![]);
        assert_eq!(got.parts.len(), 1);
        assert_eq!(got.parts[0].pmi, on_file(&w, &pmi));
        let (_, back) = read_back(&file.text);
        let (carried, left) = first_on_bodies(&got, &back.built);
        assert_eq!(left, vec![]);
        let [d] = &carried.dimensions[..] else {
            panic!("one dimension");
        };
        let Measured::Distance { from, .. } = &d.measured else {
            panic!("a distance");
        };
        let [
            On {
                body: 0,
                item: Item::Centre(f),
            },
        ] = from[..]
        else {
            panic!("one centre: {from:?}");
        };
        let Surface::Cylinder(c) = back.built[0].body.face(f).unwrap().surface() else {
            panic!("a cylinder");
        };
        let o = place.to_local(c.frame().origin());
        assert!(
            (o.x - 40.0).abs() < 1e-9 && (o.y - 15.0).abs() < 1e-9,
            "{o:?}"
        );
    }
}

/// gdt `step_export_with_pmi_writes_a_counted_diameter_on_a_pattern_of_like_holes`: a `2X Ø8`
/// is one `DIMENSIONAL_SIZE` on a `COMPOSITE_GROUP_SHAPE_ASPECT` described as `pattern of
/// features`, related to one aspect per hole, each the faces of one Ø8 cylinder. (Finding the
/// like holes is the caller's: SolidCraft's `step_pmi`.)
#[test]
fn a_counted_diameter_is_a_size_of_a_pattern_of_its_holes() {
    let mut b = block([0.0; 3], [80.0, 40.0, 30.0]);
    for x in [15.0, 65.0] {
        let hole = scx_make::cylinder(
            &at([x, 20.0, -1.0]),
            mm(4.0),
            mm(32.0),
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap()
        .body;
        b = run(|cx| boolean(&b, &hole, BooleanOp::Subtract, cx))
            .unwrap()
            .body;
    }
    let holes = cylinders(&b);
    assert_eq!(holes.len(), 2);
    let pmi = Pmi {
        dimensions: vec![dim(
            Measured::Pattern {
                size: Size::Diameter,
                features: holes.iter().map(|h| vec![on(0, Item::Face(h.1))]).collect(),
            },
            8.0,
            None,
            None,
            None,
        )],
        ..Pmi::default()
    };
    let w = export(std::slice::from_ref(&b), pmi.clone()).unwrap();
    let ex = &w.clone().into_parts().0.exchange;
    let groups = named(ex, "COMPOSITE_GROUP_SHAPE_ASPECT");
    let [(group, g)] = groups.as_slice() else {
        panic!("one pattern")
    };
    assert_eq!(g.params()[1].as_str(), Some("pattern of features"));
    let sizes = named(ex, "DIMENSIONAL_SIZE");
    assert_eq!(
        sizes
            .iter()
            .map(|(_, d)| d.params()[0].as_ref_id())
            .collect::<Vec<_>>(),
        [Some(*group)]
    );
    let members: Vec<u64> = named(ex, "SHAPE_ASPECT_RELATIONSHIP")
        .iter()
        .filter(|(_, r)| r.params()[2].as_ref_id() == Some(*group))
        .map(|(_, r)| rid(&r.params()[3]))
        .collect();
    assert_eq!(members.len(), 2);
    for m in members {
        let faces = used(ex, m);
        assert!(!faces.is_empty());
        for f in faces {
            let surface = get(ex, rid(&get(ex, f).params()[2]));
            assert_eq!(surface.name(), "CYLINDRICAL_SURFACE");
            assert!((surface.params()[2].as_f64().unwrap() - 4.0).abs() < 1e-9);
        }
    }
    assert_eq!(read_pmi(ex).parts[0].pmi, on_file(&w, &pmi));
}

/// A feature of several faces is one usage of the set (UR2: one usage per representation and
/// aspect), and equal datum systems are one system, each system named apart (UR1).
#[test]
fn a_feature_of_several_faces_is_one_usage_and_equal_datum_systems_are_one() {
    let b = block([0.0; 3], [40.0, 30.0, 10.0]);
    let face = |axis, v| on(0, Item::Face(plane(&b, axis, v)));
    let pmi = Pmi {
        datums: vec![
            Datum {
                letters: "A".into(),
                items: vec![face(2, 0.0)],
            },
            Datum {
                letters: "B".into(),
                items: vec![face(0, 0.0)],
            },
        ],
        tolerances: vec![
            tol(
                ToleranceKind::Parallelism,
                "",
                0.1,
                Zone::Width,
                None,
                vec![to("A", None)],
                vec![face(2, 10.0)],
            ),
            tol(
                ToleranceKind::Perpendicularity,
                "",
                0.1,
                Zone::Width,
                None,
                vec![to("A", None)],
                vec![face(1, 0.0), face(1, 30.0)],
            ),
            tol(
                ToleranceKind::SurfaceProfile,
                "",
                0.2,
                Zone::Width,
                None,
                vec![to("A", None), to("B", None)],
                vec![face(0, 40.0)],
            ),
        ],
        ..Pmi::default()
    };
    let w = export(std::slice::from_ref(&b), pmi.clone()).unwrap();
    let ex = &w.clone().into_parts().0.exchange;
    let systems = named(ex, "DATUM_SYSTEM");
    assert_eq!(systems.len(), 2);
    assert_ne!(systems[0].1.params()[0], systems[1].1.params()[0]);
    let usages = named(ex, "ITEM_IDENTIFIED_REPRESENTATION_USAGE");
    assert_eq!(usages.len(), 1);
    let Param::Typed { name, value } = &usages[0].1.params()[4] else {
        panic!("{:?}", usages[0].1.params()[4]);
    };
    assert_eq!(name, "SET_REPRESENTATION_ITEM");
    assert_eq!(value.as_list().unwrap().len(), 2);
    assert_eq!(read_pmi(ex).parts[0].pmi, on_file(&w, &pmi));
}

/// Each way a record of `every_kind` can be one that is not written.
fn refusals() -> Vec<Case> {
    vec![
        (
            Box::new(|p| p.datums[1].letters = "A".into()),
            Record::Datum(1),
            "step_pmi_letters",
        ),
        (
            Box::new(|p| p.datums[0].items.clear()),
            Record::Datum(0),
            "step_pmi_no_items",
        ),
        (
            Box::new(|p| p.datums[0].items = vec![on(7, Item::Face(p.datums[0].items_face()))]),
            Record::Datum(0),
            "step_pmi_not_written",
        ),
        (
            Box::new(|p| p.tolerances[1].datums = vec![to("Z", None)]),
            Record::Tolerance(1),
            "step_pmi_unknown_datum",
        ),
        (
            Box::new(|p| p.tolerances[1].datums.clear()),
            Record::Tolerance(1),
            "step_pmi_needs_datum",
        ),
        (
            Box::new(|p| p.tolerances[0].datums = vec![to("A", None)]),
            Record::Tolerance(0),
            "step_pmi_takes_no_datum",
        ),
        (
            Box::new(|p| p.tolerances[2].datums.push(to("A", None))),
            Record::Tolerance(2),
            "step_pmi_too_many_datums",
        ),
        (
            Box::new(|p| p.tolerances[0].value_mm = -0.01),
            Record::Tolerance(0),
            "step_pmi_not_a_length",
        ),
        (
            Box::new(|p| p.dimensions[2].value = Some(-1.0)),
            Record::Dimension(2),
            "step_pmi_not_a_length",
        ),
        (
            Box::new(|p| p.dimensions[5].value = Some(7.0)),
            Record::Dimension(5),
            "step_pmi_not_an_angle",
        ),
        (
            Box::new(|p| {
                p.dimensions[1].limits = Some(Limits::Deviations {
                    upper: -0.1,
                    lower: 0.1,
                })
            }),
            Record::Dimension(1),
            "step_pmi_deviations",
        ),
        // tolerance_value WR1: the upper bound strictly above the lower.
        (
            Box::new(|p| {
                p.dimensions[1].limits = Some(Limits::Deviations {
                    upper: 0.1,
                    lower: 0.1,
                })
            }),
            Record::Dimension(1),
            "step_pmi_deviations",
        ),
        (
            Box::new(|p| {
                p.dimensions[3].limits = Some(Limits::Deviations {
                    upper: 0.1,
                    lower: -0.1,
                })
            }),
            Record::Dimension(3),
            "step_pmi_theoretical_toleranced",
        ),
        (
            Box::new(|p| {
                p.dimensions[5].limits = Some(Limits::Fit {
                    deviation: "H".into(),
                    grade: "7".into(),
                })
            }),
            Record::Dimension(5),
            "step_pmi_fit_on_angle",
        ),
        (
            Box::new(|p| {
                p.dimensions[2].limits = Some(Limits::Fit {
                    deviation: "Hh".into(),
                    grade: "19".into(),
                })
            }),
            Record::Dimension(2),
            "step_pmi_not_a_fit",
        ),
        (
            Box::new(|p| {
                if let Measured::Pattern { features, .. } = &mut p.dimensions[1].measured {
                    features.truncate(1);
                }
            }),
            Record::Dimension(1),
            "step_pmi_pattern_too_small",
        ),
        (
            Box::new(|p| p.dimensions[2].datum = Some("D".into())),
            Record::Dimension(2),
            "step_pmi_datum_not_on_a_size",
        ),
        (
            Box::new(|p| {
                if let Measured::Distance { from, .. } = &mut p.dimensions[2].measured {
                    let Item::Face(f) = from[0].item else {
                        unreachable!()
                    };
                    from[0].item = Item::Centre(f);
                }
            }),
            Record::Dimension(2),
            "step_pmi_not_a_cylinder",
        ),
        (
            Box::new(|p| {
                if let Measured::Distance { from, to, .. } = &mut p.dimensions[4].measured {
                    to.push(from[0].clone());
                }
            }),
            Record::Dimension(4),
            "step_pmi_centre_not_alone",
        ),
        (
            Box::new(|p| p.tolerances[1].datums = vec![Compartment::new(vec![])]),
            Record::Tolerance(1),
            "step_pmi_compartment",
        ),
        (
            Box::new(|p| {
                p.tolerances[1].datums =
                    vec![Compartment::new(vec![one("A", None), one("A", None)])];
            }),
            Record::Tolerance(1),
            "step_pmi_compartment",
        ),
        (
            Box::new(|p| p.targets.push(target(p, "Z", "1", TargetShape::Point))),
            Record::Target(0),
            "step_pmi_unknown_datum",
        ),
        (
            Box::new(|p| p.targets.push(target(p, "A", "", TargetShape::Point))),
            Record::Target(0),
            "step_pmi_target_id",
        ),
        (
            Box::new(|p| {
                p.targets.push(target(p, "A", "1", TargetShape::Point));
                p.targets.push(target(p, "A", "1", TargetShape::Point));
            }),
            Record::Target(1),
            "step_pmi_target_id",
        ),
        (
            Box::new(|p| {
                let shape = TargetShape::Circle { diameter: 0.0 };
                p.targets.push(target(p, "A", "1", shape));
            }),
            Record::Target(0),
            "step_pmi_not_a_length",
        ),
        (
            Box::new(|p| {
                let mut t = target(p, "A", "1", TargetShape::Point);
                if let TargetKind::Placed { movable, .. } = &mut t.kind {
                    *movable = Some([0.0; 3]);
                }
                p.targets.push(t);
            }),
            Record::Target(0),
            "step_pmi_target_movable",
        ),
        (
            Box::new(|p| {
                let mut t = target(p, "A", "1", TargetShape::Point);
                t.kind = TargetKind::Area(p.datums[0].items.clone());
                p.targets.push(t);
            }),
            Record::Target(0),
            "step_pmi_target_geometry",
        ),
    ]
}

/// The pin's `pmi_that_cannot_be_written_refuses_the_export`: each record that cannot be
/// written refuses the whole file with its record and cause, and no text.
#[test]
fn pmi_that_cannot_be_written_refuses_the_whole_write() {
    let (bodies, good) = every_kind();
    for (edit, record, name) in refusals() {
        let mut pmi = good.clone();
        edit(&mut pmi);
        match export(&bodies, pmi) {
            Err(WriteError::Pmi {
                part: 0,
                record: r,
                cause,
            }) => {
                assert_eq!((r, cause.name()), (record, name), "{cause}");
                assert_eq!(
                    WriteError::Pmi {
                        part: 0,
                        record: r,
                        cause: cause.clone()
                    }
                    .name(),
                    name
                );
            }
            other => panic!(
                "{name}: {:?}",
                other.map(|w| w.clone().into_parts().0.text.len())
            ),
        }
    }
    assert!(matches!(PmiCause::NoItems.name(), "step_pmi_no_items"));
}

/// A point or sized target numbered `id` of datum `datum`, on the first datum's face.
fn target(p: &Pmi<On>, datum: &str, id: &str, shape: TargetShape) -> Target<On> {
    Target {
        datum: datum.into(),
        id: id.into(),
        kind: TargetKind::Placed {
            shape,
            at: Frame::WORLD,
            on: p.datums[0].items.clone(),
            movable: None,
        },
    }
}

/// A refusal case: the edit, the record refused and the cause's name.
type Case = (Box<dyn Fn(&mut Pmi<On>)>, Record, &'static str);

trait FirstFace {
    fn items_face(&self) -> FaceId;
}

impl FirstFace for Datum<On> {
    fn items_face(&self) -> FaceId {
        match self.items[0].item {
            Item::Face(f) => f,
            _ => unreachable!(),
        }
    }
}

/// The NIST PMI corpus (US Government works, fetched by `cargo xtask corpus fetch nist-pmi`,
/// never committed): of every AP242 file, each datum feature, dimension and geometric tolerance
/// entity is read or skipped with a cause, counted against a census of the file's own entity
/// names. Without `SCX_CORPUS_CACHE` (or the files) the test says so and passes.
#[test]
fn every_nist_pmi_entity_is_read_or_skipped_with_a_cause() {
    let Some(dir) = std::env::var_os("SCX_CORPUS_CACHE").map(std::path::PathBuf::from) else {
        eprintln!("SCX_CORPUS_CACHE not set: the NIST PMI files are not read");
        return;
    };
    let Ok(list) = std::fs::read_dir(dir.join("nist-pmi/NIST-PMI-STEP-Files")) else {
        eprintln!("no NIST PMI files under SCX_CORPUS_CACHE: not read");
        return;
    };
    let mut files: Vec<std::path::PathBuf> = list
        .filter_map(|e| e.ok().map(|e| e.path()))
        .filter(|p| p.extension().is_some_and(|x| x == "stp"))
        .filter(|p| p.to_string_lossy().contains("ap242"))
        .filter(|p| !p.to_string_lossy().contains("-tg"))
        .collect();
    files.sort();
    assert_eq!(files.len(), 16, "{files:?}");
    // The census, from the schema's entity names alone.
    const TOLERANCES: [&str; 15] = [
        "STRAIGHTNESS_TOLERANCE",
        "FLATNESS_TOLERANCE",
        "ROUNDNESS_TOLERANCE",
        "CYLINDRICITY_TOLERANCE",
        "LINE_PROFILE_TOLERANCE",
        "SURFACE_PROFILE_TOLERANCE",
        "PARALLELISM_TOLERANCE",
        "PERPENDICULARITY_TOLERANCE",
        "ANGULARITY_TOLERANCE",
        "POSITION_TOLERANCE",
        "COAXIALITY_TOLERANCE",
        "CONCENTRICITY_TOLERANCE",
        "SYMMETRY_TOLERANCE",
        "CIRCULAR_RUNOUT_TOLERANCE",
        "TOTAL_RUNOUT_TOLERANCE",
    ];
    const DIMENSIONS: [&str; 8] = [
        "DIMENSIONAL_SIZE",
        "DIMENSIONAL_SIZE_WITH_PATH",
        "DIMENSIONAL_LOCATION_WITH_PATH",
        "ANGULAR_SIZE",
        "DIMENSIONAL_SIZE_WITH_DATUM_FEATURE",
        "DIMENSIONAL_LOCATION",
        "DIRECTED_DIMENSIONAL_LOCATION",
        "ANGULAR_LOCATION",
    ];
    #[derive(Clone, Copy, PartialEq, Debug)]
    enum Class {
        Datum,
        Dimension,
        Tolerance,
        Target,
    }
    let class = |e: &Instance| {
        if DIMENSIONS.iter().any(|n| e.has(n)) {
            Some(Class::Dimension)
        } else if e.has("DATUM_FEATURE") {
            Some(Class::Datum)
        } else if TOLERANCES.iter().any(|n| e.has(n)) {
            Some(Class::Tolerance)
        } else if e.has("PLACED_DATUM_TARGET_FEATURE") || e.has("DATUM_TARGET") {
            Some(Class::Target)
        } else {
            None
        }
    };
    // What is read of each file (datums, dimensions, tolerances, datum targets), so a reading
    // lost shows.
    // The rest is skipped for a cause the record cannot hold: no items in the file (research 100,
    // slices 3-4, 7-9, 13, 14).
    const READ: [(&str, [usize; 4]); 16] = [
        ("ctc_01", [3, 12, 6, 0]),
        ("ctc_02", [6, 7, 22, 9]),
        ("ctc_03", [6, 10, 13, 0]),
        ("ctc_04", [8, 10, 7, 0]),
        ("ctc_05", [2, 6, 10, 2]),
        ("ftc_06", [6, 24, 27, 6]),
        ("ftc_07", [5, 17, 26, 0]),
        ("ftc_08", [11, 10, 33, 0]),
        ("ftc_09", [8, 22, 31, 0]),
        ("ftc_10", [11, 26, 39, 4]),
        ("ftc_11", [2, 6, 4, 0]),
        ("stc_06", [6, 17, 25, 0]),
        ("stc_07", [3, 45, 22, 0]),
        ("stc_08", [8, 7, 29, 0]),
        ("stc_09", [8, 22, 27, 0]),
        ("stc_10", [9, 27, 37, 0]),
    ];
    for (file, (short, want)) in files.into_iter().zip(READ) {
        let name = file.file_name().unwrap().to_string_lossy().into_owned();
        assert!(name.contains(short), "{name} {short}");
        let mut got_read = [0; 4];
        let bytes = std::fs::read(&file).unwrap();
        let ex = parse(&String::from_utf8_lossy(&bytes)).unwrap().exchange;
        let got = read_pmi(&ex);
        let mut whys: std::collections::BTreeMap<String, usize> = Default::default();
        for s in &got.skipped {
            let why = format!("{:?}", s.why);
            *whys
                .entry(why.split([' ', '(', '{']).next().unwrap().to_owned())
                .or_default() += 1;
        }
        let mut line = format!("{name}:");
        for c in [
            Class::Datum,
            Class::Dimension,
            Class::Tolerance,
            Class::Target,
        ] {
            let census = ex.instances().filter(|(_, e)| class(e) == Some(c)).count();
            let read: usize = got
                .parts
                .iter()
                .map(|p| match c {
                    Class::Datum => p.pmi.datums.len(),
                    Class::Dimension => p.pmi.dimensions.len(),
                    Class::Tolerance => p.pmi.tolerances.iter().map(|t| t.frames().len()).sum(),
                    Class::Target => p.pmi.targets.len(),
                })
                .sum();
            let skipped = got
                .skipped
                .iter()
                .filter(|s| class(ex.get(s.entity).unwrap()) == Some(c))
                .count();
            // A tolerance of the whole part is in a list of its own.
            let overall: usize = match c {
                Class::Tolerance => got.parts.iter().map(|p| p.pmi.overall.len()).sum(),
                _ => 0,
            };
            assert_eq!(read + overall + skipped, census, "{name} {c:?}");
            got_read[c as usize] = read;
            line.push_str(&format!(" {c:?} {read}/{census}"));
        }
        eprintln!("{line}, skipped {whys:?}");
        assert_eq!(got_read, want, "{name}");
    }
}

/// A file in the CAx-IF forms (RP 4.1 §6.4, §6.5.1-2) that `on_file`'s round trips never
/// write: a datum feature written as a complex composite unit of two single-face aspects, a
/// tolerance on a group whose members are that datum feature and an aspect of a typed
/// `SET_REPRESENTATION_ITEM`, and a datum feature whose face is named on its `DATUM` (as NIST
/// ctc_02 writes). Each reads its components' faces, each once, in file order.
#[test]
fn composite_aspects_read_the_items_of_their_components() {
    let text = "ISO-10303-21;
HEADER;
FILE_DESCRIPTION((''),'2;1');
FILE_NAME('','',(''),(''),'','','');
FILE_SCHEMA(('AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF'));
ENDSEC;
DATA;
#1=PRODUCT_DEFINITION_SHAPE('','',$);
#10=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#11,#12,#13),$);
#11=ADVANCED_FACE('',(),$,.T.);
#12=ADVANCED_FACE('',(),$,.T.);
#13=ADVANCED_FACE('',(),$,.T.);
#20=DATUM('',$,#1,.F.,'A');
#21=(COMPOSITE_SHAPE_ASPECT()DATUM_FEATURE()SHAPE_ASPECT('','unified geometric item',#1,.T.));
#22=SHAPE_ASPECT('',$,#1,.T.);
#23=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#22,#10,#11);
#24=SHAPE_ASPECT('',$,#1,.T.);
#25=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#24,#10,#12);
#26=SHAPE_ASPECT_RELATIONSHIP('',$,#21,#22);
#27=SHAPE_ASPECT_RELATIONSHIP('',$,#21,#24);
#28=SHAPE_ASPECT_RELATIONSHIP('',$,#21,#20);
#30=COMPOSITE_GROUP_SHAPE_ASPECT('','multiple elements',#1,.T.);
#31=SHAPE_ASPECT_RELATIONSHIP('',$,#30,#21);
#32=SHAPE_ASPECT('',$,#1,.T.);
#33=ITEM_IDENTIFIED_REPRESENTATION_USAGE('',$,#32,#10,SET_REPRESENTATION_ITEM((#13,#11)));
#34=SHAPE_ASPECT_RELATIONSHIP('',$,#30,#32);
#40=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(0.1),#41);
#41=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));
#42=FLATNESS_TOLERANCE('flat','',#40,#30);
#50=DATUM('',$,#1,.F.,'B');
#51=DATUM_FEATURE('',$,#1,.T.);
#52=SHAPE_ASPECT_RELATIONSHIP('',$,#51,#50);
#53=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#50,#10,#13);
ENDSEC;
END-ISO-10303-21;
";
    let got = read_pmi(&parse(text).unwrap().exchange);
    assert_eq!(got.skipped, vec![]);
    assert_eq!(got.parts.len(), 1);
    assert_eq!(got.parts[0].shape, 1);
    let pmi = &got.parts[0].pmi;
    assert_eq!(
        pmi.datums,
        vec![
            Datum {
                letters: "A".into(),
                items: vec![FileItem::Face(11), FileItem::Face(12)],
            },
            Datum {
                letters: "B".into(),
                items: vec![FileItem::Face(13)],
            },
        ]
    );
    let [t] = pmi.tolerances.as_slice() else {
        panic!("{:?}", pmi.tolerances);
    };
    assert_eq!(t.kind, ToleranceKind::Flatness);
    assert_eq!(
        t.items,
        vec![FileItem::Face(11), FileItem::Face(12), FileItem::Face(13)]
    );
}

/// Every size of RP 4.1 Table 4 writes its own `dimensional_size.name` and reads back as
/// itself; a name outside the table is skipped with that name.
#[test]
fn every_size_name_of_the_table_writes_and_reads_back() {
    let b = block([0.0; 3], [40.0, 30.0, 10.0]);
    let face = on(0, Item::Face(plane(&b, 2, 10.0)));
    let sizes = [
        (Size::CurveLength, "curve length"),
        (Size::Diameter, "diameter"),
        (Size::SphericalDiameter, "spherical diameter"),
        (Size::Radius, "radius"),
        (Size::SphericalRadius, "spherical radius"),
        (Size::ToroidalMinorDiameter, "toroidal minor diameter"),
        (Size::ToroidalMajorDiameter, "toroidal major diameter"),
        (Size::ToroidalMinorRadius, "toroidal minor radius"),
        (Size::ToroidalMajorRadius, "toroidal major radius"),
        (
            Size::ToroidalHighMajorDiameter,
            "toroidal high major diameter",
        ),
        (
            Size::ToroidalLowMajorDiameter,
            "toroidal low major diameter",
        ),
        (Size::ToroidalHighMajorRadius, "toroidal high major radius"),
        (Size::ToroidalLowMajorRadius, "toroidal low major radius"),
        (Size::Thickness, "thickness"),
    ];
    let pmi = Pmi {
        dimensions: sizes
            .iter()
            .map(|&(size, _)| {
                let items = vec![face.clone()];
                dim(Measured::Size { size, items }, 10.0, None, None, None)
            })
            .collect(),
        ..Pmi::default()
    };
    let w = export(std::slice::from_ref(&b), pmi.clone()).unwrap();
    let written: Vec<String> = named(&w.clone().into_parts().0.exchange, "DIMENSIONAL_SIZE")
        .iter()
        .map(|(_, e)| e.params()[1].as_str().unwrap().to_owned())
        .collect();
    let names: Vec<&str> = sizes.iter().map(|s| s.1).collect();
    assert_eq!(written, names);
    let got = read_pmi(&w.clone().into_parts().0.exchange);
    assert_eq!(got.skipped, vec![]);
    assert_eq!(got.parts[0].pmi, on_file(&w, &pmi));
    let text = w
        .clone()
        .into_parts()
        .0
        .text
        .replace("'curve length'", "'arc length'");
    let got = read_pmi(&parse(&text).unwrap().exchange);
    assert_eq!(got.skipped.len(), 1);
    assert_eq!(got.skipped[0].why, Skip::SizeName("arc length".into()));
}

/// A common datum (`A(M)-B`, RP 4.1 §6.9.8) is one compartment whose base is a
/// `COMMON_DATUM_LIST` of one datum reference element per datum, each with its own modifier;
/// it reads back as the same compartment.
#[test]
fn a_common_datum_is_one_compartment_of_a_common_datum_list() {
    let b = block([0.0; 3], [40.0, 30.0, 10.0]);
    let face = |axis, v| on(0, Item::Face(plane(&b, axis, v)));
    let datum = |letters: &str, item| Datum {
        letters: letters.into(),
        items: vec![item],
    };
    let common = Compartment::new(vec![one("A", Some(Material::Maximum)), one("B", None)]);
    let pmi = Pmi {
        datums: vec![
            datum("A", face(0, 0.0)),
            datum("B", face(0, 40.0)),
            datum("C", face(2, 0.0)),
        ],
        tolerances: vec![tol(
            ToleranceKind::Perpendicularity,
            "F1",
            0.1,
            Zone::Width,
            None,
            vec![common.clone(), to("C", None)],
            vec![face(1, 0.0)],
        )],
        ..Pmi::default()
    };
    let w = export(std::slice::from_ref(&b), pmi.clone()).unwrap();
    let ex = &w.clone().into_parts().0.exchange;
    let [(_, system)] = named(ex, "DATUM_SYSTEM")[..] else {
        panic!()
    };
    assert_eq!(system.params()[0].as_str(), Some("A(M)-B|C"));
    let compartments: Vec<u64> = system.params()[4]
        .as_list()
        .unwrap()
        .iter()
        .map(rid)
        .collect();
    let base = &get(ex, compartments[0]).params()[4];
    let Param::Typed { name, value } = base else {
        panic!("{base:?}");
    };
    assert_eq!(name, "COMMON_DATUM_LIST");
    let elements: Vec<&Instance> = value
        .as_list()
        .unwrap()
        .iter()
        .map(|e| get(ex, rid(e)))
        .collect();
    assert_eq!(elements.len(), 2);
    let letters = |e: &Instance| {
        get(ex, rid(&e.params()[4])).params()[4]
            .as_str()
            .unwrap()
            .to_owned()
    };
    assert!(
        elements
            .iter()
            .all(|e| e.name() == "DATUM_REFERENCE_ELEMENT")
    );
    assert_eq!(letters(elements[0]), "A");
    assert_eq!(letters(elements[1]), "B");
    assert!(elements[0].params()[5].as_list().is_some());
    assert_eq!(elements[1].params()[5], Param::Unset);
    assert_eq!(get(ex, compartments[0]).params()[5], Param::Unset);
    assert!(matches!(
        get(ex, compartments[1]).params()[4],
        Param::Ref(_)
    ));
    let got = read_pmi(ex);
    assert_eq!(got.skipped, vec![]);
    assert_eq!(pmi.tolerances[0].datums, vec![common, to("C", None)]);
    assert_eq!(got.parts[0].pmi, on_file(&w, &pmi));
    assert_eq!(got.parts[0].pmi, on_file(&w, &pmi));
}

/// Each part's dimensioning standard is a document applied to the part's own geometrical
/// dimensioning and tolerancing context, equivalent to an ASME edition (a formation, the document
/// type a version) or to ISO 1101's product (the document type unversioned), RP 4.1 §4; each
/// part reads back its own. A part without one keeps its tolerance but has no such context.
#[test]
fn each_part_reads_back_its_own_dimensioning_standard() {
    let b = block([0.0; 3], [40.0, 30.0, 10.0]);
    let standards = [
        Some(Standard::Asme2009),
        Some(Standard::Asme1994),
        Some(Standard::Iso1101),
        None,
    ];
    let pmi = |standard| Pmi {
        standard,
        tolerances: vec![tol(
            ToleranceKind::Flatness,
            "F1",
            0.05,
            Zone::Width,
            None,
            vec![],
            vec![on(0, Item::Face(plane(&b, 2, 0.0)))],
        )],
        ..Pmi::default()
    };
    let mut parts = vec![Part {
        name: "Root",
        part_number: "",
        revision: "",
        bodies: vec![],
        children: (1..=standards.len())
            .map(|part| Child::new(part, at([50.0 * part as f64, 0.0, 0.0])))
            .collect(),
        ..Part::default()
    }];
    for (k, standard) in standards.iter().enumerate() {
        parts.push(Part {
            name: ["A", "B", "C", "D"][k],
            part_number: "",
            revision: "",
            bodies: vec![Body::new("Block", &b)],
            children: vec![],
            pmi: pmi(standard.clone()),
            ..Part::default()
        });
    }
    let opts = WriteOptions::default().without_validation();
    let w = run(|cx| write(&parts, 0, &opts, cx)).unwrap();
    let planned = run(|cx| scx_step::write::plan(&parts, 0, &opts, cx)).unwrap();
    assert_eq!(w.pmi_without_standard, [4]);
    assert_eq!(planned.pmi_without_standard, w.pmi_without_standard);
    let ex = &parse(&w.into_parts().0.text).unwrap().exchange;
    assert_eq!(named(ex, "FLATNESS_TOLERANCE").len(), 4);
    // One additional context per part with a stated standard.
    let gdt: Vec<u64> = named(ex, "PRODUCT_DEFINITION_CONTEXT_ASSOCIATION")
        .iter()
        .map(|(_, a)| rid(&a.params()[1]))
        .collect();
    assert_eq!(gdt.len(), 3);
    for &c in &gdt {
        assert!(documents::has_standard(ex, c, &["ISO 1101", "ASME Y14.5"]));
        let app = get(ex, rid(&get(ex, c).params()[1]));
        assert_eq!(
            app.params()[0].as_str(),
            Some("geometrical dimensioning and tolerancing representation")
        );
    }
    // The documents: one per standard, each applied to one context, with the type its
    // equivalence asks for.
    let applied = named(ex, "APPLIED_DOCUMENT_REFERENCE");
    assert_eq!(applied.len(), 3);
    for (_, a) in &applied {
        let items = a.params()[2].as_list().unwrap();
        assert_eq!(items.len(), 1);
        assert!(gdt.contains(&rid(&items[0])));
    }
    assert_eq!(named(ex, "ROLE_ASSOCIATION").len(), 3);
    let equivalences = named(ex, "DOCUMENT_PRODUCT_EQUIVALENCE");
    assert_eq!(equivalences.len(), 3);
    for (_, e) in &equivalences {
        let document = get(ex, rid(&e.params()[2]));
        let kind = get(ex, rid(&document.params()[3])).params()[0]
            .as_str()
            .unwrap();
        let related = get(ex, rid(&e.params()[3]));
        let (product, edition) = match related.name() {
            "PRODUCT_DEFINITION_FORMATION" => (
                get(ex, rid(&related.params()[2])),
                related.params()[0].as_str(),
            ),
            _ => (related, None),
        };
        let standard = Standard::ALL
            .into_iter()
            .find(|s| Some(s.product()) == product.params()[0].as_str() && s.edition() == edition)
            .unwrap();
        let versioned = standard.edition().is_some();
        assert_eq!(
            kind,
            if versioned {
                "configuration controlled document version"
            } else {
                "configuration controlled document"
            }
        );
    }
    let got = read_pmi(ex);
    assert_eq!(got.skipped, vec![]);
    let read: Vec<Option<Standard>> = got.parts.iter().map(|p| p.pmi.standard.clone()).collect();
    assert_eq!(read, standards);
}

/// NIST's stc_07 names ASME Y14.5-2009 with a colon (`ASME Y14.5:2009`) and reads as it; the
/// other files apply no dimensioning standard RP 4.1 §4 names (ASME Y14.41 is a presentation
/// standard), so they read none.
#[test]
fn nist_files_read_the_standard_they_apply() {
    let Some(dir) = nist_dir() else {
        return;
    };
    for (file, want) in [
        ("nist_stc_07_asme1_ap242-e3.stp", Some(Standard::Asme2009)),
        ("nist_ftc_10_asme1_ap242-e2.stp", None),
    ] {
        let bytes = std::fs::read(dir.join(file)).unwrap();
        let ex = parse(&String::from_utf8_lossy(&bytes)).unwrap().exchange;
        let got = read_pmi(&ex);
        assert!(!got.parts.is_empty());
        assert!(got.parts.iter().all(|p| p.pmi.standard == want), "{file}");
    }
}

/// The NIST PMI files' folder under `SCX_CORPUS_CACHE`, if it is there.
pub(super) fn nist_dir() -> Option<std::path::PathBuf> {
    let dir = std::path::PathBuf::from(std::env::var_os("SCX_CORPUS_CACHE")?)
        .join("nist-pmi/NIST-PMI-STEP-Files");
    if dir.is_dir() {
        Some(dir)
    } else {
        eprintln!("no NIST PMI files under SCX_CORPUS_CACHE: not read");
        None
    }
}

/// With validation properties asked for, a part's PMI carries the semantic PMI counts of RP 4.1
/// §10.1.1 in one combined property (§10.3), each count the file's own number of that entity
/// type (Table 22), written as a real; without, none.
#[test]
fn the_pmi_validation_counts_are_the_files_own() {
    let (bodies, pmi) = every_kind();
    let part = Part {
        name: "Part",
        part_number: "",
        revision: "",
        bodies: bodies.iter().map(|b| Body::new("Body", b)).collect(),
        children: Vec::new(),
        pmi: pmi.clone(),
        ..Part::default()
    };
    let w = run(|cx| write(&[part], 0, &WriteOptions::default(), cx)).unwrap();
    let ex = &w.clone().into_parts().0.exchange;
    let count = |f: &dyn Fn(&Instance) -> bool| ex.instances().filter(|(_, e)| f(e)).count();
    let tolerances = count(&|e| {
        e.records()
            .iter()
            .any(|x| x.name.ends_with("_TOLERANCE") && x.name != "PLUS_MINUS_TOLERANCE")
    });
    let sizes = count(&|e| e.name().starts_with("DIMENSIONAL_SIZE"));
    let locations = count(&|e| matches!(e.name(), "DIMENSIONAL_LOCATION" | "ANGULAR_LOCATION"));
    let datums = count(&|e| e.name() == "DATUM");
    assert!(tolerances > 0 && sizes > 0 && locations > 0 && datums > 0);
    let records = pmi.datums.len() + pmi.dimensions.len() + pmi.tolerances.len();
    let want = [
        ("number of semantic pmi elements", records),
        ("number of dimensional locations", locations),
        ("number of dimensional sizes", sizes),
        ("number of geometric tolerances", tolerances),
        ("number of composite tolerances", 0),
        ("number of datums", datums),
        ("number of datum targets", 0),
    ];
    let [(id, _)] = ex
        .instances()
        .filter(|(_, e)| {
            e.name() == "PROPERTY_DEFINITION"
                && e.params()[0].as_str() == Some("pmi validation property")
                && get(ex, rid(&e.params()[2])).name() == "PRODUCT_DEFINITION_SHAPE"
        })
        .collect::<Vec<_>>()[..]
    else {
        panic!("one pmi validation property");
    };
    let [(_, link)] = ex
        .instances()
        .filter(|(_, e)| {
            e.name() == "PROPERTY_DEFINITION_REPRESENTATION" && rid(&e.params()[0]) == id
        })
        .collect::<Vec<_>>()[..]
    else {
        panic!("one representation");
    };
    let rep = get(ex, rid(&link.params()[1]));
    assert_eq!(rep.params()[0].as_str(), Some(""));
    let got: Vec<(String, f64)> = rep.params()[1]
        .as_list()
        .unwrap()
        .iter()
        .map(|i| {
            let i = get(ex, rid(i));
            assert_eq!(i.name(), "INTEGER_REPRESENTATION_ITEM");
            let Param::Real(v) = i.params()[1] else {
                panic!("{:?}", i.params()[1]);
            };
            (i.params()[0].as_str().unwrap().to_owned(), v)
        })
        .collect();
    let want: Vec<(String, f64)> = want
        .iter()
        .map(|&(n, v)| (n.to_owned(), f64::from(u32::try_from(v).unwrap())))
        .collect();
    assert_eq!(got, want);
    assert!(
        w.clone()
            .into_parts()
            .0
            .text
            .contains("INTEGER_REPRESENTATION_ITEM('number of datum targets',0.)")
    );
    // Without validation properties, none.
    let plain = export(&bodies, pmi).unwrap();
    assert!(
        !plain
            .clone()
            .into_parts()
            .0
            .text
            .contains("pmi validation property")
    );
}

/// What a part with PMI states in its validation properties is what it has: the figures are
/// `Pmi::counts`, `stated` reads them back from the file by name, and `check` finds nothing to
/// report against what `read` found. A figure changed in the file, or a record the reader skips
/// for a cause, is the mismatch the check reports, and says whether the file's own skipped
/// entities account for it.
#[test]
fn a_written_files_counts_check_against_what_the_reader_found() {
    let (bodies, pmi) = every_kind();
    let part = |pmi: Pmi<On>| Part {
        name: "Part",
        part_number: "",
        revision: "",
        bodies: bodies.iter().map(|b| Body::new("Body", b)).collect(),
        children: Vec::new(),
        pmi,
        ..Part::default()
    };
    let w = run(|cx| write(&[part(pmi.clone())], 0, &WriteOptions::default(), cx)).unwrap();
    let ex = &w.clone().into_parts().0.exchange;
    let got = read_pmi(ex);
    let stated = counts::stated(ex).stated;
    assert_eq!(stated.len(), Count::WRITTEN.len());
    let shape = got.parts[0].shape;
    for (s, (count, n)) in stated.iter().zip(pmi.counts()) {
        assert_eq!((s.shape, s.count, s.value), (shape, count, n));
    }
    assert!(
        stated
            .iter()
            .any(|s| s.count == Count::Datums && s.value > 0)
    );
    assert_eq!(counts::check(ex, &got).mismatches, []);

    // A file that states one more size than the reader found.
    let sizes = stated
        .iter()
        .find(|s| s.count == Count::Sizes)
        .unwrap()
        .value;
    let text = w.clone().into_parts().0.text.replace(
        &format!("'number of dimensional sizes',{sizes}.)"),
        &format!("'number of dimensional sizes',{}.)", sizes + 1),
    );
    assert_ne!(text, w.clone().into_parts().0.text);
    let ex = parse(&text).unwrap().exchange;
    let got = read_pmi(&ex);
    assert_eq!(
        counts::check(&ex, &got).mismatches,
        [counts::Mismatch {
            shape,
            count: Count::Sizes,
            stated: sizes + 1,
            read: sizes,
            skipped: 0,
        }]
    );
    assert!(!counts::check(&ex, &got).mismatches[0].accounted());

    // A size the reader skips (a name outside RP 4.1 Table 4) is one the file states: the
    // counts are the file's, so the check lists them and the skip accounts for each.
    let text = w
        .clone()
        .into_parts()
        .0
        .text
        .replacen("'diameter')", "'bogus size')", 1);
    assert_ne!(text, w.clone().into_parts().0.text);
    let ex = parse(&text).unwrap().exchange;
    let got = read_pmi(&ex);
    assert!(matches!(
        got.skipped[..],
        [Skipped {
            why: Skip::SizeName(_),
            ..
        }]
    ));
    let found = counts::check(&ex, &got).mismatches;
    let counts_hit: Vec<Count> = found.iter().map(|m| m.count).collect();
    assert_eq!(counts_hit, [Count::Elements, Count::Sizes, Count::Datums]);
    assert!(
        found
            .iter()
            .all(|m| m.skipped == 1 && m.read + 1 == m.stated && m.accounted())
    );

    // No part states nothing, and a part without PMI that states counts has none read.
    let w = export(&bodies, Pmi::default()).unwrap();
    assert_eq!(
        counts::stated(&w.clone().into_parts().0.exchange).stated,
        []
    );
}

/// Each of the 16 NIST AP242 files states its counts its own way: the check says per file which
/// figures the reader's records do not equal (research 100, slice 7). Not every NIST figure
/// follows Table 22 (`semantic pmi elements` of `ctc_02` includes its 9 datum targets, `stc_08`'s
/// leaves the datums out), so a mismatch is a finding, not a fault; this keeps the findings.
#[test]
fn the_counts_the_nist_files_state_are_checked_against_what_is_read() {
    let Some(dir) = nist_dir() else { return };
    let mut files: Vec<_> = std::fs::read_dir(dir)
        .unwrap()
        .filter_map(|e| e.ok().map(|e| e.path()))
        .filter(|p| p.to_string_lossy().contains("ap242"))
        .filter(|p| !p.to_string_lossy().contains("-tg"))
        .collect();
    files.sort();
    let mut report = Vec::new();
    for file in files {
        let bytes = std::fs::read(&file).unwrap();
        let ex = parse(&String::from_utf8_lossy(&bytes)).unwrap().exchange;
        let got = read_pmi(&ex);
        let stated = counts::stated(&ex).stated;
        let found = counts::check(&ex, &got).mismatches;
        let name = file.file_name().unwrap().to_string_lossy().into_owned();
        let line: Vec<String> = found
            .iter()
            .map(|m| format!("{:?} {}/{}+{}", m.count, m.stated, m.read, m.skipped))
            .collect();
        eprintln!(
            "{name}: stated {} figures; differ: {}",
            stated.len(),
            line.join(", ")
        );
        report.push((name, stated.len(), found));
    }
    assert_eq!(report.len(), 16);
    // stc_06 states nothing the reader's records are not (its 4 composite tolerances are the
    // 4 relationships read); ctc_03's every figure is read or skipped with a cause.
    let of = |short: &str| report.iter().find(|r| r.0.contains(short)).unwrap();
    let only = |m: &[counts::Mismatch]| {
        m.iter()
            .map(|m| (m.count, m.stated, m.read))
            .collect::<Vec<_>>()
    };
    assert_eq!(only(&of("stc_06").2), []);
    // The files that state composite tolerances agree with the relationships read, stc_07 with
    // those of its frames on a centre of two faces too.
    for short in ["ctc_04", "ftc_06", "ftc_07", "stc_06", "stc_07", "stc_08"] {
        assert!(
            of(short)
                .2
                .iter()
                .all(|m| m.count != Count::CompositeTolerances),
            "{short}"
        );
    }
    // The datum targets the files state (ctc_02 9, ftc_06 6) are the targets read.
    assert!(
        report
            .iter()
            .all(|r| r.2.iter().all(|m| m.count != Count::DatumTargets))
    );
    assert!(of("ctc_03").2.iter().all(counts::Mismatch::accounted));
    // Six of the 16 files state no PMI count at all.
    assert_eq!(report.iter().filter(|r| r.1 == 0).count(), 6);
}

/// With validation properties on, each element of the PMI also states what it affects (RP 4.1
/// §10.1.2): the area of its faces, the length of its edges (each counted once) and, for a
/// tolerance, its datum references. The truths are the block's and the pins' closed forms; a
/// vertex adds nothing, a centre is its cylinder face, and without validation properties there
/// is none.
#[test]
fn each_element_states_the_area_and_length_it_affects_and_its_datum_references() {
    let (bodies, pmi) = every_kind();
    let part = |pmi: Pmi<On>| Part {
        name: "Part",
        part_number: "",
        revision: "",
        bodies: bodies.iter().map(|b| Body::new("Body", b)).collect(),
        children: Vec::new(),
        pmi,
        ..Part::default()
    };
    let w = run(|cx| write(&[part(pmi.clone())], 0, &WriteOptions::default(), cx)).unwrap();
    assert!(w.omitted.is_empty(), "{:?}", w.omitted);
    let ex = &w.clone().into_parts().0.exchange;
    let figures = elements::stated(ex).stated;
    let of = |entity: u64| {
        figures
            .iter()
            .find(|f| f.entity == entity)
            .unwrap_or_else(|| panic!("no figures on #{entity}: {figures:?}"))
    };
    let side = 2.0 * PI * 5.0 * 10.0;
    let near = |got: Option<f64>, want: f64| {
        let got = got.unwrap();
        assert!((got - want).abs() <= 1e-6 * want, "{got} {want}");
    };
    // The tolerances, by their names.
    let tolerance = |name: &str| {
        ex.instances()
            .find(|(_, e)| {
                e.records().iter().any(|r| {
                    r.name == "GEOMETRIC_TOLERANCE"
                        && r.params.first().and_then(Param::as_str) == Some(name)
                }) || (e.name().ends_with("_TOLERANCE")
                    && e.params().first().and_then(Param::as_str) == Some(name))
            })
            .unwrap()
            .0
    };
    let f1 = of(tolerance("F1"));
    near(f1.area, 40.0 * 30.0);
    assert_eq!(
        (f1.length, f1.datum_references.as_deref()),
        (None, Some("none"))
    );
    let f2 = of(tolerance("F2"));
    near(f2.area, 30.0 * 10.0);
    assert_eq!(f2.datum_references.as_deref(), Some("A"));
    let f3 = of(tolerance("F3"));
    near(f3.area, side);
    assert_eq!(f3.datum_references.as_deref(), Some("A,B,C"));
    let f5 = of(tolerance("F5"));
    near(f5.length, 40.0);
    assert_eq!(
        (f5.area, f5.datum_references.as_deref()),
        (None, Some("none"))
    );
    // The datums: A is the bottom face, B its edge, C the pin the size establishes it on.
    let datum = |letters: &str| {
        ex.instances()
            .find(|(_, e)| {
                e.name() == "DATUM" && e.params().last().and_then(Param::as_str) == Some(letters)
            })
            .unwrap()
            .0
    };
    near(of(datum("A")).area, 40.0 * 30.0);
    near(of(datum("B")).length, 40.0);
    near(of(datum("C")).area, side);
    // The dimensions: two faces once each; a pattern's two sides; an edge and a face; a vertex
    // and a centre (the centre's face alone); the size that is also a datum feature.
    let dims: Vec<(u64, &Instance)> = ex
        .instances()
        .filter(|(_, e)| {
            matches!(
                e.name(),
                "DIMENSIONAL_SIZE"
                    | "DIMENSIONAL_SIZE_WITH_DATUM_FEATURE"
                    | "DIMENSIONAL_LOCATION"
                    | "ANGULAR_LOCATION"
            )
        })
        .collect();
    let areas: Vec<Option<f64>> = dims.iter().map(|d| of(d.0).area).collect();
    let has = |want: f64| {
        areas
            .iter()
            .any(|a| a.is_some_and(|a| (a - want).abs() <= 1e-6 * want))
    };
    assert!(has(2.0 * 40.0 * 10.0), "{areas:?}");
    assert!(has(2.0 * side), "{areas:?}");
    assert!(has(40.0 * 30.0 + 300.0), "{areas:?}");
    let edge_to_face = dims
        .iter()
        .map(|d| of(d.0))
        .find(|f| f.length.is_some())
        .unwrap();
    near(edge_to_face.length, 40.0);
    near(edge_to_face.area, 40.0 * 30.0);
    assert!(has(side), "{areas:?}");
    let sized = dims
        .iter()
        .find(|d| d.1.name() == "DIMENSIONAL_SIZE_WITH_DATUM_FEATURE")
        .unwrap();
    near(of(sized.0).area, side);
    // Three datums, six dimensions and six tolerances state something, each on its own entity.
    assert_eq!(figures.len(), 3 + 6 + 6);

    // Without validation properties, none.
    let plain = export(&bodies, pmi).unwrap();
    assert!(
        elements::stated(&plain.clone().into_parts().0.exchange)
            .stated
            .is_empty()
    );
}

/// Supplemental geometry (RP 4.1 §6.8: a trimmed curve, a curve set, a point) and a whole solid
/// named by a usage are items of a record, as `FileItem::Geometry`; the record reads, and
/// `on_bodies` leaves it out, listed with each such item. What is none of those still skips as
/// `NotAnItem`.
#[test]
fn supplemental_geometry_is_an_item_no_body_has() {
    let text = "ISO-10303-21;
HEADER;
FILE_DESCRIPTION((''),'2;1');
FILE_NAME('','',(''),(''),'','','');
FILE_SCHEMA(('AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF'));
ENDSEC;
DATA;
#1=PRODUCT_DEFINITION_SHAPE('','',$);
#10=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#11,#12,#13),$);
#11=ADVANCED_FACE('',(),$,.T.);
#12=TRIMMED_CURVE('Isolated Curve',#14,(PARAMETER_VALUE(0.)),(PARAMETER_VALUE(1.)),.T.,.PARAMETER.);
#13=GEOMETRIC_CURVE_SET('Thread',(#12));
#14=LINE('',#15,#16);
#15=CARTESIAN_POINT('',(0.,0.,0.));
#16=VECTOR('',#17,1.);
#17=DIRECTION('',(1.,0.,0.));
#18=MANIFOLD_SOLID_BREP('Body',#19);
#19=CLOSED_SHELL('',());
#20=SHAPE_ASPECT('',$,#1,.T.);
#21=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#20,#10,#11);
#22=SHAPE_ASPECT('',$,#1,.T.);
#23=ITEM_IDENTIFIED_REPRESENTATION_USAGE('',$,#22,#10,SET_REPRESENTATION_ITEM((#12,#13,#15)));
#24=SHAPE_ASPECT('',$,#1,.T.);
#25=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#24,#10,#18);
#26=SHAPE_ASPECT('',$,#1,.T.);
#27=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#26,#10,#17);
#40=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(0.1),#41);
#41=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));
#42=FLATNESS_TOLERANCE('on a face','',#40,#20);
#43=STRAIGHTNESS_TOLERANCE('on curves','',#40,#22);
#44=FLATNESS_TOLERANCE('on a solid','',#40,#24);
#45=FLATNESS_TOLERANCE('on a direction','',#40,#26);
ENDSEC;
END-ISO-10303-21;
";
    let got = read_pmi(&parse(text).unwrap().exchange);
    assert_eq!(
        got.skipped,
        vec![Skipped {
            entity: 45,
            why: Skip::NotAnItem { entity: 17 },
            lost: vec![],
        }]
    );
    let [part] = got.parts.as_slice() else {
        panic!("{:?}", got.parts);
    };
    let items: Vec<&Vec<FileItem>> = part.pmi.tolerances.iter().map(|t| &t.items).collect();
    assert_eq!(
        items,
        [
            &vec![FileItem::Face(11)],
            &vec![
                FileItem::Geometry(12),
                FileItem::Geometry(13),
                FileItem::Geometry(15)
            ],
            &vec![FileItem::Geometry(18)],
        ]
    );
    // No imported body has any of it: each record with some is left out, with its first.
    let (on, left) = first_on_bodies(&got, &[]);
    assert!(on.tolerances.is_empty());
    assert_eq!(
        left,
        [
            (Record::Tolerance(0), FileItem::Face(11)),
            (Record::Tolerance(1), FileItem::Geometry(12)),
            (Record::Tolerance(2), FileItem::Geometry(18)),
        ]
    );
}

/// Every `dimensional_location` name of RP 4.1 Tables 1 and 2 is a [`Location`]: each is
/// written as given between two faces and read back; a name outside the tables skips with it.
#[test]
fn every_location_name_of_the_tables_writes_and_reads_back() {
    let b = block([0.0; 3], [40.0, 30.0, 10.0]);
    let (from, to) = (
        on(0, Item::Face(plane(&b, 0, 0.0))),
        on(0, Item::Face(plane(&b, 0, 40.0))),
    );
    let locations = [
        (Location::Linear, "linear distance"),
        (Location::Curved, "curved distance"),
        (Location::CentreOuter, "linear distance centre outer"),
        (Location::CentreInner, "linear distance centre inner"),
        (Location::OuterCentre, "linear distance outer centre"),
        (Location::OuterOuter, "linear distance outer outer"),
        (Location::OuterInner, "linear distance outer inner"),
        (Location::InnerCentre, "linear distance inner centre"),
        (Location::InnerOuter, "linear distance inner outer"),
        (Location::InnerInner, "linear distance inner inner"),
        (Location::Centre, "linear distance centre"),
        (Location::Inner, "linear distance inner"),
        (Location::Outer, "linear distance outer"),
    ];
    let pmi = Pmi {
        dimensions: locations
            .iter()
            .map(|&(location, _)| {
                let measured = Measured::Distance {
                    location,
                    from: vec![from.clone()],
                    to: vec![to.clone()],
                };
                dim(measured, 40.0, None, None, None)
            })
            .collect(),
        ..Pmi::default()
    };
    let w = export(std::slice::from_ref(&b), pmi.clone()).unwrap();
    let written: Vec<String> = named(&w.clone().into_parts().0.exchange, "DIMENSIONAL_LOCATION")
        .iter()
        .map(|(_, e)| e.params()[0].as_str().unwrap().to_owned())
        .collect();
    let names: Vec<&str> = locations.iter().map(|l| l.1).collect();
    assert_eq!(written, names);
    for (location, name) in locations {
        assert_eq!(location.name(), name);
    }
    assert_eq!(Location::default(), Location::Linear);
    let got = read_pmi(&w.clone().into_parts().0.exchange);
    assert_eq!(got.skipped, vec![]);
    assert_eq!(got.parts[0].pmi, on_file(&w, &pmi));
    let text = w
        .clone()
        .into_parts()
        .0
        .text
        .replacen("'curved distance'", "'path distance'", 1);
    assert_ne!(text, w.clone().into_parts().0.text);
    let got = read_pmi(&parse(&text).unwrap().exchange);
    assert_eq!(got.skipped.len(), 1);
    assert_eq!(
        got.skipped[0].why,
        Skip::LocationName("path distance".into())
    );
    assert_eq!(got.parts[0].pmi.dimensions.len(), locations.len() - 1);
}

/// A composite position tolerance of three frames (RP 4.1 §6.9.9): each frame is a geometric
/// tolerance of its own with its own value and datums, related to the frame above by a
/// `composite` relationship; the frames count as geometric tolerances and the relationships as
/// composite ones; the chain reads back as written, and the part's counts check clean.
#[test]
fn a_composite_tolerance_is_frames_related_by_composite_relationships() {
    let b = block([0.0; 3], [40.0, 30.0, 10.0]);
    let face = |axis, v| on(0, Item::Face(plane(&b, axis, v)));
    let datum = |letters: &str, item| Datum {
        letters: letters.into(),
        items: vec![item],
    };
    let frame = |name: &str, value: f64, datums: Vec<Compartment>, lower: Vec<Tolerance<On>>| {
        let mut t = tol(
            ToleranceKind::SurfaceProfile,
            name,
            value,
            Zone::Width,
            None,
            datums,
            vec![face(1, 0.0)],
        );
        t.lower = lower;
        t
    };
    let bottom = frame("F3", 0.05, vec![to("A", None)], vec![]);
    let middle = frame("F2", 0.1, vec![to("A", None), to("B", None)], vec![bottom]);
    let top = frame(
        "F1",
        0.2,
        vec![to("A", None), to("B", None), to("C", None)],
        vec![middle],
    );
    let alone = tol(
        ToleranceKind::Flatness,
        "F4",
        0.3,
        Zone::Width,
        None,
        vec![],
        vec![face(1, 30.0)],
    );
    let pmi = Pmi {
        datums: vec![
            datum("A", face(2, 0.0)),
            datum("B", face(0, 0.0)),
            datum("C", face(1, 0.0)),
        ],
        tolerances: vec![top, alone],
        ..Pmi::default()
    };
    let part = Part {
        name: "Part",
        part_number: "",
        revision: "",
        bodies: vec![Body::new("Body", &b)],
        children: Vec::new(),
        pmi: pmi.clone(),
        ..Part::default()
    };
    let w = run(|cx| write(&[part], 0, &WriteOptions::default(), cx)).unwrap();
    let ex = &w.clone().into_parts().0.exchange;
    // The file: four geometric tolerances, two relationships, the middle frame both related
    // to the top and relating the bottom, each relationship upper to lower.
    let tolerances = named(ex, "SURFACE_PROFILE_TOLERANCE");
    assert_eq!(tolerances.len(), 3);
    let name_of = |id: u64| {
        let e = get(ex, id);
        e.record("GEOMETRIC_TOLERANCE")
            .unwrap_or_else(|| e.params())[0]
            .as_str()
            .unwrap()
            .to_owned()
    };
    let links: Vec<(String, String)> = named(ex, "GEOMETRIC_TOLERANCE_RELATIONSHIP")
        .iter()
        .map(|(_, e)| {
            assert_eq!(e.params()[0].as_str(), Some("composite"));
            (name_of(rid(&e.params()[2])), name_of(rid(&e.params()[3])))
        })
        .collect();
    assert_eq!(
        links,
        [("F1".into(), "F2".into()), ("F2".into(), "F3".into())]
    );
    let got = read_pmi(ex);
    assert_eq!(got.skipped, vec![]);
    assert_eq!(got.parts[0].pmi, on_file(&w, &pmi));
    assert_eq!(got.parts[0].pmi.tolerances[0].lower[0].lower[0].name, "F3");
    // The counts: every frame is a tolerance, every link a composite one, and each frame has
    // its own validation property stating its own datum references.
    let figures: Vec<(Count, u64)> = pmi.counts().to_vec();
    assert!(figures.contains(&(Count::Tolerances, 4)));
    assert!(figures.contains(&(Count::CompositeTolerances, 2)));
    let stated = counts::stated(ex).stated;
    for (count, n) in figures {
        let s = stated.iter().find(|s| s.count == count).unwrap();
        assert_eq!(s.value, n, "{count:?}");
    }
    assert_eq!(counts::check(ex, &got).mismatches, []);
    let references: Vec<_> = elements::stated(ex)
        .stated
        .iter()
        .filter_map(|e| e.datum_references.clone())
        .collect();
    assert_eq!(references.len(), 4);
    for want in ["A,B,C", "A,B", "A", "none"] {
        assert!(
            references.iter().any(|r| &**r == want),
            "{want} {references:?}"
        );
    }
}

/// A composite tolerance the reader cannot take as frames below frames is listed, never lost:
/// a relationship that is not `composite`, a cycle of frames, a frame below two frames, and a
/// frame that is itself skipped (its relationship and the frames below it go with it). What is
/// read is the rest, and each entity is read or skipped once.
#[test]
fn composite_relationships_that_do_not_chain_are_skipped_with_their_frames() {
    let b = block([0.0; 3], [40.0, 30.0, 10.0]);
    let face = on(0, Item::Face(plane(&b, 1, 0.0)));
    let frame = |name: &str, lower: Vec<Tolerance<On>>| {
        let mut t = tol(
            ToleranceKind::SurfaceProfile,
            name,
            0.1,
            Zone::Width,
            None,
            vec![],
            vec![face.clone()],
        );
        t.lower = lower;
        t
    };
    let chain = frame("T1", vec![frame("T2", vec![frame("T3", vec![])])]);
    let pmi = Pmi {
        tolerances: vec![chain],
        ..Pmi::default()
    };
    let w = export(std::slice::from_ref(&b), pmi).unwrap();
    let id_of = |name: &str| {
        named(
            &w.clone().into_parts().0.exchange,
            "SURFACE_PROFILE_TOLERANCE",
        )
        .into_iter()
        .find(|(_, e)| e.params()[0].as_str() == Some(name))
        .unwrap()
        .0
    };
    let (t1, t2, t3) = (id_of("T1"), id_of("T2"), id_of("T3"));
    let rels: Vec<u64> = named(
        &w.clone().into_parts().0.exchange,
        "GEOMETRIC_TOLERANCE_RELATIONSHIP",
    )
    .iter()
    .map(|r| r.0)
    .collect();
    let [r1, r2] = rels[..] else { panic!() };
    // `text` with relationship `rel` rewritten as `name`, `upper` over `lower`.
    let rewrite = |text: &str, rel: u64, name: &str, upper: u64, lower: u64| {
        let start = format!("#{rel}=GEOMETRIC_TOLERANCE_RELATIONSHIP(");
        let at = text.find(&start).unwrap();
        let end = at + text[at..].find(';').unwrap() + 1;
        let new = format!("{start}'{name}','',#{upper},#{lower});");
        format!("{}{new}{}", &text[..at], &text[end..])
    };
    let read = |text: &str| {
        let ex = parse(text).unwrap().exchange;
        let got = read_pmi(&ex);
        let mut skipped: Vec<(u64, Skip)> = got
            .skipped
            .iter()
            .map(|s| (s.entity, s.why.clone()))
            .collect();
        skipped.sort_by_key(|s| s.0);
        let tops = got
            .parts
            .iter()
            .map(|p| p.pmi.tolerances.len())
            .sum::<usize>();
        let frames: usize = got
            .parts
            .iter()
            .flat_map(|p| &p.pmi.tolerances)
            .map(|t| t.frames().len())
            .sum();
        (skipped, frames, tops)
    };
    let why = Skip::ToleranceRelationship;

    // The second link is a `precedence`: not composite, so listed; T3 stands alone.
    let (skipped, frames, tops) = read(&rewrite(
        &w.clone().into_parts().0.text,
        r2,
        "precedence",
        t2,
        t3,
    ));
    assert_eq!(skipped, [(r2, why.clone())]);
    assert_eq!((frames, tops), (3, 2));

    // T2 and T3 are below each other: no chain from a top leads to them, so each frame and
    // each link is listed once, none read; T1 keeps no frame below.
    let cycle = rewrite(
        &rewrite(&w.clone().into_parts().0.text, r1, "composite", t2, t3),
        r2,
        "composite",
        t3,
        t2,
    );
    let (skipped, frames, tops) = read(&cycle);
    let mut want = vec![
        (t2, why.clone()),
        (t3, why.clone()),
        (r1, why.clone()),
        (r2, why.clone()),
    ];
    want.sort_by_key(|s| s.0);
    assert_eq!(skipped, want);
    assert_eq!((frames, tops), (1, 1));

    // T2 is below T1 and below T3: it is read below the first in file order, the second link
    // is listed.
    let (skipped, frames, tops) = read(&rewrite(
        &w.clone().into_parts().0.text,
        r2,
        "composite",
        t3,
        t2,
    ));
    assert_eq!(skipped, [(r2, why.clone())]);
    assert_eq!((frames, tops), (3, 2));

    // T3 is below T2 and, by a third link, below T1: read below T2, the third link listed.
    let third = r2 + 100_000;
    let two = w.clone().into_parts().0.text.replacen(
        &format!("#{r2}=GEOMETRIC_TOLERANCE_RELATIONSHIP('composite','',#{t2},#{t3});"),
        &format!(
            "#{r2}=GEOMETRIC_TOLERANCE_RELATIONSHIP('composite','',#{t2},#{t3});\n#{third}=GEOMETRIC_TOLERANCE_RELATIONSHIP('composite','',#{t1},#{t3});"
        ),
        1,
    );
    assert_ne!(two, w.clone().into_parts().0.text);
    let (skipped, frames, tops) = read(&two);
    assert_eq!(skipped, [(third, why.clone())]);
    assert_eq!((frames, tops), (3, 1));

    // T3's item is not a face: T3 is skipped for it, with the link above it; T2 is still read.
    let ex = w.clone().into_parts().0.exchange;
    let usage = named(&ex, "GEOMETRIC_ITEM_SPECIFIC_USAGE")
        .into_iter()
        .find(|(_, e)| e.params()[2].as_ref_id() == Some(rid(&get(&ex, t3).params()[3])))
        .unwrap();
    let item = rid(&usage.1.params()[4]);
    let shape = named(
        &w.clone().into_parts().0.exchange,
        "PRODUCT_DEFINITION_SHAPE",
    )[0]
    .0;
    let line = format!("#{}=", usage.0);
    let at = w.clone().into_parts().0.text.find(&line).unwrap();
    let end = at + w.clone().into_parts().0.text[at..].find(';').unwrap();
    let broken = format!(
        "{}{}{}",
        &w.clone().into_parts().0.text[..at],
        w.clone().into_parts().0.text[at..end]
            .replace(&format!(",#{item})"), &format!(",#{shape})")),
        &w.clone().into_parts().0.text[end..]
    );
    assert_ne!(broken, w.clone().into_parts().0.text);
    let (skipped, frames, tops) = read(&broken);
    assert_eq!(
        skipped,
        [
            (r2.min(t3), skipped[0].1.clone()),
            (r2.max(t3), skipped[1].1.clone())
        ]
    );
    assert!(
        skipped
            .iter()
            .any(|s| s.0 == t3 && s.1 == Skip::NotAnItem { entity: shape })
    );
    assert!(skipped.iter().any(|s| s.0 == r2));
    assert_eq!((frames, tops), (2, 1));
}

/// An element whose affected area or length the integrator cannot state within the accuracy
/// asked is left out and listed (`Omitted::Affected`, the record's other figures written, RP 4.1
/// §10.1.2). At an accuracy no estimate can meet (1e-30, below the rounding bound of any
/// integral) every face-and-edge figure is left out, each record listed once, while a figure that
/// needs no integral (a tolerance's datum references) and the part's counts stay written.
#[test]
fn an_estimate_past_the_accuracy_asked_is_listed_and_the_elements_other_figures_stay() {
    let (bodies, pmi) = every_kind();
    let part = Part {
        name: "Part",
        part_number: "",
        revision: "",
        bodies: bodies.iter().map(|b| Body::new("Body", b)).collect(),
        children: Vec::new(),
        pmi: pmi.clone(),
        ..Part::default()
    };
    // `WriteOptions` is non-exhaustive: set the field on a default.
    #[allow(clippy::field_reassign_with_default)]
    let opts = {
        let mut o = WriteOptions::default();
        o.validation = Some(RelAccuracy::new(1e-30).unwrap());
        o
    };
    let w = run(|cx| write(&[part], 0, &opts, cx)).unwrap();
    let affected: Vec<(Record, Option<scx_mass::MassError>)> = w
        .omitted
        .iter()
        .filter_map(|(part, o)| match o {
            Omitted::Affected { record, error } => {
                assert_eq!(*part, 0);
                Some((*record, *error))
            }
            _ => None,
        })
        .collect();
    // Every record that names a face or an edge is listed for an estimate past the accuracy
    // (no refusal: the integrator answered).
    assert!(affected.iter().all(|a| a.1.is_none()), "{affected:?}");
    let mut records: Vec<Record> = affected.iter().map(|a| a.0).collect();
    // A record is listed once per element it states: a size that is also a datum feature has
    // two (the size and its datum), no other record has more than one.
    let n = records.len();
    records.dedup();
    assert_eq!(n - records.len(), 1, "{affected:?}");
    let doubled = pmi
        .dimensions
        .iter()
        .position(|d| d.datum.is_some())
        .unwrap();
    assert_eq!(
        affected
            .iter()
            .filter(|a| a.0 == Record::Dimension(doubled))
            .count(),
        2
    );
    assert!(records.contains(&Record::Tolerance(0)));
    assert!(records.contains(&Record::Datum(0)));
    // No area or length is written; the datum references of each tolerance are; the counts too.
    let figures = elements::stated(&w.clone().into_parts().0.exchange).stated;
    assert!(
        figures
            .iter()
            .all(|f| f.area.is_none() && f.length.is_none())
    );
    let references = figures
        .iter()
        .filter(|f| f.datum_references.is_some())
        .count();
    assert_eq!(references, pmi.tolerances.len());
    assert_eq!(
        counts::stated(&w.clone().into_parts().0.exchange)
            .stated
            .len(),
        Count::WRITTEN.len(),
        "the part's counts are written"
    );
}

/// Row PF7143 (t2 1268W): the area a tolerance affects is not written where a fold in a gap could be past
/// its error, as the part's own is not: a cone's wall, read about its apex. The tolerance's datum
/// references stay. A cylinder's whose gaps are only sampled is written, and owed (row PF8739).
#[test]
fn an_affected_area_no_bound_stands_behind_is_left_out_and_listed() {
    let mut opts = WriteOptions::default();
    opts.validation = Some(RelAccuracy::new(1e-6).unwrap());
    for (kind, basis, written) in [
        (Kind::Cylinder, gap_proved(), true),
        (Kind::Cylinder, GAP_SAMPLED, true),
        (Kind::Cone, gap_proved(), false),
    ] {
        let what = format!("{} {basis:?}", kind.name());
        let b = stood_off(kind, basis);
        let wall = b
            .faces()
            .find(|f| !matches!(f.surface(), Surface::Plane(_)))
            .unwrap()
            .id();
        let pmi = Pmi {
            tolerances: vec![tol(
                ToleranceKind::SurfaceProfile,
                "F",
                0.1,
                Zone::Width,
                None,
                vec![],
                vec![on(0, Item::Face(wall))],
            )],
            ..Pmi::default()
        };
        let part = Part {
            name: "Part",
            bodies: vec![Body::new("Body", &b)],
            pmi,
            ..Part::default()
        };
        let w = run(|cx| write(&[part], 0, &opts, cx)).unwrap();
        let listed = w.omitted.iter().any(|(_, o)| {
            matches!(
                o,
                Omitted::Affected {
                    record: Record::Tolerance(0),
                    error: None
                }
            )
        });
        assert_eq!(listed, !written, "{what}: {:?}", w.omitted);
        // the part's own figures and the tolerance's
        let owed = w.provenance().sampled.get(&Owed::FigureGaps).copied();
        let sampled = matches!(basis, Basis::Sampled { .. });
        assert_eq!(owed, sampled.then_some(2), "{what}");
        let figures = elements::stated(&w.clone().into_parts().0.exchange).stated;
        assert_eq!(figures.len(), 1, "{what}: {figures:?}");
        assert_eq!(figures[0].area.is_some(), written, "{what}: {figures:?}");
        assert!(figures[0].datum_references.is_some(), "{what}");
    }
}

/// An assembly of two parts states its counts per part: the check reads each part's figures
/// against the records read of that part, and a figure one part states wrongly is found on
/// that part only. A file that names the datums' count `number of datum features` (older
/// files, NIST ctc_01) is checked against the same figure.
#[test]
fn counts_are_checked_per_part_and_the_older_datum_figure_is_the_datums() {
    let b = block([0.0; 3], [40.0, 30.0, 10.0]);
    let face = |axis, v| on(0, Item::Face(plane(&b, axis, v)));
    let datum = |letters: &str, item| Datum {
        letters: letters.into(),
        items: vec![item],
    };
    let one_part = |name, pmi| Part {
        name,
        part_number: "",
        revision: "",
        bodies: vec![Body::new("Body", &b)],
        children: Vec::new(),
        pmi,
        ..Part::default()
    };
    // Part 1: one datum and one flatness; part 2: two datums, a size and no tolerance.
    let first = Pmi {
        datums: vec![datum("A", face(2, 0.0))],
        tolerances: vec![tol(
            ToleranceKind::Flatness,
            "F1",
            0.1,
            Zone::Width,
            None,
            vec![],
            vec![face(2, 10.0)],
        )],
        ..Pmi::default()
    };
    let second = Pmi {
        datums: vec![datum("A", face(2, 0.0)), datum("B", face(0, 0.0))],
        dimensions: vec![dim(
            Measured::Size {
                size: Size::Thickness,
                items: vec![face(2, 10.0)],
            },
            10.0,
            None,
            None,
            None,
        )],
        ..Pmi::default()
    };
    let root = Part {
        name: "Root",
        part_number: "",
        revision: "",
        bodies: vec![],
        children: (1..=2)
            .map(|part| Child::new(part, at([50.0 * part as f64, 0.0, 0.0])))
            .collect(),
        ..Part::default()
    };
    let parts = [root, one_part("One", first), one_part("Two", second)];
    let w = run(|cx| write(&parts, 0, &WriteOptions::default(), cx)).unwrap();
    let ex = &w.clone().into_parts().0.exchange;
    let got = read_pmi(ex);
    assert_eq!(got.parts.len(), 2);
    assert_ne!(got.parts[0].shape, got.parts[1].shape);
    let stated = counts::stated(ex).stated;
    assert_eq!(stated.len(), 2 * Count::WRITTEN.len());
    let of = |shape: u64, count: Count| {
        stated
            .iter()
            .find(|s| s.shape == shape && s.count == count)
            .unwrap()
            .value
    };
    let [p1, p2] = [got.parts[0].shape, got.parts[1].shape];
    assert_eq!((of(p1, Count::Datums), of(p2, Count::Datums)), (1, 2));
    assert_eq!(
        (of(p1, Count::Tolerances), of(p2, Count::Tolerances)),
        (1, 0)
    );
    assert_eq!((of(p1, Count::Sizes), of(p2, Count::Sizes)), (0, 1));
    assert_eq!(counts::check(ex, &got).mismatches, []);

    // Part 2 states three datums: only part 2 is found, the other part's figure is its own.
    let two_datums = format!("'number of datums',{}.)", 2);
    let text = w
        .clone()
        .into_parts()
        .0
        .text
        .replacen(&two_datums, "'number of datums',3.)", 1);
    assert_ne!(text, w.clone().into_parts().0.text);
    let ex2 = parse(&text).unwrap().exchange;
    let got2 = read_pmi(&ex2);
    let found = counts::check(&ex2, &got2).mismatches;
    assert_eq!(found.len(), 1, "{found:?}");
    assert_eq!(
        (
            found[0].shape,
            found[0].count,
            found[0].stated,
            found[0].read
        ),
        (p2, Count::Datums, 3, 2)
    );

    // The older name of the datums' figure is read as the datums' and checked as such.
    let text = w
        .into_parts()
        .0
        .text
        .replace("'number of datums'", "'number of datum features'");
    let ex3 = parse(&text).unwrap().exchange;
    let stated = counts::stated(&ex3).stated;
    assert_eq!(
        stated
            .iter()
            .filter(|s| s.count == Count::DatumFeatures)
            .map(|s| (s.shape, s.value))
            .collect::<Vec<_>>(),
        [(p1, 1), (p2, 2)]
    );
    assert!(stated.iter().all(|s| s.count != Count::Datums));
    assert_eq!(counts::check(&ex3, &read_pmi(&ex3)).mismatches, []);
    let text = text.replacen(
        "'number of datum features',2.)",
        "'number of datum features',5.)",
        1,
    );
    let ex4 = parse(&text).unwrap().exchange;
    let found = counts::check(&ex4, &read_pmi(&ex4)).mismatches;
    assert_eq!(
        found
            .iter()
            .map(|m| (m.shape, m.count, m.stated, m.read))
            .collect::<Vec<_>>(),
        [(p2, Count::DatumFeatures, 5, 2)]
    );
}

/// A point target in a length unit with an SI prefix STEP does not define is placed only where the
/// body is read in the same context, and so at the same size. In a context of its own beside a body
/// in millimetres the distance is not known: 1 of its units would come in as 1000 mm.
#[test]
fn a_datum_target_in_a_unit_of_no_stated_size_of_its_own_is_left_out() {
    let b = block([0.0; 3], [40.0, 30.0, 10.0]);
    let bottom = on(0, Item::Face(plane(&b, 2, 0.0)));
    let pmi = Pmi {
        datums: vec![Datum {
            letters: "A".into(),
            items: vec![bottom.clone()],
        }],
        targets: vec![Target {
            datum: "A".into(),
            id: "1".into(),
            kind: TargetKind::Placed {
                shape: TargetShape::Point,
                at: frame([1.0, 2.0, 0.0], [0.0, 0.0, -1.0], [1.0, 0.0, 0.0]),
                on: vec![bottom],
                movable: None,
            },
        }],
        ..Pmi::default()
    };
    let text = export(std::slice::from_ref(&b), pmi).unwrap();
    let text = text.into_parts().0.text;
    let read = |text: &str| {
        let got = read_pmi(&parse(text).unwrap().exchange);
        let placed: Vec<_> = (got.parts.iter().flat_map(|p| &p.pmi.targets))
            .map(|t| match &t.kind {
                TargetKind::Placed { at, .. } => {
                    let o = at.origin();
                    [o.x, o.y, o.z]
                }
                k => panic!("{k:?}"),
            })
            .collect();
        let skipped: Vec<_> = got.skipped.into_iter().map(|s| s.why).collect();
        (placed, skipped)
    };
    assert_eq!(read(&text), (vec![[1.0, 2.0, 0.0]], vec![]));
    // The whole file in the unit: the target stays where it is on the body.
    let milli = "SI_UNIT(.MILLI.,.METRE.)";
    assert!(text.contains(milli));
    let all = text.replace(milli, "SI_UNIT(.BOGUS.,.METRE.)");
    assert_eq!(read(&all), (vec![[1000.0, 2000.0, 0.0]], vec![]));
    // A context of the target's own.
    let own = |prefix: &str| {
        let at = text.find("=SHAPE_REPRESENTATION_WITH_PARAMETERS(").unwrap();
        let end = at + text[at..].find(");").unwrap();
        let context = at + text[at..end].rfind('#').unwrap();
        let (head, tail) = (&text[..context], &text[end..]);
        let data = tail.rfind("ENDSEC;").unwrap();
        format!(
            "{head}#90000{}\
             #90000=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNIT_ASSIGNED_CONTEXT((#90001,#90002))\
             REPRESENTATION_CONTEXT('',''));\n\
             #90001=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT({prefix},.METRE.));\n\
             #90002=(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.));\n{}",
            &tail[..data],
            &tail[data..]
        )
    };
    assert_eq!(read(&own("$")), (vec![[1000.0, 2000.0, 0.0]], vec![]));
    let unit = Skip::TargetUnit { unit: 90001 };
    let alone = own(".BOGUS.");
    assert_eq!(read(&alone), (vec![], vec![unit.clone()]));

    // The shared context is trusted only where it is certain what the bodies are read in.
    let ex = &parse(&text).unwrap().exchange;
    let (pds, _) = named(ex, "PRODUCT_DEFINITION_SHAPE")[0];
    let (link, rep) = named(ex, "SHAPE_DEFINITION_REPRESENTATION")
        .into_iter()
        .find(|(_, e)| rid(&e.params()[0]) == pds)
        .map(|(id, e)| (id, rid(&e.params()[1])))
        .unwrap();
    let part = rid(&get(ex, pds).params()[2]);
    let (body, _) = named(ex, "MANIFOLD_SOLID_BREP")[0];
    let (axis, _) = named(ex, "AXIS2_PLACEMENT_3D")[0];
    let shared = rid(&get(ex, rep).params()[2]);
    let with = |text: &str, more: &str| {
        let data = text.rfind("ENDSEC;").unwrap();
        format!("{}{more}{}", &text[..data], &text[data..])
    };
    let sdr = |id: u64, rep: u64| format!("#{id}=SHAPE_DEFINITION_REPRESENTATION(#{pds},#{rep});");
    assert_eq!(text.matches(&sdr(link, rep)).count(), 1);
    // The bodies the import makes, by their volume.
    let volumes = |text: &str| -> Vec<f64> {
        let ex = parse(text).unwrap().exchange;
        let got = run(|cx| import(&ex, &ReadOptions::default(), cx)).unwrap();
        got.built.iter().map(|b| measure(&b.body).0).collect()
    };
    // One shape with two representations that list the same block, in millimetres and in the
    // target's unit: it is read in the first, whichever link comes last.
    let second = "#90010=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#BODY),#90000);\n"
        .replace("BODY", &body.to_string());
    let last = with(&alone, &format!("{second}{}\n", sdr(90011, 90010)));
    let first = with(
        &alone.replace(&sdr(link, rep), &sdr(link, 90010)),
        &format!("{second}{}\n", sdr(90011, rep)),
    );
    for text in [&last, &first] {
        let [volume] = volumes(text)[..] else {
            panic!("one body")
        };
        close(volume, 12000.0, 1e-6);
        assert_eq!(read(text), (vec![], vec![unit.clone()]));
    }
    // The part's one representation maps the block's: only the mapped item is in the target's unit.
    let mapped = with(
        &alone.replace(&sdr(link, rep), &sdr(link, 90010)),
        &format!(
            "#90010=SHAPE_REPRESENTATION('',(#90012),#90000);\n\
             #90012=MAPPED_ITEM('',#90013,#{axis});\n#90013=REPRESENTATION_MAP(#{axis},#{rep});\n"
        ),
    );
    assert_eq!(read(&mapped), (vec![], vec![unit]));

    // The whole file in the unit again, with one thing more. A representation beside the
    // block's in the same context changes nothing.
    let relate = |id: u64, a: u64, b: u64| {
        format!("#{id}=SHAPE_REPRESENTATION_RELATIONSHIP('','',#{a},#{b});\n")
    };
    let millimetres = "#90100=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNIT_ASSIGNED_CONTEXT((#90101,#90102))\
         REPRESENTATION_CONTEXT('',''));\n\
         #90101=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));\n\
         #90102=(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.));\n";
    let beside = format!(
        "{millimetres}#90010=SHAPE_REPRESENTATION('',(#{axis}),#{shared});\n{}",
        relate(90020, rep, 90010)
    );
    let far =
        "#90014=SHAPE_REPRESENTATION('',(#90015),#90100);\n#90015=MANIFOLD_SOLID_BREP('',$);\n";
    assert_eq!(
        read(&with(&all, &beside)),
        (vec![[1000.0, 2000.0, 0.0]], vec![])
    );
    for more in [
        // A body two relationships away.
        format!("{beside}{far}{}", relate(90021, 90010, 90014)),
        // One relationship away, in millimetres.
        format!("{millimetres}{far}{}", relate(90021, rep, 90014)),
        // The block listed in millimetres elsewhere.
        format!("{millimetres}#90010=SHAPE_REPRESENTATION('',(#{body}),#90100);\n"),
        // A second representation of the part's shape, in millimetres.
        format!("{millimetres}{far}{}\n", sdr(90011, 90014)),
        // A second shape of the part, in millimetres.
        format!(
            "{millimetres}{far}#90016=PRODUCT_DEFINITION_SHAPE('','',#{part});\n\
             #90011=SHAPE_DEFINITION_REPRESENTATION(#90016,#90014);\n"
        ),
        // A mapped item beside the block.
        format!(
            "{millimetres}{far}#90010=SHAPE_REPRESENTATION('',(#90012),#{shared});\n\
             #90012=MAPPED_ITEM('',#90013,#{axis});\n#90013=REPRESENTATION_MAP(#{axis},#90014);\n{}",
            relate(90020, rep, 90010)
        ),
    ] {
        let (placed, skipped) = read(&with(&all, &more));
        assert_eq!(placed, Vec::<[f64; 3]>::new(), "{more}");
        assert!(
            matches!(skipped[..], [Skip::TargetUnit { .. }]),
            "{skipped:?}: {more}"
        );
    }
}

/// Datum targets of every placed shape (RP 4.1 §6.6.1, Table 10), on two datums: each is a
/// `PLACED_DATUM_TARGET_FEATURE` of its shape's word and its number, related to its `DATUM`, with
/// its `orientation` placement and its sizes in the `SHAPE_REPRESENTATION_WITH_PARAMETERS` of its
/// property definition, and to the face it lies on; it states the area or length it is. They
/// read back as written, count as datum targets, and check clean.
#[test]
fn datum_targets_of_every_shape_are_written_with_their_placement_and_read_back() {
    let b = block([0.0; 3], [40.0, 30.0, 10.0]);
    let (bottom, side) = (
        on(0, Item::Face(plane(&b, 2, 0.0))),
        on(0, Item::Face(plane(&b, 0, 0.0))),
    );
    let datum = |letters: &str, item| Datum {
        letters: letters.into(),
        items: vec![item],
    };
    let down = [0.0, 0.0, -1.0];
    let placed = |datum: &str, id: &str, shape, at: Frame, on: Vec<On>, movable| Target {
        datum: datum.into(),
        id: id.into(),
        kind: TargetKind::Placed {
            shape,
            at,
            on,
            movable,
        },
    };
    let tilt = frame([20.0, 25.0, 0.0], down, [1.0, 1.0, 0.0]);
    let targets = vec![
        placed(
            "A",
            "1",
            TargetShape::Point,
            frame([10.0, 10.0, 0.0], down, [1.0, 0.0, 0.0]),
            vec![bottom.clone()],
            None,
        ),
        placed(
            "A",
            "2",
            TargetShape::Line { length: 12.0 },
            frame([20.0, 10.0, 0.0], down, [1.0, 0.0, 0.0]),
            vec![bottom.clone()],
            None,
        ),
        placed(
            "A",
            "3",
            TargetShape::Circle { diameter: 6.0 },
            frame([10.0, 20.0, 0.0], down, [1.0, 0.0, 0.0]),
            vec![bottom.clone()],
            None,
        ),
        placed(
            "A",
            "4",
            TargetShape::CircularCurve { diameter: 5.0 },
            frame([30.0, 20.0, 0.0], down, [1.0, 0.0, 0.0]),
            vec![bottom.clone()],
            Some([1.0, 0.0, 0.0]),
        ),
        placed(
            "A",
            "5",
            TargetShape::Rectangle {
                length: 8.0,
                width: 4.0,
            },
            tilt,
            vec![bottom.clone()],
            None,
        ),
        placed(
            "B",
            "1",
            TargetShape::Point,
            frame([0.0, 10.0, 5.0], [-1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
            vec![],
            None,
        ),
    ];
    let pmi = Pmi {
        datums: vec![datum("A", bottom), datum("B", side)],
        targets: targets.clone(),
        ..Pmi::default()
    };
    let part = Part {
        name: "Part",
        part_number: "",
        revision: "",
        bodies: vec![Body::new("Body", &b)],
        children: Vec::new(),
        pmi: pmi.clone(),
        ..Part::default()
    };
    let w = run(|cx| write(&[part], 0, &WriteOptions::default(), cx)).unwrap();
    assert!(w.omitted.is_empty(), "{:?}", w.omitted);
    let ex = &w.clone().into_parts().0.exchange;
    let written = named(ex, "PLACED_DATUM_TARGET_FEATURE");
    let words: Vec<(&str, &str)> = written
        .iter()
        .map(|(_, e)| {
            (
                e.params()[1].as_str().unwrap(),
                e.params()[4].as_str().unwrap(),
            )
        })
        .collect();
    assert_eq!(
        words,
        [
            ("point", "1"),
            ("line", "2"),
            ("circle", "3"),
            ("circular curve", "4"),
            ("rectangle", "5"),
            ("point", "1")
        ]
    );
    let letters_of = |target: u64| {
        let rel = named(ex, "SHAPE_ASPECT_RELATIONSHIP")
            .into_iter()
            .find(|(_, e)| {
                e.params()[2].as_ref_id() == Some(target)
                    && e.params()[1].as_str() == Some("datum target")
            })
            .unwrap();
        get(ex, rid(&rel.1.params()[3])).params()[4]
            .as_str()
            .unwrap()
            .to_owned()
    };
    let letters: Vec<String> = written.iter().map(|t| letters_of(t.0)).collect();
    assert_eq!(letters, ["A", "A", "A", "A", "A", "B"]);
    // The placement and sizes of each, in its property definition's representation.
    let rep_of = |target: u64| {
        let property = named(ex, "PROPERTY_DEFINITION")
            .into_iter()
            .find(|(_, e)| e.params()[2].as_ref_id() == Some(target))
            .unwrap()
            .0;
        let sdr = named(ex, "SHAPE_DEFINITION_REPRESENTATION")
            .into_iter()
            .find(|(_, e)| e.params()[0].as_ref_id() == Some(property))
            .unwrap();
        get(ex, rid(&sdr.1.params()[1]))
    };
    let items_of = |target: u64| -> Vec<(String, u64)> {
        let rep = rep_of(target);
        assert_eq!(rep.name(), "SHAPE_REPRESENTATION_WITH_PARAMETERS");
        rep.params()[1]
            .as_list()
            .unwrap()
            .iter()
            .map(|i| {
                let id = rid(i);
                let label = match get(ex, id).record("REPRESENTATION_ITEM") {
                    Some(p) => p[0].as_str().unwrap().to_owned(),
                    None => get(ex, id).params()[0].as_str().unwrap().to_owned(),
                };
                (label, id)
            })
            .collect()
    };
    let labels: Vec<Vec<String>> = written
        .iter()
        .map(|t| items_of(t.0).into_iter().map(|l| l.0).collect())
        .collect();
    assert_eq!(
        labels,
        [
            vec!["orientation"],
            vec!["orientation", "target length"],
            vec!["orientation", "target diameter"],
            vec!["orientation", "target diameter", "movable direction"],
            vec!["orientation", "target length", "target width"],
            vec!["orientation"],
        ]
    );
    let line = items_of(written[1].0);
    assert_eq!(value(ex, line[1].1), 12.0);
    // The feature each lies on: a relationship from an aspect whose usage is the face.
    let features: Vec<(u64, u64)> = named(ex, "FEATURE_FOR_DATUM_TARGET_RELATIONSHIP")
        .iter()
        .map(|(_, e)| (rid(&e.params()[2]), rid(&e.params()[3])))
        .collect();
    // The target on no feature (B1) has no relationship.
    assert_eq!(features.len(), 5);
    for ((feature, target), t) in features.iter().zip(&written) {
        assert_eq!(*target, t.0);
        assert_eq!(kind(ex, used(ex, *feature)[0]), "ADVANCED_FACE");
    }
    // What each states it affects: the area of a circle and a rectangle, the length of a line
    // and a circular curve, nothing for a point.
    let figures = elements::stated(ex).stated;
    let of = |target: u64| figures.iter().find(|f| f.entity == target);
    assert!(of(written[0].0).is_none());
    assert_eq!(of(written[1].0).unwrap().length, Some(12.0));
    let near = |got: Option<f64>, want: f64| assert!((got.unwrap() - want).abs() < 1e-12 * want);
    near(of(written[2].0).unwrap().area, PI * 9.0);
    near(of(written[3].0).unwrap().length, PI * 5.0);
    near(of(written[4].0).unwrap().area, 32.0);
    // Back: the same targets, each with the placement it was given.
    let got = read_pmi(ex);
    assert_eq!(got.skipped, vec![]);
    let read = &got.parts[0].pmi;
    assert_eq!(read.targets.len(), 6);
    let same = |a: &Frame, b: &Frame| {
        let close = |u: [f64; 3], v: [f64; 3]| (0..3).all(|k| (u[k] - v[k]).abs() < 1e-12);
        let arr = |v: Vec3| [v.x, v.y, v.z];
        let org = |f: &Frame| [f.origin().x, f.origin().y, f.origin().z];
        close(org(a), org(b))
            && close(arr(a.z().as_vec()), arr(b.z().as_vec()))
            && close(arr(a.x().as_vec()), arr(b.x().as_vec()))
    };
    let mut stripped = on_file(&w, &pmi);
    for (r, t) in read.targets.iter().zip(&mut stripped.targets) {
        let (
            TargetKind::Placed {
                at: a, movable: m, ..
            },
            TargetKind::Placed {
                at: b, movable: n, ..
            },
        ) = (&r.kind, &mut t.kind)
        else {
            panic!()
        };
        assert!(same(a, b), "{a:?} {b:?}");
        assert_eq!(m, n);
        *b = *a;
    }
    assert_eq!(read, &stripped);
    // Counted as datum targets (and as elements), and the part's counts check clean.
    let stated = counts::stated(ex).stated;
    let targets = stated
        .iter()
        .find(|s| s.count == Count::DatumTargets)
        .unwrap();
    assert_eq!(targets.value, 6);
    assert_eq!(pmi.counts()[6], (Count::DatumTargets, 6));
    assert_eq!(counts::check(ex, &got).mismatches, []);
    // A target whose description is no shape of the table skips with it, and the figure the
    // file states is accounted by the skip.
    let text = w
        .clone()
        .into_parts()
        .0
        .text
        .replacen("'circular curve'", "'blob'", 1);
    let got = read_pmi(&parse(&text).unwrap().exchange);
    assert_eq!(got.skipped.len(), 1);
    assert_eq!(got.skipped[0].why, Skip::TargetKind("blob".into()));
    let counted = counts::check(&parse(&text).unwrap().exchange, &got).mismatches;
    assert!(
        counted.iter().all(counts::Mismatch::accounted),
        "{counted:?}"
    );
}

/// Datum targets as a file in the RP's forms gives them: an explicit `area` and `curve` target
/// (`DATUM_TARGET`, RP 4.1 §6.6.2) read with the items their usages name, a placed target with
/// no feature relationship (as NIST ctc_05 has), and the targets that skip: no datum, no
/// property definition, a size missing, a description outside the tables.
#[test]
fn explicit_and_unplaced_datum_targets_read_and_the_rest_skip_with_a_cause() {
    let target = |id: u64, word: &str, number: &str| {
        format!("#{id}=PLACED_DATUM_TARGET_FEATURE('','{word}',#1,.T.,'{number}');\n")
    };
    let relate = |id: u64, target: u64| {
        format!("#{id}=SHAPE_ASPECT_RELATIONSHIP('','datum target',#{target},#30);\n")
    };
    // The geometry a placed target of a word and its sizes has: a property definition and a
    // representation of the placement and the named sizes.
    let geometry = |base: u64, target: u64, sizes: &[(&str, f64)]| {
        let mut text = format!(
            "#{}=PROPERTY_DEFINITION('',$,#{target});\n#{}=SHAPE_DEFINITION_REPRESENTATION(#{},#{});\n",
            base,
            base + 1,
            base,
            base + 2
        );
        let mut items = vec![format!("#{}", base + 3)];
        for (k, (name, v)) in sizes.iter().enumerate() {
            let id = base + 4 + k as u64;
            text.push_str(&format!(
                "#{id}=(LENGTH_MEASURE_WITH_UNIT()MEASURE_REPRESENTATION_ITEM()MEASURE_WITH_UNIT(LENGTH_MEASURE({v:?}),#41)REPRESENTATION_ITEM('{name}'));\n"
            ));
            items.push(format!("#{id}"));
        }
        text.push_str(&format!(
            "#{}=SHAPE_REPRESENTATION_WITH_PARAMETERS('',({}),#50);\n#{}=AXIS2_PLACEMENT_3D('orientation',#15,#17,#18);\n",
            base + 2,
            items.join(","),
            base + 3
        ));
        text
    };
    let mut text = String::from(
        "ISO-10303-21;
HEADER;
FILE_DESCRIPTION((''),'2;1');
FILE_NAME('','',(''),(''),'','','');
FILE_SCHEMA(('AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF'));
ENDSEC;
DATA;
#1=PRODUCT_DEFINITION_SHAPE('','',$);
#10=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#11,#12),$);
#11=ADVANCED_FACE('',(),$,.T.);
#12=TRIMMED_CURVE('curve',#14,(PARAMETER_VALUE(0.)),(PARAMETER_VALUE(1.)),.T.,.PARAMETER.);
#14=LINE('',#15,#16);
#15=CARTESIAN_POINT('',(1.,2.,3.));
#16=VECTOR('',#17,1.);
#17=DIRECTION('',(0.,0.,1.));
#18=DIRECTION('',(1.,0.,0.));
#30=DATUM('',$,#1,.F.,'A');
#41=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));
#42=(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.));
#50=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNIT_ASSIGNED_CONTEXT((#41,#42))REPRESENTATION_CONTEXT('',''));
#60=DATUM_TARGET('','area',#1,.T.,'1');
#61=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#60,#10,#11);
#63=DATUM_TARGET('','curve',#1,.T.,'2');
#64=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#63,#10,#12);
#66=DATUM_TARGET('','blob',#1,.T.,'3');
#67=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#66,#10,#11);
",
    );
    text.push_str(&relate(62, 60));
    text.push_str(&relate(65, 63));
    text.push_str(&relate(68, 66));
    // A rectangle with no feature; a circle with its diameter missing; a line with no
    // geometry; a point with no datum.
    text.push_str(&target(100, "rectangle", "1"));
    text.push_str(&relate(101, 100));
    text.push_str(&geometry(
        110,
        100,
        &[("target length", 2.0), ("target width", 1.25)],
    ));
    text.push_str(&target(200, "circle", "2"));
    text.push_str(&relate(201, 200));
    text.push_str(&geometry(210, 200, &[]));
    text.push_str(&target(300, "line", "3"));
    text.push_str(&relate(301, 300));
    text.push_str(&target(400, "point", "4"));
    text.push_str(&geometry(410, 400, &[]));
    text.push_str("ENDSEC;\nEND-ISO-10303-21;\n");
    let got = read_pmi(&parse(&text).unwrap().exchange);
    let mut skipped: Vec<(u64, Skip)> = got
        .skipped
        .iter()
        .map(|s| (s.entity, s.why.clone()))
        .collect();
    skipped.sort_by_key(|s| s.0);
    assert_eq!(
        skipped,
        [
            (66, Skip::TargetKind("blob".into())),
            (200, Skip::NoValue),
            (300, Skip::Broken),
            (400, Skip::NoLetters),
        ]
    );
    let [part] = got.parts.as_slice() else {
        panic!("{:?}", got.parts)
    };
    let kinds: Vec<(&str, &str)> = part
        .pmi
        .targets
        .iter()
        .map(|t| (t.datum.as_str(), t.id.as_str()))
        .collect();
    assert_eq!(kinds, [("A", "1"), ("A", "2"), ("A", "1")]);
    assert_eq!(
        part.pmi.targets[0].kind,
        TargetKind::Area(vec![FileItem::Face(11)])
    );
    assert_eq!(
        part.pmi.targets[1].kind,
        TargetKind::Curve(vec![FileItem::Geometry(12)])
    );
    let TargetKind::Placed {
        shape,
        at,
        on,
        movable,
    } = &part.pmi.targets[2].kind
    else {
        panic!()
    };
    assert_eq!(
        *shape,
        TargetShape::Rectangle {
            length: 2.0,
            width: 1.25
        }
    );
    assert!(on.is_empty() && movable.is_none());
    assert_eq!(at.origin().z, 3.0);
    // Left out of the bodies: an area names a face none has here, a curve is supplemental.
    let (on, left) = first_on_bodies(&got, &[]);
    assert_eq!(on.targets.len(), 1);
    assert_eq!(
        left,
        [
            (Record::Target(0), FileItem::Face(11)),
            (Record::Target(1), FileItem::Geometry(12)),
        ]
    );
}

/// SolidCraft's `a_whole_spheres_name_colour_and_seam_pmi_are_kept` (#36265): a ball face's name
/// and colour are the face's, whatever bounds it. PMI on the seam or on one of its ends has that
/// edge or vertex to refer to, so the seam is written then; PMI on the face or on none leaves
/// the pole.
#[test]
fn pmi_on_a_whole_spheres_seam_has_it_written() {
    let body = ball(&at([0.0; 3]), 5.0);
    let sphere = body.faces().next().unwrap().id();
    let seam = body.edges().find(|e| e.ends()[0] != e.ends()[1]).unwrap();
    let red = [(sphere, Colour::opaque([1.0, 0.0, 0.0]).unwrap())];
    let (edge, end) = (seam.id(), seam.ends()[0]);
    for (items, want) in [
        (vec![], [1, 0]),
        (vec![on(0, Item::Face(sphere))], [1, 0]),
        (vec![on(0, Item::Edge(edge))], [0, 1]),
        (vec![on(0, Item::Vertex(end))], [0, 1]),
    ] {
        let mut b = Body::new("Ball", &body);
        b.faces = &red;
        let mut pmi = Pmi::default();
        if !items.is_empty() {
            pmi.datums = vec![Datum {
                letters: "A".into(),
                items: items.clone(),
            }];
        }
        let part = Part {
            name: "Part",
            part_number: "",
            revision: "",
            bodies: vec![b],
            children: Vec::new(),
            pmi,
            ..Part::default()
        };
        let opts = WriteOptions::default().naming_faces([FaceName {
            part: 0,
            body: 0,
            face: sphere,
            name: "bearing".into(),
        }]);
        let w = run(|cx| write(&[part], 0, &opts, cx)).unwrap();
        let text = w.into_parts().0.text;
        let (ex, imp) = read_back(&text);
        assert_eq!(boundaries(&ex)[..2], want, "{items:?}");
        assert!(text.contains("ADVANCED_FACE('bearing',"), "{items:?}");
        assert_eq!(imp.built.len(), 1, "{items:?}");
        let look = presentation(&ex);
        let faces = ex
            .instances()
            .filter(|(id, e)| e.name() == "ADVANCED_FACE" && look.styles.contains_key(id))
            .count();
        assert_eq!(faces, 1, "{items:?}");
    }
}

/// A part written with a dimensioning standard names no external file. The standard is stated as a
/// document reference, the record a part's files are named with, and as a document that is a
/// product, as a managed file is; but it is a title, not a file. That holds as it is written, given
/// to the part's own tolerancing context, and where another system gives it to the part itself.
#[test]
fn a_part_written_with_a_standard_names_no_external_file() {
    let b = block([0.0; 3], [40.0, 30.0, 10.0]);
    for standard in Standard::ALL {
        let part = Part {
            name: "Plate",
            bodies: vec![Body::new("Block", &b)],
            pmi: Pmi {
                standard: Some(standard.clone()),
                datums: vec![Datum {
                    letters: "A".into(),
                    items: vec![on(0, Item::Face(plane(&b, 2, 0.0)))],
                }],
                ..Pmi::default()
            },
            ..Part::default()
        };
        let w = run(|cx| write(&[part], 0, &WriteOptions::default(), cx)).unwrap();
        let file = w.into_parts().0;
        let ex = &file.exchange;
        // The standard is there, as a document reference, and is read back as the standard.
        let applied = named(ex, "APPLIED_DOCUMENT_REFERENCE");
        assert_eq!(applied.len(), 1, "{standard:?}");
        assert_eq!(read_pmi(ex).parts[0].pmi.standard.as_ref(), Some(&standard));

        let context = applied[0].1.params()[2].as_list().unwrap()[0].clone();
        let definition = named(ex, "PRODUCT_DEFINITION")[0].0;
        let document = rid(&applied[0].1.params()[0]);
        let given = |to: u64| format!("APPLIED_DOCUMENT_REFERENCE(#{document},'',(#{to}))");
        let to_part = file.text.replace(&given(rid(&context)), &given(definition));
        assert_ne!(to_part, file.text);
        // Given to the part itself, a standard is not read: the import says its document is unused.
        for (text, unread) in [(&file.text, None), (&to_part, Some(document))] {
            let ex = parse(text).unwrap().exchange;
            let imp = run(|cx| import(&ex, &ReadOptions::default(), cx)).unwrap();
            let unused = |w: &&ImportWarning| matches!(w, ImportWarning::Unused { .. });
            let said: Vec<_> = imp.read.report.warnings.iter().filter(unused).collect();
            match (said.as_slice(), unread) {
                ([], None) => {}
                (
                    [
                        ImportWarning::Unused {
                            what,
                            count: 1,
                            first,
                        },
                    ],
                    Some(document),
                ) if *what == "documents" && *first == document => {}
                _ => panic!("{standard:?}: {said:?}"),
            }
            assert_eq!(imp.built.len(), 1);
            let tree = &imp.read.products;
            assert_eq!(tree.parts.len(), 1, "{standard:?}");
            assert_eq!(tree.parts[0].external_files, vec![], "{standard:?}");
            assert!(scx_step::external::named(tree).is_empty());
        }
    }
}
