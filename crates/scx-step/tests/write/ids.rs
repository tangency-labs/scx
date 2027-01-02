// Written for solidcorex. Apache-2.0.
//! Persistent identifiers handed in with a write and read back (issue 429). What stands on what is
//! checked by the geometry of the faces and edges and by the file's own entity graph.

use super::*;
use scx_p21::protocol::Ap242Edition;
use scx_step::ids::{self, FileTarget, Relationship, Role, Version};
use scx_step::pmi::{General, Note, NoteOn};
use scx_step::write::{
    EditionChoice, Element, IdCause, IdPlace, Identifier, Ids, Omitted, OnUnwritable, PRACTICE,
    Target, plan,
};

fn uuid(k: usize) -> String {
    format!("{k:08x}-1111-5222-8333-444444444444")
}

fn id(k: usize, on: Vec<Target>) -> Identifier {
    Identifier {
        uuid: uuid(k),
        version: Version::V5,
        on,
    }
}

fn item(body: usize, item: Item) -> Target {
    Target::Item {
        part: 0,
        on: on(body, item),
    }
}

/// Which sides of the box `size` the points all lie on: `(axis, far)`. A face has one, an edge
/// two, whatever the size: what the designer calls the same face of a longer box.
fn sides(size: V, points: &[V]) -> Vec<(usize, bool)> {
    let mut out = Vec::new();
    for axis in 0..3 {
        for far in [false, true] {
            let at = if far { size[axis] } else { 0.0 };
            if points.iter().all(|p| (p[axis] - at).abs() < 1e-9) {
                out.push((axis, far));
            }
        }
    }
    out
}

/// The 6 faces and 12 edges of a box with the sides each lies on, in the order of those.
fn named_items(b: &Brep, size: V) -> Vec<(Vec<(usize, bool)>, Item)> {
    let mut out = Vec::new();
    for (axis, length) in size.into_iter().enumerate() {
        for far in [false, true] {
            let v = if far { length } else { 0.0 };
            out.push((vec![(axis, far)], Item::Face(plane(b, axis, v))));
        }
    }
    let mut edges: Vec<_> = b
        .edges()
        .map(|e| {
            let ends: Vec<V> = e.ends().iter().map(|v| point(b, *v)).collect();
            (sides(size, &ends), Item::Edge(e.id()))
        })
        .collect();
    edges.sort_by(|a, b| a.0.cmp(&b.0));
    out.extend(edges);
    out
}

/// A box with the length across it as a dimension.
fn box_part(b: &Brep, size: V) -> Part<'_> {
    let ends = [0.0, size[0]].map(|x| vec![on(0, Item::Face(plane(b, 0, x)))]);
    let [from, to] = ends;
    let across = dim(
        Measured::Distance {
            location: Location::Linear,
            from,
            to,
        },
        size[0],
        None,
        None,
        None,
    );
    Part {
        name: "Box",
        part_number: "P-1",
        revision: "A",
        bodies: vec![Body::new("Box", b)],
        pmi: Pmi {
            dimensions: vec![across],
            ..Pmi::default()
        },
        ..Part::default()
    }
}

/// The designer's 21: the product, the version, 6 faces, 12 edges and the dimension.
fn box_ids(b: &Brep, size: V) -> Ids {
    let mut on = vec![Target::Product { part: 0 }, Target::Version { part: 0 }];
    on.extend(named_items(b, size).into_iter().map(|(_, i)| item(0, i)));
    on.push(Target::Record {
        part: 0,
        record: Record::Dimension(0),
    });
    Ids {
        identifiers: on
            .into_iter()
            .enumerate()
            .map(|(k, t)| id(k, vec![t]))
            .collect(),
        relationships: vec![],
    }
}

/// With no edition named, which puts the file into the fourth.
fn carrying(ids: Ids) -> WriteOptions {
    WriteOptions::default()
        .without_validation()
        .identifying(ids)
}

/// The file of `parts`, with nothing left out of it.
fn text(parts: &[Part<'_>], opts: &WriteOptions) -> String {
    let w = run(|cx| write(parts, 0, opts, cx)).unwrap();
    assert_eq!(w.omitted, vec![]);
    if !opts.ids.is_empty() {
        assert_eq!(w.edition, Ap242Edition::Fourth);
    }
    w.into_parts().0.text
}

/// The identifiers and relationships among `omitted`.
fn omitted_ids(omitted: &[(usize, Omitted)]) -> Vec<(IdPlace, IdCause)> {
    let of = |o: &(usize, Omitted)| match &o.1 {
        Omitted::Id { at, cause } => Some((*at, cause.clone())),
        _ => None,
    };
    omitted.iter().filter_map(of).collect()
}

/// What `opts` leaves out of the file of `parts`. The plan says the same before the write, the
/// file is byte for byte that of the identifiers without those listed, taken out by hand, and
/// the strict option refuses it with the first of them.
fn left_out(parts: &[Part<'_>], opts: &WriteOptions) -> Vec<(IdPlace, IdCause)> {
    let w = run(|cx| write(parts, 0, opts, cx)).unwrap();
    let planned = run(|cx| plan(parts, 0, opts, cx)).unwrap();
    assert_eq!(planned.omitted, w.omitted);
    assert_eq!((planned.edition, &planned.needing), (w.edition, &w.needing));
    let left = omitted_ids(&w.omitted);
    let at: Vec<IdPlace> = left.iter().map(|x| x.0).collect();
    let mut kept = opts.clone();
    let mut k = 0;
    kept.ids.identifiers.retain(|_| {
        k += 1;
        !at.contains(&IdPlace::Identifier(k - 1))
    });
    let mut k = 0;
    kept.ids.relationships.retain(|_| {
        k += 1;
        !at.contains(&IdPlace::Relationship(k - 1))
    });
    assert_eq!(kept.ids.len() + left.len(), opts.ids.len());
    let without = run(|cx| write(parts, 0, &kept, cx)).unwrap();
    assert_eq!(omitted_ids(&without.omitted), vec![]);
    assert!(without.into_parts().0.text == w.into_parts().0.text);
    let strict = opts.clone().refusing_unwritable();
    assert_eq!(strict.unwritable, OnUnwritable::Refuse);
    let refused = run(|cx| write(parts, 0, &strict, cx));
    match left.first() {
        Some((at, cause)) => assert_eq!(
            refused.unwrap_err(),
            WriteError::Id {
                at: *at,
                cause: cause.clone()
            }
        ),
        None => assert!(refused.is_ok()),
    }
    left
}

/// The file entity each identifier of `ex` stands on, which is one.
fn standing(ex: &Exchange) -> Vec<(String, FileTarget)> {
    let got = ids::read(ex);
    assert_eq!(got.notes, []);
    got.identifiers
        .into_iter()
        .map(|i| {
            assert_eq!(i.on.len(), 1, "{i:?}");
            (i.uuid, i.on[0])
        })
        .collect()
}

/// Writes the box of `size` with the 21 identifiers and checks, on the file read back, that each
/// is on what it was handed in for: the same product, the same version, the faces and edges on
/// the same sides, the dimension of the box's length. Gives the UUIDs.
fn boxed(size: V) -> Vec<String> {
    let b = block([0.0; 3], size);
    let handed = box_ids(&b, size);
    assert_eq!(handed.identifiers.len(), 21);
    let text = text(&[box_part(&b, size)], &carrying(handed));
    assert_eq!(text.matches("=V5_UUID_ATTRIBUTE(").count(), 21);
    let (ex, imp) = read_back(&text);
    let standing = standing(&ex);
    let uuids: Vec<String> = standing.iter().map(|x| x.0.clone()).collect();
    assert_eq!(uuids, (0..21).map(uuid).collect::<Vec<_>>());

    let part = &imp.read.products.parts[0];
    let FileTarget::Product(shape) = standing[0].1 else {
        panic!("{:?}", standing[0]);
    };
    assert_eq!(get(&ex, shape).name(), "PRODUCT_DEFINITION_SHAPE");
    assert_eq!(rid(&get(&ex, shape).params()[2]), part.definition);
    assert_eq!(standing[1].1, FileTarget::Version(part.definition));

    let built = &imp.built[0].body;
    let got = ids::read(&ex).identifiers;
    let on = ids::on_bodies(&got, &imp.built);
    let sides_of: Vec<_> = named_items(&b, size).into_iter().map(|x| x.0).collect();
    for (k, want) in sides_of.iter().enumerate() {
        let [found] = &on.of(&got[k + 2])[..] else {
            panic!("{:?}", got[k + 2]);
        };
        let ends: Vec<V> = match found.item {
            Item::Edge(e) => built.edge(e).unwrap().ends().to_vec(),
            Item::Face(f) => {
                let [side] = want[..] else { panic!("{want:?}") };
                let v = if side.1 { size[side.0] } else { 0.0 };
                assert_eq!(f, plane(built, side.0, v));
                continue;
            }
            _ => panic!("{found:?}"),
        }
        .into_iter()
        .map(|v| point(built, v))
        .collect();
        assert_eq!(&sides(size, &ends), want);
    }

    let pmi = read_pmi(&ex);
    let FileTarget::Pmi(dimension) = standing[20].1 else {
        panic!("{:?}", standing[20]);
    };
    let found = pmi.parts[0].ids.records();
    assert_eq!(found.get(&dimension), Some(&Record::Dimension(0)));
    assert_eq!(pmi.parts[0].pmi.dimensions[0].value, Some(size[0]));
    uuids
}

#[test]
fn a_box_reads_back_the_21_identifiers_it_was_written_with() {
    boxed([20.0, 30.0, 10.0]);
}

#[test]
fn a_box_made_longer_keeps_its_21_identifiers() {
    assert_eq!(boxed([20.0, 30.0, 10.0]), boxed([25.0, 30.0, 10.0]));
}

/// With none named the file is in the edition the identifiers need, and says for what; a lower
/// one that is named leaves all of them out, and the file is the one without them.
#[test]
fn a_lower_edition_named_leaves_the_identifiers_out_and_none_named_is_the_fourth() {
    let size = [20.0, 30.0, 10.0];
    let b = block([0.0; 3], size);
    let part = [box_part(&b, size)];
    let mut ids = box_ids(&b, size);
    ids.relationships.push(split(30, 31, 1));
    let opts = carrying(ids);
    assert_eq!(opts.edition, EditionChoice::LowestThatFits);
    let w = run(|cx| write(&part, 0, &opts, cx)).unwrap();
    assert_eq!(w.edition, Ap242Edition::Fourth);
    let places: Vec<IdPlace> = (0..21)
        .map(IdPlace::Identifier)
        .chain([IdPlace::Relationship(0)])
        .collect();
    let needing: Vec<IdPlace> = w
        .needing
        .iter()
        .map(|n| match n.element {
            Element::Id { at } if n.first == Ap242Edition::Fourth => at,
            _ => panic!("{n:?}"),
        })
        .collect();
    assert_eq!(needing, places);
    assert_eq!(left_out(&part, &opts), []);

    for asked in [
        Ap242Edition::First,
        Ap242Edition::Second,
        Ap242Edition::Third,
    ] {
        let named = opts.clone().in_edition(asked);
        let first = Ap242Edition::Fourth;
        let want: Vec<_> = places
            .iter()
            .map(|at| (*at, IdCause::Edition { first }))
            .collect();
        assert_eq!(left_out(&part, &named), want);
        let w = run(|cx| write(&part, 0, &named, cx)).unwrap();
        assert_eq!((w.edition, w.needing.len()), (asked, 0));
        let e = run(|cx| write(&part, 0, &named.clone().refusing_unwritable(), cx)).unwrap_err();
        assert_eq!(e.name(), "step_id_edition");
        assert!(
            e.one_line()
                .to_string()
                .contains("needs edition 4 of AP242")
        );
    }
}

/// Identifiers none of which writes ask for no edition.
#[test]
fn what_does_not_write_asks_for_no_edition() {
    let b = block([0.0; 3], [1.0; 3]);
    let opts = carrying(Ids {
        identifiers: vec![id(1, vec![])],
        relationships: vec![split(2, 3, 3)],
    });
    let want = [
        (IdPlace::Identifier(0), IdCause::NoItems),
        (IdPlace::Relationship(0), IdCause::Circular),
    ];
    assert_eq!(left_out(&[plain(&b)], &opts), want);
    let w = run(|cx| write(&[plain(&b)], 0, &opts, cx)).unwrap();
    assert_eq!((w.edition, w.needing), (Ap242Edition::First, vec![]));
}

fn split(own: usize, from: usize, to: usize) -> Relationship {
    Relationship {
        uuid: uuid(own),
        uuid_1: uuid(from),
        uuid_2: uuid(to),
        role: Role::Split,
    }
}

#[test]
fn an_identifier_that_cannot_stand_is_left_out_with_its_cause() {
    let size = [20.0, 30.0, 10.0];
    let b = block([0.0; 3], size);
    let left = |change: &dyn Fn(&mut Ids)| {
        let mut ids = box_ids(&b, size);
        change(&mut ids);
        left_out(&[box_part(&b, size)], &carrying(ids))
    };
    let id_ = IdPlace::Identifier;
    let corner = on(0, Item::Vertex(vertex(&b, [0.0; 3])));
    let centre = on(0, Item::Centre(plane(&b, 0, 0.0)));

    // Which of the two was meant is not known, so neither is written.
    let twice = left(&|i| i.identifiers[7].uuid = uuid(3).to_uppercase());
    let repeated = |uuid: String| IdCause::Repeated { uuid };
    let upper = uuid(3).to_uppercase();
    assert_eq!(
        twice,
        [(id_(3), repeated(uuid(3))), (id_(7), repeated(upper))]
    );

    let short = left(&|i| {
        i.identifiers[4].uuid.pop();
    });
    let text = uuid(4)[..35].to_owned();
    assert_eq!(short, [(id_(4), IdCause::NotAUuid { text })]);

    let on_vertex = left(&|i| i.identifiers[5].on = vec![item(0, corner.item.clone())]);
    let cause = IdCause::Vertex {
        part: 0,
        on: corner,
    };
    assert_eq!(on_vertex, [(id_(5), cause)]);

    let on_centre = left(&|i| i.identifiers[5].on = vec![item(0, centre.item.clone())]);
    let cause = IdCause::Centre {
        part: 0,
        on: centre,
    };
    assert_eq!(on_centre, [(id_(5), cause)]);

    let axis = Item::Construction(0);
    let on_axis = left(&|i| i.identifiers[5].on = vec![item(0, axis.clone())]);
    let [(place, cause)] = &on_axis[..] else {
        panic!("{on_axis:?}")
    };
    assert_eq!(*place, id_(5));
    assert!(matches!(cause, IdCause::Geometry { part: 0, on } if on.item == axis));
    assert_eq!(cause.name(), "step_id_geometry");
    assert_eq!(
        cause.to_string(),
        "construction item 0 of part 0 takes none"
    );

    let on_nothing = left(&|i| i.identifiers[6].on.clear());
    assert_eq!(on_nothing, [(id_(6), IdCause::NoItems)]);
    // Beside an item that is there: with that one alone it would read as if the other were gone.
    for target in [
        Target::Product { part: 1 },
        Target::Version { part: 9 },
        Target::Occurrence { part: 0, child: 0 },
        Target::Body { part: 0, body: 1 },
        item(1, Item::Face(plane(&b, 0, 0.0))),
        Target::Record {
            part: 0,
            record: Record::Dimension(1),
        },
        Target::Record {
            part: 0,
            record: Record::Datum(0),
        },
    ] {
        let got = left(&|i| i.identifiers[2].on.push(target.clone()));
        assert_eq!(got, [(id_(2), IdCause::NotWritten { target })]);
    }
}

/// An identifier of a PMI record that is left out goes with it, and is listed for that.
#[test]
fn an_identifier_goes_with_its_record() {
    let size = [20.0, 30.0, 10.0];
    let b = block([0.0; 3], size);
    let mut part = box_part(&b, size);
    part.pmi.dimensions[0].value = Some(0.0);
    let opts = carrying(box_ids(&b, size));
    let w = run(|cx| write(&[part.clone()], 0, &opts, cx)).unwrap();
    let record = Record::Dimension(0);
    let cause = IdCause::RecordLeftOut { part: 0, record };
    assert_eq!(omitted_ids(&w.omitted), [(IdPlace::Identifier(20), cause)]);
    assert_eq!(w.edition, Ap242Edition::Fourth, "the other 20 are written");
    // The strict option names the record, which is what is wrong.
    let strict = opts.refusing_unwritable();
    let e = run(|cx| write(&[part], 0, &strict, cx)).unwrap_err();
    assert!(matches!(e, WriteError::Pmi { record: r, .. } if r == record));
}

#[test]
fn a_relationship_the_schema_forbids_is_left_out_with_its_cause() {
    let b = block([0.0; 3], [1.0; 3]);
    let left = |relationships: Vec<Relationship>| -> Vec<(usize, &'static str)> {
        let opts = carrying(Ids {
            identifiers: vec![id(100, vec![Target::Product { part: 0 }])],
            relationships,
        });
        left_out(&[plain(&b)], &opts)
            .into_iter()
            .map(|(at, cause)| match at {
                IdPlace::Relationship(k) => (k, cause.name()),
                IdPlace::Identifier(k) => (1000 + k, cause.name()),
            })
            .collect()
    };
    let repeated = "step_id_repeated";
    // The part's own UUID, given to a relationship too.
    assert_eq!(
        left(vec![split(100, 1, 2)]),
        [(1000, repeated), (0, repeated)]
    );
    assert_eq!(
        left(vec![split(1, 2, 3), split(1, 4, 5), split(6, 2, 3)]),
        [(0, repeated), (1, repeated)]
    );
    assert_eq!(left(vec![split(1, 1, 2)]), [(0, repeated)]);
    assert_eq!(left(vec![split(1, 2, 1)]), [(0, repeated)]);
    let mut bad = split(1, 2, 3);
    bad.uuid_2.clear();
    assert_eq!(left(vec![bad]), [(0, "step_id_not_a_uuid")]);
    let circular = "step_id_circular";
    assert_eq!(left(vec![split(1, 2, 2)]), [(0, circular)]);
    // 5 to 6 to 7 and back to 5; 4 leads in, 8 out and on to a circle of its own with 9.
    let around = vec![
        split(10, 4, 5),
        split(11, 5, 6),
        split(12, 6, 7),
        split(13, 7, 5),
        split(14, 7, 8),
        split(15, 8, 9),
        split(16, 9, 8),
    ];
    let round = [1, 2, 3, 5, 6].map(|k| (k, circular));
    assert_eq!(left(around), round);
    // A long chain has no circle, however long.
    let chain = (0..20_000).map(|k| split(100_000 + k, k + 200, k + 201));
    assert_eq!(left(chain.collect()), []);
}

/// A bar whose round is drawn as two half circles, so its wall is two faces.
fn halves() -> (Brep, [FaceId; 2]) {
    use scx_num::frame::Sense;
    use scx_num::vector2d::Point2;
    use scx_planar::{Region, Segment};
    let (o, a, b) = ([0.0, 0.0], [5.0, 0.0], [-5.0, 0.0]);
    let half = |from: [f64; 2], to: [f64; 2]| {
        Segment::arc(
            Point2::from(o),
            Point2::from(from),
            Point2::from(to),
            Sense::Forward,
        )
    };
    let region = Region::new(vec![half(a, b), half(b, a)], vec![], doc().resolution()).unwrap();
    let span = scx_make::Span::new(mm(0.0), mm(10.0));
    let body = scx_make::extrude(&region, &at([0.0; 3]), span, &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    let walls = cylinders(&body);
    assert_eq!(walls.len(), 2);
    let walls = [walls[0].1, walls[1].1];
    (body, walls)
}

fn plain<'a>(b: &'a Brep) -> Part<'a> {
    Part {
        name: "Part",
        bodies: vec![Body::new("Body", b)],
        ..Part::default()
    }
}

#[test]
fn one_identifier_on_two_half_cylinders_reads_back_as_one_with_two_faces() {
    let (b, walls) = halves();
    // Handed in twice, a face is still one of the two.
    let on = [walls[0], walls[1], walls[0]].map(|f| item(0, Item::Face(f)));
    let ids = Ids {
        identifiers: vec![id(1, on.to_vec())],
        relationships: vec![],
    };
    let (ex, imp) = read_back(&text(&[plain(&b)], &carrying(ids)));
    let got = ids::read(&ex).identifiers;
    assert_eq!(got.len(), 1);
    assert_eq!(got[0].on.len(), 2);
    let found: std::collections::BTreeSet<Item> = ids::on_bodies(&got, &imp.built)
        .of(&got[0])
        .iter()
        .map(|on| on.item.clone())
        .collect();
    let built = cylinders(&imp.built[0].body);
    assert_eq!(found, built.iter().map(|x| Item::Face(x.1)).collect());
    assert_eq!(found.len(), 2);
}

/// The identifier of every PMI record is on the entity the reader takes the record from, and a
/// datum's on its feature: the `DATUM_FEATURE`, or the size that is one, never the `DATUM`.
#[test]
fn the_identifier_of_a_datum_stands_on_its_feature() {
    let (bodies, mut pmi) = every_kind();
    pmi.notes = [NoteOn::Part, NoteOn::Record(Record::Datum(1))]
        .map(|on| Note::new("DEBURR", on))
        .into();
    pmi.unspecified = vec![pmi.tolerances[0].clone()];
    pmi.unspecified[0].items.clear();
    pmi.unspecified[0].lower.clear();
    pmi.overall = pmi.unspecified.clone();
    pmi.general = vec![General::new("ISO 2768-1", "m")];
    let mut records: Vec<Record> = (0..pmi.datums.len()).map(Record::Datum).collect();
    records.extend((0..pmi.dimensions.len()).map(Record::Dimension));
    records.extend((0..pmi.tolerances.len()).map(Record::Tolerance));
    records.extend((0..pmi.targets.len()).map(Record::Target));
    records.extend((0..pmi.notes.len()).map(Record::Note));
    records.extend([
        Record::Overall(0),
        Record::Unspecified(0),
        Record::General(0),
    ]);
    let identifiers = records
        .iter()
        .enumerate()
        .map(|(k, &record)| id(k, vec![Target::Record { part: 0, record }]))
        .collect();
    let part = Part {
        name: "Part",
        bodies: bodies.iter().map(|b| Body::new("Body", b)).collect(),
        pmi,
        ..Part::default()
    };
    let opts = carrying(Ids {
        identifiers,
        relationships: vec![],
    });
    let ex = parse(&text(&[part], &opts)).unwrap().exchange;
    let standing = standing(&ex);
    assert_eq!(standing.len(), records.len());
    let found = read_pmi(&ex).parts[0].ids.records();
    for ((_, on), record) in standing.iter().zip(&records) {
        let entity = match (*on, record) {
            // Its property has no name that says what it is.
            (FileTarget::Attribute(entity), Record::General(_)) => entity,
            (FileTarget::Pmi(entity), _) => entity,
            _ => panic!("{on:?}"),
        };
        assert_eq!(found.get(&entity), Some(record));
        let e = get(&ex, entity);
        assert!(!e.has("DATUM"), "{record:?}");
        if matches!(record, Record::Datum(_)) {
            assert_eq!(e.name(), "DATUM_FEATURE");
        }
    }
}

#[test]
fn a_split_in_two_reads_back_with_its_direction() {
    let b = block([0.0; 3], [1.0; 3]);
    let relationships = vec![split(1, 7, 8), split(2, 7, 9)];
    let ids = Ids {
        identifiers: vec![],
        relationships: relationships.clone(),
    };
    let ex = parse(&text(&[plain(&b)], &carrying(ids))).unwrap();
    let got = ids::read(&ex.exchange);
    let back: Vec<Relationship> = got.relationships.into_iter().map(|x| x.1).collect();
    assert_eq!(back, relationships);
}

/// With identifiers the file is the file without them and more: the line that names the
/// practice, and the new entities after all others. Without any it is the same bytes. (That
/// those are the bytes written before there were identifiers, `edition`'s golden file shows.)
#[test]
fn identifiers_change_nothing_else_of_the_file() {
    let size = [20.0, 30.0, 10.0];
    let b = block([0.0; 3], size);
    let part = [box_part(&b, size)];
    // What the file without them is in the fourth edition, which has nothing to do with them.
    let without = WriteOptions::default().in_edition(Ap242Edition::Fourth);
    let without = without.without_validation();
    let before = text(&part, &without);
    let none = without.clone().identifying(Ids::default());
    assert!(text(&part, &none) == before);

    let after = text(&part, &carrying(box_ids(&b, size)));
    let rest = |text: &str| -> Vec<String> {
        text.lines()
            .filter(|l| !l.contains("V5_UUID_ATTRIBUTE") && !l.starts_with("FILE_DESCRIPTION"))
            .map(str::to_owned)
            .collect()
    };
    assert_eq!(rest(&after), rest(&before));
    let said = parse(&after).unwrap().exchange.header.file_description();
    assert_eq!(said.unwrap().description, [PRACTICE]);

    // A caller that names the practice itself has it once.
    let mut opts = carrying(box_ids(&b, size));
    opts.description = vec!["mine".into(), PRACTICE.into()];
    assert_eq!(text(&part, &opts).matches(PRACTICE).count(), 1);
}

/// Each part of an assembly has its own product and version; a part the root does not reach is
/// not in the file, so nothing can stand on it.
#[test]
fn each_part_of_an_assembly_has_its_own_identifiers() {
    let b = block([0.0; 3], [1.0; 3]);
    let child = Child::new(1, at([5.0, 0.0, 0.0]));
    let part = |name, children| Part {
        name,
        children,
        ..plain(&b)
    };
    let parts = [
        part("Top", vec![child]),
        part("Under", vec![]),
        part("Loose", vec![]),
    ];
    let both = |part| [Target::Product { part }, Target::Version { part }];
    let ids_on = |of: &[usize]| Ids {
        identifiers: of
            .iter()
            .flat_map(|&p| both(p))
            .enumerate()
            .map(|(k, t)| id(k, vec![t]))
            .collect(),
        relationships: vec![],
    };
    let file = text(&parts, &carrying(ids_on(&[1, 0])));
    let (ex, imp) = read_back(&file);
    let definition = |name: &str| {
        let parts = &imp.read.products.parts;
        parts.iter().find(|p| p.name == name).unwrap().definition
    };
    let standing = standing(&ex);
    for (at, name) in [(0, "Under"), (2, "Top")] {
        let FileTarget::Product(shape) = standing[at].1 else {
            panic!("{:?}", standing[at]);
        };
        assert_eq!(rid(&get(&ex, shape).params()[2]), definition(name));
        assert_eq!(standing[at + 1].1, FileTarget::Version(definition(name)));
    }
    let opts = carrying(ids_on(&[2]));
    let w = run(|cx| write(&parts, 0, &opts, cx)).unwrap();
    assert!(w.omitted.iter().all(|(part, _)| *part == 2), "by part");
    let left = left_out(&parts, &opts);
    let names: Vec<_> = left.iter().map(|x| x.1.name()).collect();
    assert_eq!(names, ["step_id_not_written"; 2]);
}

/// Identifiers on everything one can stand on, in an assembly that uses one part twice, are read
/// back on what they were written on: the parts and their versions, each use of a part, the
/// bodies, a face, an edge and the PMI records.
#[test]
fn identifiers_on_everything_come_back_where_they_were() {
    let (bodies, pmi) = every_kind();
    let shell = ball(&at([0.0; 3]), 12.5);
    let hole = ball(&at([0.0; 3]), 10.0);
    let hollow = run(|cx| boolean(&shell, &hole, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let place = |part, x| Child::new(part, at([x, 0.0, 0.0]));
    let parts = [
        Part {
            name: "Top",
            children: vec![place(1, 0.0), place(2, 200.0), place(1, 400.0)],
            ..Part::default()
        },
        Part {
            name: "Pins",
            bodies: bodies.iter().map(|b| Body::new("Pin", b)).collect(),
            pmi: pmi.clone(),
            ..Part::default()
        },
        plain(&hollow),
    ];
    let face = plane(&bodies[0], 2, 10.0);
    let edge = edge(&bodies[0], |p| p[2].abs() < 1e-9 && p[1].abs() < 1e-9);
    let mut on = Vec::new();
    for part in 0..3 {
        on.extend([Target::Product { part }, Target::Version { part }]);
    }
    on.extend((0..3).map(|child| Target::Occurrence { part: 0, child }));
    on.extend((0..3).map(|body| Target::Body { part: 1, body }));
    on.push(Target::Body { part: 2, body: 0 });
    for item in [Item::Face(face), Item::Edge(edge)] {
        on.push(Target::Item {
            part: 1,
            on: super::on(0, item),
        });
    }
    let mut records: Vec<Record> = (0..pmi.datums.len()).map(Record::Datum).collect();
    records.extend((0..pmi.dimensions.len()).map(Record::Dimension));
    records.extend((0..pmi.tolerances.len()).map(Record::Tolerance));
    on.extend(
        records
            .iter()
            .map(|&record| Target::Record { part: 1, record }),
    );
    let identifiers = on.iter().enumerate().map(|(k, t)| id(k, vec![t.clone()]));
    let opts = carrying(Ids {
        identifiers: identifiers.collect(),
        relationships: vec![split(1000, 1001, 0)],
    });
    let (ex, imp) = read_back(&text(&parts, &opts));
    let got = ids::read(&ex);
    assert_eq!(got.notes, []);
    assert_eq!(got.relationships.len(), 1);
    let uuids: Vec<&str> = got.identifiers.iter().map(|i| &*i.uuid).collect();
    assert_eq!(uuids, (0..on.len()).map(uuid).collect::<Vec<_>>());

    // Each back in the caller's terms, by what the import says of the entity.
    let tree = &imp.read.products;
    let part_of = |definition: u64| {
        let is = |p: &&scx_step::Part| p.definition == definition;
        let name = &tree.parts.iter().find(is).unwrap().name;
        parts.iter().position(|p| p.name == name).unwrap()
    };
    let pins = read_pmi(&ex).parts[0].ids.records();
    let on_bodies = ids::on_bodies(&got.identifiers, &imp.built);
    // The bodies come in the order they were written.
    let written = [(1, 0), (1, 1), (1, 2), (2, 0)];
    assert_eq!(imp.built.len(), written.len());
    for (target, read) in on.iter().zip(&got.identifiers) {
        let [stands] = read.on[..] else {
            panic!("{read:?}");
        };
        match (target.clone(), stands) {
            (Target::Product { part }, FileTarget::Product(shape)) => {
                assert_eq!(part_of(rid(&get(&ex, shape).params()[2])), part);
            }
            (Target::Version { part }, FileTarget::Version(d)) => assert_eq!(part_of(d), part),
            (Target::Occurrence { part: 0, child }, FileTarget::Occurrence(e)) => {
                let by = |i: &&scx_step::Instance| i.by.as_ref().is_some_and(|b| b.entity == e);
                let used = tree.instances.iter().find(by).unwrap();
                let given = &parts[0].children[child];
                assert_eq!(part_of(tree.parts[used.part].definition), given.part);
                let origin = used
                    .world
                    .placed()
                    .unwrap()
                    .apply(Point3::new(0.0, 0.0, 0.0));
                let want = given.placement.origin();
                assert!((origin.x - want.x).abs() < 1e-9, "each use is its own");
            }
            (Target::Body { part, body }, FileTarget::Geometry { item, aspect: None }) => {
                let k = imp.built.iter().position(|b| b.entity == item).unwrap();
                assert_eq!(written[k], (part, body));
            }
            (Target::Item { part: 1, on }, FileTarget::Face(_) | FileTarget::Edge(_)) => {
                let [found] = &on_bodies.of(read)[..] else {
                    panic!("{read:?}");
                };
                assert_eq!(found.body, 0);
                let is = &imp.built[0].body;
                match (&on.item, &found.item) {
                    (Item::Face(_), Item::Face(f)) => assert_eq!(*f, plane(is, 2, 10.0)),
                    (Item::Edge(_), Item::Edge(e)) => {
                        let low = |p: V| p[2].abs() < 1e-9 && p[1].abs() < 1e-9;
                        let ends = is.edge(*e).unwrap().ends();
                        assert!(ends.iter().all(|v| low(point(is, *v))));
                    }
                    x => panic!("{x:?}"),
                }
            }
            (Target::Record { part: 1, record }, FileTarget::Pmi(e)) => {
                assert_eq!(pins.get(&e), Some(&record));
            }
            x => panic!("{x:?}"),
        }
    }
}

/// A body of two blocks apart is two solids in the file. The body's identifier stands on both,
/// that of a face or an edge on the one block that has it, and none is on the other's.
#[test]
fn a_body_of_two_solids_has_each_identifier_where_it_belongs() {
    let (near, far) = (block([0.0; 3], [1.0; 3]), block([5.0, 0.0, 0.0], [1.0; 3]));
    let b = run(|cx| boolean(&near, &far, BooleanOp::Union, cx))
        .unwrap()
        .body;
    let end = plane(&b, 0, 6.0);
    let low = edge(&b, |p| p[0] > 4.0 && p[1].abs() < 1e-9 && p[2].abs() < 1e-9);
    let on = [
        Target::Body { part: 0, body: 0 },
        item(0, Item::Face(end)),
        item(0, Item::Edge(low)),
    ];
    let ids = Ids {
        identifiers: (0..3).map(|k| id(k, vec![on[k].clone()])).collect(),
        relationships: vec![],
    };
    let (ex, imp) = read_back(&text(&[plain(&b)], &carrying(ids)));
    let got = ids::read(&ex);
    assert_eq!(got.notes, []);
    let on_bodies = ids::on_bodies(&got.identifiers, &imp.built);
    let solids: Vec<FileTarget> = imp
        .built
        .iter()
        .map(|b| FileTarget::Geometry {
            item: b.entity,
            aspect: None,
        })
        .collect();
    assert_eq!(solids.len(), 2);
    assert_eq!(got.identifiers[0].on, solids);
    let [face] = &on_bodies.of(&got.identifiers[1])[..] else {
        panic!("{got:?}")
    };
    let [line] = &on_bodies.of(&got.identifiers[2])[..] else {
        panic!("{got:?}")
    };
    assert_eq!(line.body, face.body);
    let is = &imp.built[face.body].body;
    assert_eq!(face.item, Item::Face(plane(is, 0, 6.0)));
    let Item::Edge(e) = line.item else {
        panic!("{line:?}")
    };
    for v in is.edge(e).unwrap().ends() {
        let p = point(is, v);
        assert!(
            p[0] > 4.0 && p[1].abs() < 1e-9 && p[2].abs() < 1e-9,
            "{p:?}"
        );
    }
}

/// A whole sphere is bounded by its pole and its seam is not written; an identifier on the seam
/// has it written, as PMI on it does.
#[test]
fn an_identifier_on_a_whole_spheres_seam_has_it_written() {
    let b = ball(&at([0.0; 3]), 5.0);
    let seam = b.edges().find(|e| e.ends()[0] != e.ends()[1]).unwrap().id();
    let ids = Ids {
        identifiers: vec![id(1, vec![item(0, Item::Edge(seam))])],
        relationships: vec![],
    };
    let ex = parse(&text(&[plain(&b)], &carrying(ids))).unwrap();
    let [(_, FileTarget::Edge(e))] = standing(&ex.exchange)[..] else {
        panic!()
    };
    assert_eq!(get(&ex.exchange, e).name(), "EDGE_CURVE");
}

/// The seams of the balls named, and no others, are written, each in its own body, in two parts
/// whose bodies and edges have the same numbers. Left out for the edition, they name no edge.
#[test]
fn each_edge_named_is_written_in_its_own_part_and_body() {
    let radii = [[5.0, 6.0, 7.0], [8.0, 9.0, 10.0]];
    let balls = radii.map(|of| of.map(|r| ball(&at([0.0; 3]), r)));
    let seam = |b: &Brep| b.edges().find(|e| e.ends()[0] != e.ends()[1]).unwrap().id();
    let one = seam(&balls[0][0]);
    assert!(balls.iter().flatten().all(|b| seam(b) == one));
    let part = |k: usize, children| Part {
        name: ["Top", "Under"][k],
        bodies: balls[k].iter().map(|b| Body::new("Ball", b)).collect(),
        children,
        ..Part::default()
    };
    let child = Child::new(1, at([50.0, 0.0, 0.0]));
    let parts = [part(0, vec![child]), part(1, vec![])];
    let named = [(1, 0), (0, 1), (1, 2)];
    let identifiers = named.iter().enumerate().map(|(k, &(part, body))| {
        let on = on(body, Item::Edge(one));
        id(k, vec![Target::Item { part, on }])
    });
    let opts = carrying(Ids {
        identifiers: identifiers.collect(),
        relationships: vec![],
    });
    let file = text(&parts, &opts);
    assert_eq!(file.matches("=EDGE_CURVE(").count(), named.len());
    let (ex, imp) = read_back(&file);
    let got = ids::read(&ex).identifiers;
    let on = ids::on_bodies(&got, &imp.built);
    assert_eq!(got.len(), named.len());
    for (read, (part, body)) in got.iter().zip(named) {
        let [found] = &on.of(read)[..] else {
            panic!("{read:?}")
        };
        let Item::Edge(e) = found.item else {
            panic!("{found:?}")
        };
        let built = &imp.built[found.body].body;
        let [a, b] = built.edge(e).unwrap().ends().map(|v| point(built, v));
        let across = (0..3)
            .map(|k| (a[k] - b[k]) * (a[k] - b[k]))
            .sum::<f64>()
            .sqrt();
        assert!((across - 2.0 * radii[part][body]).abs() < 1e-9, "{across}");
    }
    let lower = opts.in_edition(Ap242Edition::First);
    assert_eq!(left_out(&parts, &lower).len(), named.len());
    let w = run(|cx| write(&parts, 0, &lower, cx)).unwrap();
    assert!(!w.into_parts().0.text.contains("=EDGE_CURVE("));
}

/// A UUID another system made is written as it came: its letters, its kind, also where the
/// version digit says otherwise (the practice's §4.3.5.1 example has `A`).
#[test]
fn a_foreign_uuid_is_written_letter_for_letter() {
    let b = block([0.0; 3], [1.0; 3]);
    let foreign = [
        ("D6DEF23B-76ED-A5DE-03CC-78238E586F87", Version::V5),
        ("2723d061-c3bf-4f9e-98aa-cfb73feeab98", Version::V4),
    ];
    let on = [Target::Product { part: 0 }, Target::Version { part: 0 }];
    let identifiers = foreign
        .iter()
        .zip(on)
        .map(|(&(uuid, version), on)| Identifier {
            uuid: uuid.into(),
            version,
            on: vec![on],
        })
        .collect();
    let opts = carrying(Ids {
        identifiers,
        relationships: vec![],
    });
    let ex = parse(&text(&[plain(&b)], &opts)).unwrap();
    let got = ids::read(&ex.exchange).identifiers;
    let got: Vec<_> = got.iter().map(|i| (i.uuid.as_str(), i.version)).collect();
    assert_eq!(got, foreign);
}
