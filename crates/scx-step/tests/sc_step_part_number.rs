// Written for solidcorex. Apache-2.0.
//! SolidCraft's `step_out::part_number_tests` (row PF6089), restated over scx's STEP writer and
//! reader: a product's part number is `PRODUCT.id` and its revision
//! `PRODUCT_DEFINITION_FORMATION.id`, each written as given (empty: none), with the product's
//! name in `PRODUCT.name`; a given part number is also written as the definition's
//! `part_number` property (the pin's `solidcore_step::write::product`), so a reader can tell
//! one that reads like a name from a name an older writer used as the id. The ids read back as
//! written, for a single part and for a child in an assembly. SolidCraft's own reading of them
//! (placeholders such as `UNKNOWN` and `ANY` left out, an old file's name-as-id dropped) is the
//! application's and is not restated here. Every file here is written by these tests.
#![allow(
    missing_docs,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_num::budget::Stop;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_p21::exchange::Param;
use scx_p21::{Exchange, parse};
use scx_step::write::{
    Body, Child, FileNames, Omitted, Part, WriteOptions, plan, plan_files, write, write_files,
};
use scx_step::{ReadOptions, import, read};
use std::collections::BTreeSet;
use std::fmt::Write as _;

fn run<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn identity() -> Frame {
    Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap()
}

/// SolidCraft's `box_solid(0, (20, 10, 5))`.
fn block() -> Brep {
    let size = [20.0, 10.0, 5.0].map(Length::from_mm);
    run(|cx| scx_make::block(&identity(), size, cx).unwrap().body)
}

fn text_of(parts: &[Part<'_>], root: usize) -> String {
    let w = run(|cx| write(parts, root, &WriteOptions::default(), cx)).unwrap();
    w.into_parts().0.text
}

fn exchange(text: &str) -> Exchange {
    parse(text).unwrap().exchange
}

/// The parts the file defines as the reader gives them, in definition order:
/// (name, part number, revision).
fn read_ids(ex: &Exchange) -> Vec<(String, String, String)> {
    let imp = run(|cx| import(ex, &ReadOptions::default(), cx)).unwrap();
    assert!(imp.unbuilt.is_empty(), "{:?}", imp.unbuilt);
    imp.read
        .products
        .parts
        .iter()
        .map(|p| (p.name.clone(), p.part_number.clone(), p.revision.clone()))
        .collect()
}

/// The values of every `part_number` property in the file, each with the `PRODUCT.name` of the
/// definition it is on.
fn part_number_properties(ex: &Exchange) -> Vec<(String, String)> {
    let text = |p: Option<&Param>| p.and_then(Param::as_str).unwrap_or_default().to_owned();
    let refd = |p: Option<&Param>| p.and_then(Param::as_ref_id).unwrap();
    let mut out = Vec::new();
    for (_, pdr) in ex
        .instances()
        .filter(|(_, e)| e.name() == "PROPERTY_DEFINITION_REPRESENTATION")
    {
        let property = ex.get(refd(pdr.params().first())).unwrap();
        if property.name() != "PROPERTY_DEFINITION"
            || text(property.params().first()) != "part_number"
        {
            continue;
        }
        // PRODUCT_DEFINITION → PRODUCT_DEFINITION_FORMATION → PRODUCT.
        let pd = ex.get(refd(property.params().get(2))).unwrap();
        assert_eq!(pd.name(), "PRODUCT_DEFINITION");
        let pdf = ex.get(refd(pd.params().get(2))).unwrap();
        let product = ex.get(refd(pdf.params().get(2))).unwrap();
        let rep = ex.get(refd(pdr.params().get(1))).unwrap();
        let items = rep.params().get(1).and_then(Param::as_list).unwrap();
        assert_eq!(items.len(), 1);
        let item = ex.get(items[0].as_ref_id().unwrap()).unwrap();
        assert_eq!(item.name(), "DESCRIPTIVE_REPRESENTATION_ITEM");
        out.push((text(product.params().get(1)), text(item.params().get(1))));
    }
    out
}

fn one_part<'a>(name: &'a str, part_number: &'a str, revision: &'a str, b: &'a Brep) -> Part<'a> {
    Part {
        name,
        part_number,
        revision,
        bodies: vec![Body::new(name, b)],
        children: vec![],
        ..Part::default()
    }
}

/// `step_single_part_metadata_roundtrip`: part number `PN-P-001` and revision `B` on part `P`
/// are `PRODUCT('PN-P-001','P',..)` and `PRODUCT_DEFINITION_FORMATION('B',..)`, and read back.
#[test]
fn single_part_number_and_revision_round_trip() {
    let b = block();
    let text = text_of(&[one_part("P", "PN-P-001", "B", &b)], 0);
    assert!(text.contains("PRODUCT('PN-P-001','P',''"), "{text}");
    assert!(
        text.contains("PRODUCT_DEFINITION_FORMATION('B','',"),
        "{text}"
    );
    let ex = exchange(&text);
    assert_eq!(read_ids(&ex), [("P".into(), "PN-P-001".into(), "B".into())]);
    assert_eq!(
        part_number_properties(&ex),
        [("P".to_owned(), "PN-P-001".to_owned())]
    );
}

/// `step_metadata_identifiers_survive_generated_names_and_whitespace`: the ids are text, written
/// and read back character for character, tabs and line breaks included (encoded `\X\hh`), for
/// a single part and for the child of an assembly whose root has none; none gives empty ids and
/// no property. (`UNKNOWN` and `ANY` are written as given; SolidCraft's reader treats them as
/// placeholders.)
#[test]
fn identifiers_are_written_as_given() {
    let b = block();
    for (part_number, revision) in [
        ("BODY-1", "B"),
        ("Solid-42", "2"),
        ("AB\t12", "B\n2\r3"),
        ("", ""),
        ("UNKNOWN", "ANY"),
    ] {
        let text = text_of(&[one_part("Body 1", part_number, revision, &b)], 0);
        let ex = exchange(&text);
        assert_eq!(
            read_ids(&ex),
            [("Body 1".into(), part_number.into(), revision.into())],
            "{text}"
        );
        let property: Vec<(String, String)> = if part_number.is_empty() {
            vec![]
        } else {
            vec![("Body 1".into(), part_number.into())]
        };
        assert_eq!(part_number_properties(&ex), property);

        let parts = [
            Part {
                name: "Body 1",
                part_number: "",
                revision: "",
                bodies: vec![],
                children: vec![Child {
                    name: "child",
                    ..Child::new(1, identity())
                }],
                ..Part::default()
            },
            one_part("Body 1", part_number, revision, &b),
        ];
        let text = text_of(&parts, 0);
        let ex = exchange(&text);
        let imp = run(|cx| import(&ex, &ReadOptions::default(), cx)).unwrap();
        let tree = &imp.read.products;
        let root = tree.instances.iter().find(|i| i.parent.is_none()).unwrap();
        let child = tree.instances.iter().find(|i| i.parent.is_some()).unwrap();
        let (root, child) = (&tree.parts[root.part], &tree.parts[child.part]);
        assert_eq!(
            (root.part_number.as_str(), root.revision.as_str()),
            ("", "")
        );
        assert_eq!(
            (child.part_number.as_str(), child.revision.as_str()),
            (part_number, revision),
            "{text}"
        );
        assert_eq!(part_number_properties(&ex), property);
    }
}

/// `step_metadata_generated_filename_is_not_a_part_number`: whatever the part number, even one
/// equal to the product's name, `PRODUCT.id` is it and nothing else (none: empty, never the
/// name), and a given one has its property; the name stays in `PRODUCT.name`.
#[test]
fn name_is_never_the_part_number() {
    let b = block();
    for name in ["Part", "Body-1", "Bracket"] {
        for part_number in ["", "Part", "Bracket", "Body-1"] {
            let text = text_of(&[one_part(name, part_number, "", &b)], 0);
            assert!(
                text.contains(&format!("PRODUCT('{part_number}','{name}',''")),
                "{name} {part_number}: {text}"
            );
            let ex = exchange(&text);
            assert_eq!(
                read_ids(&ex),
                [(name.into(), part_number.into(), String::new())]
            );
            assert_eq!(
                part_number_properties(&ex).len(),
                usize::from(!part_number.is_empty())
            );
        }
    }
    // A blank name is written `Part`, and still no part number.
    let text = text_of(&[one_part("", "", "", &b)], 0);
    assert!(text.contains("PRODUCT('','Part',''"), "{text}");
}

fn pair() -> Part<'static> {
    let second = Frame::new(Point3::new(20.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    Part {
        name: "Pair",
        children: vec![Child::new(1, identity()), Child::new(2, second)],
        ..Part::default()
    }
}

/// Two separate 10 mm cubes. Change both the numbers and the order on disk. Only the
/// imported parts and bodies survive this function, neither the exchange nor its text.
fn read_cubes() -> scx_step::Import {
    let cube = || {
        run(|cx| {
            scx_make::block(&identity(), [Length::from_mm(10.0); 3], cx)
                .unwrap()
                .body
        })
    };
    let (a, b) = (cube(), cube());
    let parts = [
        pair(),
        Part {
            definition_id: Some("V"),
            ..one_part("Left", "A", "1", &a)
        },
        Part {
            definition_id: Some("V"),
            description: "blank",
            formation_description: Some("lot 7"),
            definition_description: Some("as machined"),
            ..one_part("Right", "B", "1", &b)
        },
    ];
    let text = text_of(&parts, 0);
    let (header, data) = text.split_once("DATA;\n").unwrap();
    let (records, footer) = data.split_once("ENDSEC;").unwrap();
    let mut reversed = format!("{header}DATA;\n");
    // Renumber references too, leaving quoted text such as 'Context #1' alone.
    for line in records.lines().rev() {
        for (i, span) in line.split_inclusive('\'').enumerate() {
            if i % 2 == 1 {
                reversed.push_str(span);
                continue;
            }
            let mut fields = span.split('#');
            reversed.push_str(fields.next().unwrap());
            for field in fields {
                let end = field.find(|c: char| !c.is_ascii_digit()).unwrap();
                let id: u64 = field[..end].parse().unwrap();
                write!(reversed, "#{}{}", 10_000 - id, &field[end..]).unwrap();
            }
        }
        reversed.push('\n');
    }
    reversed.push_str("ENDSEC;");
    reversed.push_str(footer);
    let ex = exchange(&reversed);
    run(|cx| import(&ex, &ReadOptions::default(), cx)).unwrap()
}

#[test]
fn a_rename_then_a_definition_edit_keep_the_three_descriptions_on_their_owners() {
    let cubes = read_cubes();
    let tree = &cubes.read.products;
    assert_eq!(cubes.built.len(), 2);
    let cube = |number: &str| {
        let placed = tree
            .placed
            .iter()
            .find(|p| tree.parts[tree.instances[p.instance].part].part_number == number)
            .unwrap();
        let body = cubes
            .built
            .iter()
            .find(|b| b.entity == placed.body)
            .unwrap();
        let part = &tree.parts[tree.instances[placed.instance].part];
        Part {
            bodies: vec![Body::new(&body.name, &body.body)],
            ..Part::from(part)
        }
    };
    let mut parts = [pair(), cube("A"), cube("B")];
    parts[2].name = "Renamed";
    for expected in ["V", "V2"] {
        if expected == "V2" {
            parts[2].definition_id = Some("V2");
        }
        let ex = exchange(&text_of(&parts, 0));
        let again = read(&ex, &ReadOptions::default()).unwrap();
        assert_eq!(again.products.parts.len(), 3);
        for (number, name, id, descriptions) in [
            ("A", "Left", "V", ["", "", ""]),
            ("B", "Renamed", expected, ["blank", "lot 7", "as machined"]),
        ] {
            let p = again
                .products
                .parts
                .iter()
                .find(|p| p.part_number == number)
                .unwrap();
            assert_eq!(
                (p.name.as_str(), p.revision.as_str(), p.id.as_str()),
                (name, "1", id)
            );
            let definition = ex.get(p.definition).unwrap();
            let formation = ex.get(definition.params()[2].as_ref_id().unwrap()).unwrap();
            let product = ex.get(formation.params()[2].as_ref_id().unwrap()).unwrap();
            assert_eq!(definition.name(), "PRODUCT_DEFINITION");
            assert_eq!(formation.name(), "PRODUCT_DEFINITION_FORMATION");
            assert_eq!(product.name(), "PRODUCT");
            assert_eq!(
                [product, formation, definition].map(|r| r.params()[0].as_str().unwrap()),
                [number, "1", id]
            );
            assert_eq!(
                [
                    &product.params()[2],
                    &formation.params()[1],
                    &definition.params()[1]
                ]
                .map(|s| s.as_str().unwrap()),
                descriptions
            );
        }
    }
}

#[test]
fn a_new_part_keeps_the_old_bytes_and_an_empty_definition_stays_empty() {
    let b = block();
    let fresh = one_part("Block", "A", "1", &b);
    assert_eq!(
        (
            fresh.definition_id,
            fresh.formation_description,
            fresh.definition_description
        ),
        (None, None, None)
    );
    let old = text_of(
        &[Part {
            definition_id: Some("design"),
            formation_description: Some(""),
            definition_description: Some(""),
            ..fresh.clone()
        }],
        0,
    );
    assert_eq!(text_of(std::slice::from_ref(&fresh), 0), old);
    assert!(old.contains("PRODUCT_DEFINITION('design','',"));
    let empty = text_of(
        &[Part {
            definition_id: Some(""),
            ..fresh
        }],
        0,
    );
    assert_eq!(
        empty,
        old.replace("PRODUCT_DEFINITION('design',", "PRODUCT_DEFINITION('',")
    );
    let imported = read(&exchange(&empty), &ReadOptions::default()).unwrap();
    let copied = Part::from(&imported.products.parts[0]);
    assert_eq!(copied.definition_id, Some(""));
    assert_eq!(copied.formation_description, Some(""));
    assert_eq!(copied.definition_description, Some(""));
}

#[test]
fn supplied_text_is_neither_trimmed_nor_interpreted_as_a_default() {
    let b = block();
    let part = Part {
        definition_id: Some(" "),
        formation_description: Some(" lot #7 "),
        definition_description: Some("Shop's\tcopy"),
        ..one_part("Block", "A", "1", &b)
    };
    let ex = exchange(&text_of(&[part], 0));
    let imported = read(&ex, &ReadOptions::default()).unwrap();
    let p = &imported.products.parts[0];
    assert_eq!(p.id, " ");
    assert_eq!(p.formation_description, " lot #7 ");
    assert_eq!(p.description, "Shop's\tcopy");
}

/// Two parts with one number and one revision each keep a product of their own, so the file keeps
/// the rule on formations (UR1). They are written as before, also strictly, and listed.
#[test]
fn two_parts_with_one_number_and_revision_are_written_and_listed() {
    let b = block();
    let mut parts = [
        pair(),
        one_part("Left", "A", "1", &b),
        one_part("Right", "A", "1", &b),
    ];
    let listed = [(2, Omitted::SameRevision { first: 1 })];
    let names = FileNames::of_parts("pair.step", &parts);
    for opts in [
        WriteOptions::default(),
        WriteOptions::default().refusing_unwritable(),
    ] {
        run(|cx| {
            assert_eq!(plan(&parts, 0, &opts, cx).unwrap().omitted, listed);
            let written = write(&parts, 0, &opts, cx).unwrap();
            assert_eq!(written.omitted, listed);
            let ex = exchange(&written.into_parts().0.text);
            let of = |id: u64, at: usize| ex.get(id).unwrap().params()[at].as_ref_id().unwrap();
            let formations: Vec<u64> = ex
                .instances()
                .filter(|(_, e)| e.name() == "PRODUCT_DEFINITION_FORMATION")
                .map(|(id, _)| id)
                .collect();
            let products: BTreeSet<u64> = formations.iter().map(|&f| of(f, 2)).collect();
            assert_eq!((formations.len(), products.len()), (3, 3));
            // In several files the structure has all the parts, and lists it once.
            let planned = plan_files(&parts, 0, &names, &opts, cx).unwrap();
            assert_eq!(planned.structure.omitted, listed);
            assert!(planned.parts.iter().all(|p| p.plan.omitted.is_empty()));
            let files = write_files(&parts, 0, &names, &opts, cx).unwrap();
            assert_eq!(files.structure.omitted, listed);
        });
    }
    let omitted = |parts: &[Part<'_>]| {
        run(|cx| plan(parts, 0, &WriteOptions::default(), cx))
            .unwrap()
            .omitted
    };
    // Two placements of part 1, the other part outside the tree.
    parts[0].children[1].part = 1;
    assert_eq!(omitted(&parts), []);
    // Another revision, and no number at all.
    parts[0].children[1].part = 2;
    parts[2].revision = "2";
    assert_eq!(omitted(&parts), []);
    parts[1].part_number = "";
    parts[2] = parts[1].clone();
    assert_eq!(omitted(&parts), []);
}

/// One formation with two definitions is good STEP. Read, each definition is a part with the same
/// number and revision, and the file has to write again.
#[test]
fn two_definitions_of_one_formation_write_again() {
    let b = block();
    let parts = [
        pair(),
        Part {
            definition_id: Some("V"),
            ..one_part("Plate", "A", "1", &b)
        },
        Part {
            definition_id: Some("V2"),
            ..one_part("Plate", "A", "1", &b)
        },
    ];
    // The second definition is put on the first one's formation.
    let mut formation: Option<String> = None;
    let mut text = String::new();
    for line in text_of(&parts, 0).lines() {
        if let Some((head, rest)) = line.split_once("PRODUCT_DEFINITION('V") {
            let mut fields: Vec<&str> = rest.split(',').collect();
            let own = fields[2].to_owned();
            fields[2] = formation.get_or_insert(own);
            writeln!(text, "{head}PRODUCT_DEFINITION('V{}", fields.join(",")).unwrap();
        } else {
            text.push_str(line);
            text.push('\n');
        }
    }
    let read_parts = |text: &str| {
        let parts = read(&exchange(text), &ReadOptions::default()).unwrap();
        parts.products.parts
    };
    let ids = |parts: &[scx_step::Part]| -> BTreeSet<[String; 3]> {
        let of = |p: &scx_step::Part| [&p.part_number, &p.revision, &p.id].map(Clone::clone);
        parts
            .iter()
            .map(of)
            .filter(|[number, ..]| !number.is_empty())
            .collect()
    };
    let expected: BTreeSet<_> = [["A", "1", "V"], ["A", "1", "V2"]]
        .map(|p| p.map(str::to_owned))
        .into();
    let read = read_parts(&text);
    assert_eq!(ids(&read), expected);
    let plates = read.iter().filter(|p| p.part_number == "A").map(|p| Part {
        bodies: vec![Body::new("Plate", &b)],
        ..Part::from(p)
    });
    let edited: Vec<Part<'_>> = std::iter::once(pair()).chain(plates).collect();
    assert_eq!(ids(&read_parts(&text_of(&edited, 0))), expected);
}

/// In several files the structure and the part's own file say the same of a part.
#[test]
fn the_structure_and_the_parts_file_both_keep_the_definition() {
    let b = block();
    let parts = [
        pair(),
        Part {
            definition_id: Some("V"),
            formation_description: Some("lot 7"),
            definition_description: Some("as machined"),
            ..one_part("Left", "A", "1", &b)
        },
        one_part("Right", "B", "1", &b),
    ];
    let names = FileNames::of_parts("pair.step", &parts);
    let files = run(|cx| write_files(&parts, 0, &names, &WriteOptions::default(), cx)).unwrap();
    let own = files.parts.into_iter().next().unwrap().written;
    for written in [files.structure, own] {
        let ex = exchange(&written.into_parts().0.text);
        let read = read(&ex, &ReadOptions::default()).unwrap();
        let mut parts = read.products.parts.iter();
        let part = parts.find(|p| p.part_number == "A").unwrap();
        assert_eq!(
            [&part.id, &part.formation_description, &part.description],
            ["V", "lot 7", "as machined"]
        );
    }
}
