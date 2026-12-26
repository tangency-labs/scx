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
use scx_step::write::{Body, Child, Part, WriteOptions, write};
use scx_step::{ReadOptions, import};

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
