// Written for solidcorex. Apache-2.0.
//! PMI with a dimensioning standard, without one and with one that has no text (#2344): written,
//! read and written again, and in parts used many times.

use super::*;
use scx_step::write::{FileNames, Omitted, Plan, plan, plan_files, write_files};

fn asme_2018() -> Standard {
    Standard::Other {
        product: "ASME Y14.5".into(),
        edition: Some("ASME Y14.5-2018".into()),
    }
}

fn flat(b: &Brep, standard: Option<Standard>) -> Pmi<On> {
    let tolerance = |kind, value, axis, at| {
        let face = on(0, Item::Face(plane(b, axis, at)));
        Tolerance::new(kind, value, vec![face])
    };
    Pmi {
        standard,
        tolerances: vec![
            // 0.002 in, as a file in inches gives it.
            tolerance(ToleranceKind::Flatness, 0.0508, 2, 2.0),
            tolerance(ToleranceKind::Flatness, 0.06, 0, 20.0),
        ],
        ..Pmi::default()
    }
}

/// Written, read, written again: the tolerances stay on their faces, the standard is the one the
/// file could state, and each record of the second file is the first's. Only the lengths of the
/// lines' vectors differ: the block's edges have their own, those of a body read are 1. The third
/// file is the second to the byte.
#[test]
fn a_file_read_and_written_again_says_the_same() {
    let b = block([0.0; 3], [20.0, 10.0, 2.0]);
    let bodies = std::slice::from_ref(&b);
    let other = asme_2018();
    for standard in Standard::ALL
        .into_iter()
        .map(Some)
        .chain([Some(other), None])
    {
        let stated = standard.clone().filter(|s| Standard::ALL.contains(s));
        let missing: &[usize] = if stated.is_some() { &[] } else { &[0] };
        let given = flat(&b, standard);
        let first = export_by(bodies, given.clone(), WriteOptions::default()).unwrap();
        assert_eq!(first.pmi_without_standard, missing);
        let text = first.clone().into_parts().0.text;
        let (ex, imp) = read_back(&text);
        let read = read_pmi(&ex);
        assert_eq!((&read.skipped, &read.partial), (&vec![], &vec![]));
        let want = Pmi {
            standard: stated,
            ..given
        };
        assert_eq!(read.parts[0].pmi, on_file(&first, &want));

        // What could not be stated was said by the first write; nothing is lost by the next.
        let next = |ex: &Exchange, imp: &Import| {
            let (back, left) = first_on_bodies(&read_pmi(ex), &imp.built);
            assert!(left.is_empty());
            assert_eq!(back.standard, want.standard);
            let body = std::slice::from_ref(&imp.built[0].body);
            let w = export_by(body, back, WriteOptions::default()).unwrap();
            assert_eq!(
                (&w.pmi_without_standard[..], &w.omitted),
                (missing, &vec![])
            );
            w.into_parts().0.text
        };
        let second = next(&ex, &imp);
        assert_eq!(but_vector_lengths(&second), but_vector_lengths(&text));
        let (ex, imp) = read_back(&second);
        assert_eq!(next(&ex, &imp), second);
    }
}

/// The lines of `text`, a `VECTOR`'s without its length.
fn but_vector_lengths(text: &str) -> Vec<&str> {
    let cut = |l| match str::rsplit_once(l, ',') {
        Some((head, _)) if head.contains("=VECTOR(") => head,
        _ => l,
    };
    text.lines().map(cut).collect()
}

/// A part with two documents that may both govern it, read, its flatness edited and written: the
/// file states neither of them, the part is listed, and nothing else is lost. ASME beside ISO, and
/// beside documents the reader does not know or that are named with others; on one dimensioning
/// context and on two, the lines in either order.
#[test]
fn a_conflict_is_not_written_as_a_standard() {
    let b = block([0.0; 3], [20.0, 10.0, 2.0]);
    let pmi = flat(&b, Some(Standard::Asme2009));
    let file = export(std::slice::from_ref(&b), pmi)
        .unwrap()
        .into_parts()
        .0;
    let association = named(&file.exchange, "PRODUCT_DEFINITION_CONTEXT_ASSOCIATION")[0].1;
    let [part, gdt] = [0, 1].map(|k| rid(&association.params()[k]));
    let application = rid(&file.exchange.get(gdt).unwrap().params()[1]);
    let role = named(&file.exchange, "OBJECT_ROLE")[0].0;
    let (data, end) = file.text.rsplit_once("ENDSEC;").unwrap();
    let padded = " ".repeat(201) + "ISO 1101";
    for (product, edition) in [
        ("ISO 1101", ""),
        (&*padded, ""),
        ("ISO 1101 and ISO 16792", ""),
        ("ISO  1101", ""),
        ("JIS B 0021", "JIS B 0021:1998"),
    ] {
        for context in [gdt, 9010] {
            let own = format!(
                "#9010=PRODUCT_DEFINITION_CONTEXT('',#{application},'');
#9011=PRODUCT_DEFINITION_CONTEXT_ASSOCIATION(#{part},#9010,$);\n"
            );
            let own = if context == gdt { "" } else { &own };
            let text = format!(
                "{data}
#9001=PRODUCT('{product}','',$,());
#9002=PRODUCT_DEFINITION_FORMATION('{edition}',$,#9001);
#9003=DOCUMENT('{product}','',$,$);
#9004=DOCUMENT_PRODUCT_EQUIVALENCE('equivalence',$,#9003,#9002);
#9005=APPLIED_DOCUMENT_REFERENCE(#9003,'',(#{context}));
#9006=ROLE_ASSOCIATION(#{role},#9005);
{own}ENDSEC;{end}"
            );
            let unknown = Standard::Other {
                product: product.into(),
                edition: (!edition.is_empty()).then(|| edition.into()),
            };
            let of = if product.trim() == "ISO 1101" {
                Standard::Iso1101
            } else {
                unknown
            };
            let want = [(Standard::Asme2009, gdt), (of, context)];
            for text in [standard_numbers::reversed(&text), text] {
                edited_without_a_standard(&text, &want);
            }
        }
    }
}

/// A dimensioning context names an edition too long to keep, and ASME is only on a weaker one: the
/// part has no standard, and once edited and written the file states none.
#[test]
fn a_standard_too_long_to_keep_is_not_replaced_by_a_weaker_one() {
    let dimensioning = "geometrical dimensioning and tolerancing representation";
    let b = block([0.0; 3], [20.0, 10.0, 2.0]);
    let pmi = flat(&b, Some(Standard::Asme2009));
    let file = export(std::slice::from_ref(&b), pmi)
        .unwrap()
        .into_parts()
        .0;
    let association = named(&file.exchange, "PRODUCT_DEFINITION_CONTEXT_ASSOCIATION")[0].1;
    let [part, weaker] = [0, 1].map(|k| rid(&association.params()[k]));
    let (data, end) = file.text.rsplit_once("ENDSEC;").unwrap();
    assert_eq!(data.matches(dimensioning).count(), 1);
    let data = data.replace(dimensioning, "mechanical design");
    let long = "N".repeat(201);
    let text = format!(
        "{data}
#9001=PRODUCT('ISO 1101','',$,());
#9002=PRODUCT_DEFINITION_FORMATION('{long}',$,#9001);
#9003=DOCUMENT('','',$,$);
#9004=DOCUMENT_PRODUCT_EQUIVALENCE('equivalence',$,#9003,#9002);
#9005=APPLIED_DOCUMENT_REFERENCE(#9003,'',(#9010));
#9010=PRODUCT_DEFINITION_CONTEXT('',#9012,'');
#9011=PRODUCT_DEFINITION_CONTEXT_ASSOCIATION(#{part},#9010,$);
#9012=APPLICATION_CONTEXT('{dimensioning}');
ENDSEC;{end}"
    );
    for text in [standard_numbers::reversed(&text), text] {
        let ex = parse(&text).unwrap().exchange;
        let read = read_pmi(&ex);
        let [long, asme] = &read.skipped[..] else {
            panic!("{:?}", read.skipped)
        };
        assert_eq!(
            (long.entity, &long.why),
            (9003, &Skip::StandardTooLong { context: 9010 })
        );
        assert_eq!(asme.why, Skip::Standard { context: weaker });
        edited_and_written(&ex, &read);
    }
}

/// Reads `text`, whose one part has the standards `two` in conflict, each on its context, edits
/// a flatness and writes it.
fn edited_without_a_standard(text: &str, two: &[(Standard, u64); 2]) {
    let ex = parse(text).unwrap().exchange;
    let read = read_pmi(&ex);
    let [Skipped { entity, why, .. }] = &read.skipped[..] else {
        panic!("{:?}", read.skipped)
    };
    assert_eq!(*entity, read.parts[0].shape);
    let Skip::StandardConflict(found) = why else {
        panic!("{why:?}")
    };
    let found = found.each_ref().map(|s| (s.standard.as_ref(), s.context));
    assert_eq!(found, two.each_ref().map(|(s, c)| (Some(s), *c)));
    edited_and_written(&ex, &read);
}

/// The one part of `read`, of `ex`, has no standard: a flatness of it edited and written, the file
/// states none, the part is listed, and nothing else is lost.
fn edited_and_written(ex: &Exchange, read: &Read) {
    let imp = run(|cx| import(ex, &ReadOptions::default(), cx)).unwrap();
    let (mut back, left) = first_on_bodies(read, &imp.built);
    assert!(left.is_empty());
    assert_eq!((back.standard.clone(), back.tolerances.len()), (None, 2));
    back.tolerances[0].value_mm = 0.07;
    let body = std::slice::from_ref(&imp.built[0].body);
    let w = export(body, back.clone()).unwrap();
    assert_eq!(
        (&w.pmi_without_standard[..], &w.omitted),
        (&[0][..], &vec![])
    );
    let want = on_file(&w, &back);
    let ex = parse(&w.into_parts().0.text).unwrap().exchange;
    for name in [
        "APPLIED_DOCUMENT_REFERENCE",
        "ROLE_ASSOCIATION",
        "PRODUCT_DEFINITION_CONTEXT_ASSOCIATION",
    ] {
        assert!(named(&ex, name).is_empty(), "{name}");
    }
    let again = read_pmi(&ex);
    assert_eq!(again.skipped, vec![]);
    assert_eq!(again.parts[0].pmi, want);
}

/// Parts with a standard, with none, with one that has no text and without records, each used
/// several times: a part is said once, by its own index, in the plan and in the file, and in the
/// one file of its own when the parts are split.
#[test]
fn a_part_used_many_times_is_said_once() {
    let b = block([0.0; 3], [20.0, 10.0, 2.0]);
    let other = asme_2018();
    let part = |name, pmi| Part {
        name,
        bodies: vec![Body::new("Block", &b)],
        pmi,
        ..Part::default()
    };
    let parts = [
        Part {
            name: "Root",
            children: (0..12)
                .map(|k| Child::new(1 + k % 4, at([0.0, 0.0, 5.0 * k as f64])))
                .collect(),
            ..Part::default()
        },
        part("Stated", flat(&b, Some(Standard::Iso1101))),
        part("None", flat(&b, None)),
        part("Unsupported", flat(&b, Some(other.clone()))),
        part("Plain", Pmi::default()),
    ];
    let opts = WriteOptions::default().without_validation();
    let written = run(|cx| write(&parts, 0, &opts, cx)).unwrap();
    assert_eq!(written.pmi_without_standard, [2, 3]);
    assert_eq!(written.omitted, [(3, Omitted::Standard(other.clone()))]);
    let planned = run(|cx| plan(&parts, 0, &opts, cx)).unwrap();
    assert_eq!(said(&planned), (vec![2, 3], written.omitted.clone()));
    let ex = parse(&written.into_parts().0.text).unwrap().exchange;
    assert_eq!(named(&ex, "FLATNESS_TOLERANCE").len(), 6);
    assert_eq!(named(&ex, "APPLIED_DOCUMENT_REFERENCE").len(), 1);

    let names = FileNames::of_parts("root.stp", &parts);
    let files = run(|cx| write_files(&parts, 0, &names, &opts, cx)).unwrap();
    let plans = run(|cx| plan_files(&parts, 0, &names, &opts, cx)).unwrap();
    assert_eq!(files.structure.pmi_without_standard, []);
    assert_eq!(said(&plans.structure), (vec![], vec![]));
    let own: Vec<_> = files
        .parts
        .iter()
        .map(|f| (f.part, f.written.pmi_without_standard.clone()))
        .collect();
    let of_plans: Vec<_> = plans
        .parts
        .iter()
        .map(|p| (p.part, p.plan.pmi_without_standard.clone()))
        .collect();
    assert_eq!(own, of_plans);
    assert_eq!(own, [(1, vec![]), (2, vec![0]), (3, vec![0]), (4, vec![])]);
}

fn said(plan: &Plan) -> (Vec<usize>, Vec<(usize, Omitted)>) {
    (plan.pmi_without_standard.clone(), plan.omitted.clone())
}
