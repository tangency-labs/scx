// Written for solidcorex. Apache-2.0.
//! Which document governs the dimensions of a part (issue 2344).

use super::*;
use scx_step::write::Omitted;

const PRESENTATION: &str = "model based 3D annotation presentation";
const DIMENSIONS: &str = "geometrical dimensioning and tolerancing representation";

fn asme_2018() -> Standard {
    Standard::Other {
        product: "ASME Y14.5".into(),
        edition: Some("ASME Y14.5-2018".into()),
    }
}

fn passed(read: &Read) -> Vec<(u64, u64)> {
    read.skipped
        .iter()
        .map(|s| match s.why {
            Skip::Standard { context } => (s.entity, context),
            _ => panic!("unexpected loss {s:?}"),
        })
        .collect()
}

/// The block of #2344. Keep its actual face and unit, and put the other document on
/// a second context of the same product definition. Both references are mandatory.
#[test]
fn the_dimensioning_context_wins_in_both_numberings() {
    let b = block([0.0; 3], [20.0, 10.0, 2.0]);
    let face = on(0, Item::Face(plane(&b, 2, 2.0)));
    for (given, want, other) in [
        (Standard::Iso1101, Standard::Iso1101, PRESENTATION),
        (Standard::Asme2009, asme_2018(), PRESENTATION),
        (Standard::Asme2009, asme_2018(), "mechanical design"),
    ] {
        let pmi = Pmi {
            standard: Some(given),
            tolerances: vec![Tolerance::new(
                ToleranceKind::Flatness,
                0.05,
                vec![face.clone()],
            )],
            ..Pmi::default()
        };
        let file = export(std::slice::from_ref(&b), pmi)
            .unwrap()
            .into_parts()
            .0;
        let ex = &file.exchange;
        let (id, link) = named(ex, "PRODUCT_DEFINITION_CONTEXT_ASSOCIATION")[0];
        let [pd, gdt, role] = std::array::from_fn(|i| rid(&link.params()[i]));
        let (product, extra) = if want == Standard::Iso1101 {
            let pctx = named(ex, "PRODUCT_CONTEXT")[0].0;
            (
                10004,
                format!(
                    "#10004=PRODUCT('ASME Y14.5','',$,(#{pctx}));
#10011=PRODUCT_RELATED_PRODUCT_CATEGORY('document',$,(#10004));"
                ),
            )
        } else {
            // The two editions are formations of the same product.
            let eq = named(ex, "DOCUMENT_PRODUCT_EQUIVALENCE")[0].1;
            let formation = get(ex, rid(&eq.params()[3]));
            (rid(&formation.params()[2]), String::new())
        };
        let mandatory = named(ex, "OBJECT_ROLE")[0].0;
        let association =
            |n, c| format!("#{n}=PRODUCT_DEFINITION_CONTEXT_ASSOCIATION(#{pd},#{c},#{role});");
        let text = file.text.replace(&association(id, gdt), "");
        assert_ne!(text, file.text);
        // Only change the edition of the semantic document. Its product stays ASME Y14.5.
        let text = text.replace("ASME Y14.5-2009", "ASME Y14.5-2018");
        let (data, end) = text.rsplit_once("ENDSEC;").unwrap();
        let data = format!(
            "{data}
#10002=APPLICATION_CONTEXT('{other}');
#10003=PRODUCT_DEFINITION_CONTEXT('',#10002,'design');
{extra}
#10005=PRODUCT_DEFINITION_FORMATION('ASME Y14.5-2009',$,#{product});
#10006=DOCUMENT_TYPE('configuration controlled document version');
#10007=DOCUMENT('ASME Y14.5-2009','',$,#10006);
#10008=DOCUMENT_PRODUCT_EQUIVALENCE('equivalence',$,#10007,#10005);
#10009=APPLIED_DOCUMENT_REFERENCE(#10007,'',(#10003));
#10010=ROLE_ASSOCIATION(#{mandatory},#10009);"
        );
        for (a, b) in [(10000, 10001), (10001, 10000)] {
            let first = association(a, gdt);
            let second = association(b, 10003);
            for links in [format!("{first}{second}"), format!("{second}{first}")] {
                let text = format!("{data}\n{links}\nENDSEC;{end}");
                let ex = parse(&text).unwrap().exchange;
                let read = read_pmi(&ex);
                assert_eq!(read.parts.len(), 1);
                assert_eq!(read.parts[0].pmi.standard.as_ref(), Some(&want));
                assert_eq!(passed(&read), [(10007, 10003)]);
                check_edit(&ex, &read, &want);
            }
        }
    }
}

/// Change only the flatness. Follow the emitted reference independently of the PMI
/// reader: the unrelated 2009 edition must never become the part's standard.
fn check_edit(ex: &Exchange, read: &Read, want: &Standard) {
    let imp = run(|cx| import(ex, &ReadOptions::default(), cx)).unwrap();
    assert!(imp.read.report.warnings.iter().any(|w| matches!(
        w, ImportWarning::Unused { what, count: 1, first: 10007 } if what == "documents"
    )));
    let (mut back, left) = first_on_bodies(read, &imp.built);
    assert!(left.is_empty());
    assert_eq!(back.tolerances[0].value_mm, 0.05);
    back.tolerances[0].value_mm = 0.06;
    let body = std::slice::from_ref(&imp.built[0].body);
    let out = export_by(body, back, WriteOptions::default()).unwrap();
    let omitted = if *want == Standard::Iso1101 {
        vec![]
    } else {
        vec![(0, Omitted::Standard(want.clone()))]
    };
    assert_eq!(out.omitted, omitted);
    let ex = out.into_parts().0.exchange;
    assert_eq!(read_pmi(&ex).parts[0].pmi.tolerances[0].value_mm, 0.06);
    let applied = named(&ex, "APPLIED_DOCUMENT_REFERENCE");
    if *want != Standard::Iso1101 {
        assert!(applied.is_empty());
        return;
    }
    assert_eq!(applied.len(), 1);
    let (id, reference) = applied[0];
    let items = reference.params()[2].as_list().unwrap();
    assert_eq!(items.len(), 1);
    let context = get(&ex, rid(&items[0]));
    let app = get(&ex, rid(&context.params()[1]));
    assert_eq!(app.params()[0].as_str(), Some(DIMENSIONS));
    let roles = named(&ex, "ROLE_ASSOCIATION");
    assert_eq!(roles.len(), 1);
    let role = roles[0].1.params();
    assert_eq!(rid(&role[1]), id);
    assert_eq!(
        get(&ex, rid(&role[0])).params()[0].as_str(),
        Some("mandatory")
    );
    let eq = named(&ex, "DOCUMENT_PRODUCT_EQUIVALENCE");
    assert_eq!(eq.len(), 1);
    assert_eq!(rid(&eq[0].1.params()[2]), rid(&reference.params()[0]));
    let product = get(&ex, rid(&eq[0].1.params()[3]));
    assert_eq!(product.params()[0].as_str(), Some("ISO 1101"));
}

fn with_documents(more: &str) -> Read {
    dimensions::inch_file(
        "PRODUCT_DEFINITION_SHAPE('','',$)",
        "PRODUCT_DEFINITION_SHAPE('','',#80)",
        more,
    )
}

#[test]
fn only_a_named_standard_outside_presentation_can_stand_in() {
    let one = dimensions::documents(&[("ASME Y14.5", "ASME Y14.5-2009")]);
    let fallback = one.replace(DIMENSIONS, "mechanical design");
    let legacy = with_documents(&fallback);
    assert_eq!(legacy.parts[0].pmi.standard, Some(Standard::Asme2009));
    assert!(legacy.skipped.is_empty());
    // The presence of a dimensioning context alone is no statement of a standard.
    let empty = with_documents(&format!(
        "{fallback}
#90=APPLICATION_CONTEXT('{DIMENSIONS}');
#91=PRODUCT_DEFINITION_CONTEXT('',#90,'design');
#92=PRODUCT_DEFINITION_CONTEXT_ASSOCIATION(#80,#91,$);"
    ));
    assert_eq!(empty, legacy);
    let drawn = with_documents(&one.replace(DIMENSIONS, PRESENTATION));
    assert_eq!(drawn.parts[0].pmi.standard, None);
    assert_eq!(passed(&drawn), [(102, 82)]);
}

#[test]
fn each_document_passed_over_is_named_with_its_context() {
    let docs = dimensions::documents(&[
        ("ASME Y14.5", "ASME Y14.5-2018"),
        ("ASME Y14.5", "ASME Y14.5-2009"),
        ("ASME Y14.5", "ASME Y14.5M-1994"),
    ]);
    // On #82 three editions apply equally: the first two by their texts are named as the
    // conflict, the third is passed over. One of the two is also applied twice to presentation.
    let mut read = with_documents(&format!(
        "{docs}
#140=APPLICATION_CONTEXT('{PRESENTATION}');
#141=PRODUCT_DEFINITION_CONTEXT('',#140,'design');
#142=PRODUCT_DEFINITION_CONTEXT_ASSOCIATION(#80,#141,$);
#143=APPLIED_DOCUMENT_REFERENCE(#112,'',(#141));
#144=APPLIED_DOCUMENT_REFERENCE(#112,'',(#141));"
    ));
    assert_eq!(read.parts[0].pmi.standard, None);
    let conflict = read
        .skipped
        .iter()
        .position(|s| matches!(s.why, Skip::StandardConflict(_)));
    let conflict = read.skipped.remove(conflict.unwrap());
    let source = |standard, document| StandardSource {
        standard: Some(standard),
        document,
        context: 82,
    };
    let both = [source(Standard::Asme2009, 112), source(asme_2018(), 102)];
    assert_eq!(conflict.entity, read.parts[0].shape);
    assert_eq!(conflict.why, Skip::StandardConflict(Box::new(both)));
    assert_eq!(passed(&read), [(122, 82), (112, 141)]);
}
