// Written for solidcorex. Apache-2.0.
//! The dimensioning document in the written records (#2344).

use super::*;
use scx_step::write::plan;

const GDT: &str = "geometrical dimensioning and tolerancing representation";
const PRESENTATION: &str = "model based 3D annotation presentation";

// ISO TC184/SC4/WG12 N11521, valid_product_and_manufacturing_information_view_contexts:
// https://github.com/usnistgov/UUID/blob/f5cff28e9bfe2b46a5cfe5f0f65694b6daada18b/ap242_schema/mim_lf.exp#L54730-L54739
//   WR11: SIZEOF(QUERY(gdt_pdc
//                      <* gdt_representation_view_contexts
//                      | SIZEOF(['ISO 1101','ASME Y14.5'] * get_associated_mandatory_document_ids(gdt_pdc)) = 0)) =
//         0;
//   WR12: SIZEOF(QUERY(mb3d_pdc
//                      <* model_based_3d_annotation_presentation_view_contexts
//                      | SIZEOF(['ISO 1101','ISO 16792','ASME Y14.41','ASME Y14.5'] *
//                               get_associated_mandatory_document_ids(mb3d_pdc)) =
//                        0)) =
//         0;
//
// Follow get_associated_mandatory_document_ids (lines 45258–45295) on these files.
// It is the product's id that counts, even when the document names a formation.
pub(super) fn has_standard(ex: &Exchange, context: u64, allowed: &[&str]) -> bool {
    named(ex, "APPLIED_DOCUMENT_REFERENCE")
        .into_iter()
        .any(|(id, reference)| {
            let p = reference.params();
            let items = p[2].as_list().unwrap();
            if !items.contains(&Param::Ref(context)) {
                return false;
            }
            let mandatory = named(ex, "ROLE_ASSOCIATION").into_iter().any(|(_, role)| {
                rid(&role.params()[1]) == id
                    && get(ex, rid(&role.params()[0])).params()[0].as_str() == Some("mandatory")
            });
            mandatory
                && named(ex, "DOCUMENT_PRODUCT_EQUIVALENCE")
                    .into_iter()
                    .any(|(_, link)| {
                        if link.params()[2] != p[0] {
                            return false;
                        }
                        let related = get(ex, rid(&link.params()[3]));
                        let product = match related.name() {
                            "PRODUCT" => related,
                            "PRODUCT_DEFINITION_FORMATION" => get(ex, rid(&related.params()[2])),
                            _ => return false,
                        };
                        product.has("PRODUCT")
                            && allowed.contains(&product.params()[0].as_str().unwrap())
                    })
        })
}

fn flat(b: &Brep, standard: Option<Standard>) -> Pmi<On> {
    Pmi {
        standard,
        tolerances: vec![Tolerance::new(
            ToleranceKind::Flatness,
            0.06,
            vec![on(0, Item::Face(plane(b, 2, 2.0)))],
        )],
        ..Pmi::default()
    }
}

fn check_flatness(ex: &Exchange, written: &Written, b: &Brep) {
    let flat = named(ex, "FLATNESS_TOLERANCE");
    assert_eq!(flat.len(), 1);
    let params = flat[0].1.params();
    let magnitude = get(ex, rid(&params[2]));
    assert_eq!(magnitude.params()[0].as_f64(), Some(0.06));
    let faces = used(ex, rid(&params[3]));
    let top = plane(b, 2, 2.0);
    let (_, id) = written.faces[0][0].iter().find(|(f, _)| *f == top).unwrap();
    assert_eq!(faces, [*id]);
    assert_eq!(kind(ex, faces[0]), "ADVANCED_FACE");
}

#[test]
fn no_writable_standard_keeps_the_tolerance_without_an_empty_context() {
    let b = block([0.0; 3], [20.0, 10.0, 2.0]);
    let other = Standard::Other {
        product: "ASME Y14.5".into(),
        edition: Some("ASME Y14.5-2018".into()),
    };
    for standard in [None, Some(other)] {
        let parts = [Part {
            name: "Plate",
            bodies: vec![Body::new("Block", &b)],
            pmi: flat(&b, standard.clone()),
            ..Part::default()
        }];
        let opts = WriteOptions::default().without_validation();
        let planned = run(|cx| plan(&parts, 0, &opts, cx)).unwrap();
        let written = run(|cx| write(&parts, 0, &opts, cx)).unwrap();
        assert_eq!(written.pmi_without_standard, [0]);
        assert_eq!(planned.pmi_without_standard, written.pmi_without_standard);
        assert_eq!(planned.omitted, written.omitted);
        let lost: Vec<_> = standard
            .into_iter()
            .map(|s| (0, Omitted::Standard(s)))
            .collect();
        assert_eq!(written.omitted, lost);
        let ex = &parse(&written.clone().into_parts().0.text)
            .unwrap()
            .exchange;
        check_flatness(ex, &written, &b);
        for name in [
            "PRODUCT_DEFINITION_CONTEXT_ASSOCIATION",
            "APPLIED_DOCUMENT_REFERENCE",
            "DOCUMENT_PRODUCT_EQUIVALENCE",
            "ROLE_ASSOCIATION",
        ] {
            assert!(named(ex, name).is_empty(), "{name}");
        }
        assert!(
            named(ex, "APPLICATION_CONTEXT")
                .iter()
                .all(|(_, a)| a.params()[0].as_str() != Some(GDT))
        );
    }
    // A caller asking to lose nothing did not supply a standard to lose.
    let w = export(std::slice::from_ref(&b), flat(&b, None)).unwrap();
    assert_eq!(w.pmi_without_standard, [0]);
    let empty = export(&[b], Pmi::default()).unwrap();
    assert!(empty.pmi_without_standard.is_empty());
}

/// Only WR11 and WR12, on a control with exactly one context of each kind.
fn rules(text: &str) -> (bool, bool) {
    let ex = &parse(text).unwrap().exchange;
    let check = |application: &str, allowed: &[&str]| {
        let contexts: Vec<_> = named(ex, "PRODUCT_DEFINITION_CONTEXT")
            .into_iter()
            .filter(|(_, c)| get(ex, rid(&c.params()[1])).params()[0].as_str() == Some(application))
            .collect();
        assert_eq!(contexts.len(), 1);
        has_standard(ex, contexts[0].0, allowed)
    };
    (
        check(GDT, &["ISO 1101", "ASME Y14.5"]),
        check(
            PRESENTATION,
            &["ISO 1101", "ISO 16792", "ASME Y14.41", "ASME Y14.5"],
        ),
    )
}

#[test]
fn each_mandatory_role_counts_only_on_its_own_reference() {
    let b = block([0.0; 3], [20.0, 10.0, 2.0]);
    let written = export(std::slice::from_ref(&b), flat(&b, Some(Standard::Iso1101))).unwrap();
    assert!(written.pmi_without_standard.is_empty());
    let text = written.clone().into_parts().0.text;
    let ex = &parse(&text).unwrap().exchange;
    check_flatness(ex, &written, &b);
    let link = named(ex, "PRODUCT_DEFINITION_CONTEXT_ASSOCIATION")[0]
        .1
        .params();
    let (pd, context, role) = (rid(&link[0]), rid(&link[1]), rid(&link[2]));
    assert!(has_standard(ex, context, &["ISO 1101"]));
    let (id, association) = named(ex, "ROLE_ASSOCIATION")[0];
    let mandatory = rid(&association.params()[0]);
    let applied = rid(&association.params()[1]);
    let semantic = format!("#{id}=ROLE_ASSOCIATION(#{mandatory},#{applied});");

    // Add a presentation document to the same part in the test only. Share the
    // OBJECT_ROLE, but give each reference its own ROLE_ASSOCIATION.
    let pctx = named(ex, "PRODUCT_CONTEXT")[0].0;
    let presentation = format!("#900010=ROLE_ASSOCIATION(#{mandatory},#900009);");
    let (data, end) = text.rsplit_once("ENDSEC;").unwrap();
    let both = format!(
        "{data}
#900001=APPLICATION_CONTEXT('{PRESENTATION}');
#900002=PRODUCT_DEFINITION_CONTEXT('',#900001,'design');
#900003=PRODUCT_DEFINITION_CONTEXT_ASSOCIATION(#{pd},#900002,#{role});
#900004=PRODUCT('ASME Y14.5','',$,(#{pctx}));
#900005=PRODUCT_DEFINITION_FORMATION('ASME Y14.5-2009',$,#900004);
#900006=DOCUMENT_TYPE('configuration controlled document version');
#900007=DOCUMENT('ASME Y14.5-2009','',$,#900006);
#900008=DOCUMENT_PRODUCT_EQUIVALENCE('equivalence',$,#900007,#900005);
#900009=APPLIED_DOCUMENT_REFERENCE(#900007,'',(#900002));
{presentation}
ENDSEC;{end}"
    );
    assert_eq!(rules(&both), (true, true));
    assert_eq!(rules(&both.replace(&semantic, "")), (false, true));
    assert_eq!(rules(&both.replace(&presentation, "")), (true, false));
    let wrong = both.replace("PRODUCT('ISO 1101'", "PRODUCT('ISO 16792'");
    assert_eq!(rules(&wrong), (false, true));
}
