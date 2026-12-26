// Written for solidcorex. Apache-2.0.
//! The assembly usages that are more than one part in one place, on the files of scx#560: a higher
//! usage, which names a placement two others make, and a usage with a quantity. Each file is a
//! block of 10 x 20 x 5 mm with a corner at its origin, in an assembly.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_num::math::Affine;
use scx_num::vector3d::Vec3;
use scx_p21::parse;
use scx_p21::product::UsageQuantity;
use scx_step::validation::unit_name;
use scx_step::{ImportWarning, Imported, OldPlaces, ReadOptions, read};

const DOCUMENTS: &str = include_str!("data/usage_root_with_documents.step");
const HIGHER: &str = include_str!("data/usage_specified_higher.step");
const QUANTIFIED: &str = include_str!("data/usage_quantified.step");

fn read_text(text: &str) -> Imported {
    read(&parse(text).unwrap().exchange, &ReadOptions::default()).unwrap()
}

/// `text` with `from`, which it has once, replaced by `to`.
fn replaced(text: &str, from: &str, to: &str) -> String {
    assert_eq!(text.matches(from).count(), 1, "{from}");
    text.replace(from, to)
}

/// The tree, one entry an instance: the part's name, the instance it is in, the name of the usage
/// that places it and where its origin is.
fn tree(got: &Imported) -> Vec<(&str, Option<usize>, &str, Affine)> {
    let part = |i: usize| got.products.parts[i].name.as_str();
    got.products
        .instances
        .iter()
        .map(|i| {
            let by = i.by.as_ref().map_or("", |by| by.name.as_str());
            (part(i.part), i.parent, by, *i.world.placed().unwrap())
        })
        .collect()
}

fn shifted(x: f64, z: f64) -> Affine {
    Affine::translation(Vec3::new(x, 0.0, z))
}

/// Top has Sub 100 mm up, and Sub the plate at x = 50 mm. The higher usage names that plate from
/// Top: it adds none, and says nothing that is not read.
#[test]
fn a_higher_usage_adds_no_part() {
    let got = read_text(HIGHER);
    let is = [
        ("Top", None, "", Affine::IDENTITY),
        ("Sub", Some(0), "Sub:1", shifted(0.0, 100.0)),
        ("Plate", Some(1), "Plate:1", shifted(50.0, 100.0)),
    ];
    assert_eq!(tree(&got), is);
    assert_eq!(got.products.placed.len(), 1);
    assert_eq!(got.report.warnings, []);
    // The next usage is the one of Sub in Top: no path to the plate.
    let broken = read_text(&replaced(HIGHER, "$,#197,#206)", "$,#197,#197)"));
    assert_eq!(tree(&broken), is);
    let [ImportWarning::RecordLeftOut(e)] = &broken.report.warnings[..] else {
        panic!("{:?}", broken.report.warnings)
    };
    assert_eq!(
        e.one_line().to_string(),
        "STEP input refused: #211: parameter 4: expected the component of its next usage"
    );
}

/// A higher usage names a placement and is none, so the assembly it starts in lacks no use for it:
/// as the file has it, with a path that ends short, which is left out, and with a path that is not
/// there, where it is the plate's placement itself.
#[test]
fn no_use_is_lacking_for_a_higher_usage() {
    let short = replaced(HIGHER, "$,#197,#206)", "$,#197,#197)");
    let kept = |l: &&str| !["#206=", "#207="].iter().any(|id| l.starts_with(id));
    let recovered: Vec<_> = HIGHER.lines().filter(kept).collect();
    let recovered = recovered.join("\n");
    for (text, clean) in [(HIGHER, true), (&short[..], false), (&recovered[..], false)] {
        let got = read_text(text);
        assert_eq!(got.products.lacking_uses, []);
        assert_eq!(got.products.instances.len(), 3);
        let said = &got.report.warnings;
        assert_eq!(said.is_empty(), clean, "{said:?}");
    }
}

/// The higher usage of [`HIGHER`] with a place of its own, `place` (an axis placement of Top's) for
/// the plate's.
fn with_own_place(place: u64) -> String {
    let own = format!(
        "#211=SPECIFIED_HIGHER_USAGE_OCCURRENCE('Sub:1/Plate:1','','',#12,#34,$,#197,#206);\n\
         #900=CARTESIAN_POINT('',(7.,0.,0.));#901=AXIS2_PLACEMENT_3D('',#900,$,$);\n\
         #902=PRODUCT_DEFINITION_SHAPE('','',#211);\n\
         #903=ITEM_DEFINED_TRANSFORMATION('','',#40,#{place});\n\
         #904=(REPRESENTATION_RELATIONSHIP('','',#191,#19)\
         REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION(#903)SHAPE_REPRESENTATION_RELATIONSHIP());\n\
         #905=CONTEXT_DEPENDENT_SHAPE_REPRESENTATION(#904,#902);\n"
    );
    let record =
        "#211=SPECIFIED_HIGHER_USAGE_OCCURRENCE('Sub:1/Plate:1','','',#12,#34,$,#197,#206);\n";
    replaced(HIGHER, record, &own)
}

/// `text` without the line of record `id`.
fn drop_line(text: &str, id: &str) -> String {
    assert_eq!(
        text.lines().filter(|l| l.starts_with(id)).count(),
        1,
        "{id}"
    );
    let lines = text.lines().filter(|l| !l.starts_with(id));
    lines.flat_map(|l| [l, "\n"]).collect()
}

/// A place that the higher usage gives the plate itself is used where the usages on the way give
/// none, and named where they do.
#[test]
fn a_place_of_a_higher_usage_is_used_where_there_is_no_other() {
    let text = with_own_place(901);
    let both = read_text(&text);
    assert_eq!(tree(&both), tree(&read_text(HIGHER)));
    let not_used = ImportWarning::OwnPlacesNotUsed { usages: vec![211] };
    assert_eq!(both.report.warnings, [not_used]);
    // Neither the plate in Sub nor Sub in Top has one: the plate is at 7 mm in Top.
    for without in [vec!["#210="], vec!["#201="], vec!["#210=", "#201="]] {
        let text = without.iter().fold(text.clone(), |t, id| drop_line(&t, id));
        let got = read_text(&text);
        assert_eq!(got.report.warnings, [], "{without:?}");
        let plate = &got.products.instances[2];
        assert_eq!(
            plate.world.placed(),
            Some(&shifted(7.0, 0.0)),
            "{without:?}"
        );
        assert_eq!(got.products.placed.len(), 1);
        assert_eq!(got.products.placed[0].world, plate.world);
    }
    // One that has neither is where main had it: in the tree and nowhere.
    let nowhere = read_text(&drop_line(HIGHER, "#210="));
    assert_eq!(nowhere.products.instances[2].world.placed(), None);
    // The usage of the plate is not there: the higher one, which is no path then, places it.
    let lost = read_text(&drop_line(&drop_line(&text, "#206="), "#207="));
    assert_eq!(lost.products.instances.len(), 3);
    let plate = &lost.products.instances[2];
    assert_eq!(
        (plate.parent, plate.world.placed()),
        (Some(0), Some(&shifted(7.0, 0.0)))
    );
}

/// Two higher usages may not name one placement. Both are named, and their places are used only where
/// they are the same.
#[test]
fn a_placement_named_twice_has_no_place_of_one_of_them() {
    let second = |x: &str| {
        let own = format!(
            "#961=SPECIFIED_HIGHER_USAGE_OCCURRENCE('again','','',#12,#34,$,#197,#206);\n\
             #962=CARTESIAN_POINT('',({x},0.,0.));#963=AXIS2_PLACEMENT_3D('',#962,$,$);\n\
             #964=PRODUCT_DEFINITION_SHAPE('','',#961);\n\
             #965=ITEM_DEFINED_TRANSFORMATION('','',#40,#963);\n\
             #966=(REPRESENTATION_RELATIONSHIP('','',#191,#19)\
             REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION(#965)\
             SHAPE_REPRESENTATION_RELATIONSHIP());\n\
             #967=CONTEXT_DEPENDENT_SHAPE_REPRESENTATION(#966,#964);\n#900="
        );
        replaced(&with_own_place(901), "#900=", &own)
    };
    let twice = ImportWarning::PlacementNamedTwice {
        usages: vec![211, 961],
    };
    for (x, place) in [("7.", Some(shifted(7.0, 0.0))), ("8.", None)] {
        let got = read_text(&drop_line(&second(x), "#210="));
        let plate = &got.products.instances[2];
        assert_eq!(plate.world.placed(), place.as_ref());
        assert_eq!(got.report.warnings, std::slice::from_ref(&twice));
    }
    let both = read_text(&second("8."));
    assert_eq!(tree(&both), tree(&read_text(HIGHER)));
    let not_used = ImportWarning::OwnPlacesNotUsed {
        usages: vec![211, 961],
    };
    assert_eq!(both.report.warnings, [not_used, twice]);
}

/// The layers of a laminate are taken out of the assembly, and the higher usage that stands after
/// theirs still names the two usages it names.
#[test]
fn a_higher_usage_behind_a_laminate_keeps_its_two() {
    // The laminate's two usages are before the assembly's, which are given later ids.
    let laminate = "#950=PLY_LAMINATE_TABLE('','',#33,$);\n\
         #951=PLY_LAMINATE_SEQUENCE_DEFINITION('','',#33,$);\n\
         #952=PRODUCT('ply','ply','',());\n#953=PRODUCT_DEFINITION_FORMATION('','',#952);\n\
         #954=PRODUCT_DEFINITION('ply','',#953,#9);\n\
         #955=NEXT_ASSEMBLY_USAGE_OCCURRENCE('1','','',#950,#951,$);\n\
         #956=NEXT_ASSEMBLY_USAGE_OCCURRENCE('2','','',#951,#954,$);\n\
         #957=MAKE_FROM_USAGE_OPTION('3','','',#34,#950,1,'',$);\n#900=";
    let mut text = replaced(&drop_line(&with_own_place(901), "#210="), "#900=", laminate);
    for id in ["#197", "#206", "#211"] {
        text = text.replace(id, &id.replace('#', "#1"));
    }
    let got = read_text(&text);
    let layers = |w: &ImportWarning| matches!(w, ImportWarning::PliesNotParts { .. });
    assert!(
        got.report.warnings.iter().any(layers),
        "{:?}",
        got.report.warnings
    );
    let of = |i: &&scx_step::Instance| i.by.as_ref().is_some_and(|by| by.entity == 1206);
    let plate = got.products.instances.iter().find(of).unwrap();
    assert_eq!(plate.world.placed(), Some(&shifted(7.0, 0.0)));
}

/// A program that saved a body's place in the list of all finds it by the same number, though the
/// higher usage was a place in that list, and the part of a usage of several types a root.
#[test]
fn the_other_bodies_keep_their_old_numbers() {
    let numbers = |got: &Imported| -> Vec<(Option<u64>, usize)> {
        let by = |i: usize| got.products.instances[i].by.as_ref().map(|by| by.entity);
        let placed = got.products.placed.iter();
        placed.map(|p| (by(p.instance), p.number)).collect()
    };
    let second = replaced(
        HIGHER,
        "#211=",
        "#950=NEXT_ASSEMBLY_USAGE_OCCURRENCE('Plate:2','','',#12,#34,$);\n#211=",
    );
    let got = read_text(&second);
    assert_eq!(numbers(&got), [(Some(206), 0), (Some(950), 2)]);
    assert_eq!(got.products.old_places, OldPlaces::Counted(3));
    // So it does where the higher usage names no path and is left out, with a place or without.
    let plain = "#950=NEXT_ASSEMBLY_USAGE_OCCURRENCE('Plate:2','','',#12,#34,$);\n#211=";
    for text in [HIGHER.to_owned(), with_own_place(901)] {
        let broken = replaced(&text, "$,#197,#206)", "$,#197,#197)");
        let got = read_text(&replaced(&broken, "#211=", plain));
        assert_eq!(got.products.instances.len(), 4);
        assert_eq!(numbers(&got), [(Some(206), 0), (Some(950), 2)]);
        assert_eq!(got.products.old_places, OldPlaces::Counted(3));
    }
    // The screw's body was the root's. A second usage of it had none.
    let second = replaced(
        QUANTIFIED,
        "#189=",
        "#950=QUANTIFIED_ASSEMBLY_COMPONENT_USAGE('Screw:2','','',#12,#23,$,#184);\n#189=",
    );
    let got = read_text(&second);
    assert_eq!(numbers(&got), [(Some(189), 0), (Some(950), 1)]);
    assert_eq!(got.products.old_places, OldPlaces::Counted(1));
}

/// Four screws at x = 50 mm: one instance there, of the quantity 4, below the assembly.
#[test]
fn a_usage_of_four_screws_is_one_place_of_four() {
    let ex = parse(QUANTIFIED).unwrap().exchange;
    let got = read(&ex, &ReadOptions::default()).unwrap();
    assert_eq!(
        tree(&got),
        [
            ("Assembly", None, "", Affine::IDENTITY),
            ("Screw", Some(0), "Screw:1", shifted(50.0, 0.0)),
        ]
    );
    let quantity = |got: &Imported| got.products.instances[1].by.as_ref().unwrap().quantity;
    let four = UsageQuantity {
        value: Some(4.0),
        count: true,
        unit: Some(183),
    };
    assert_eq!(quantity(&got), Some(four));
    assert_eq!(unit_name(&ex, 183), Some("each"));
    assert_eq!(got.products.placed.len(), 1);
    // One screw has a place, so it is said that there are others.
    let others = ImportWarning::OtherAmounts { usages: vec![189] };
    assert_eq!(got.report.warnings, std::slice::from_ref(&others));
    let one = read_text(&replaced(QUANTIFIED, "(4.)", "(1.)"));
    assert_eq!(one.report.warnings, []);
    // Half a unit of a count is odd, and the file's to say; none is no quantity.
    let half = read_text(&replaced(QUANTIFIED, "(4.)", "(0.5)"));
    assert_eq!(quantity(&half).unwrap().value, Some(0.5));
    let none = read_text(&replaced(QUANTIFIED, "(4.)", "(0.)"));
    assert_eq!(tree(&none), tree(&got));
    assert_eq!(quantity(&none).unwrap().value, None);
    let [ImportWarning::RecordLeftOut(_), amount] = &none.report.warnings[..] else {
        panic!("{:?}", none.report.warnings)
    };
    assert_eq!(*amount, others);
}

/// An assembly that is a `PRODUCT_DEFINITION_WITH_ASSOCIATED_DOCUMENTS` has its two plates.
#[test]
fn an_assembly_with_documents_has_its_parts() {
    let got = read_text(DOCUMENTS);
    assert_eq!(
        tree(&got),
        [
            ("Assembly", None, "", Affine::IDENTITY),
            ("Plate", Some(0), "Plate:1", Affine::IDENTITY),
            ("Plate", Some(0), "Plate:2", shifted(50.0, 0.0)),
        ]
    );
    for by in got.products.instances.iter().filter_map(|i| i.by.as_ref()) {
        assert_eq!(by.quantity, None);
    }
}

/// A usage that places nothing yet is reported as not used, written as one type or as several, and
/// its part stands by itself.
#[test]
fn a_promissory_usage_is_reported() {
    let usage = "#189=(ASSEMBLY_COMPONENT_USAGE($)NEXT_ASSEMBLY_USAGE_OCCURRENCE()\
                 PRODUCT_DEFINITION_RELATIONSHIP('Screw:1','Screw:1','',#12,#23)\
                 PRODUCT_DEFINITION_USAGE()QUANTIFIED_ASSEMBLY_COMPONENT_USAGE(#184))";
    for promissory in [
        "#189=PROMISSORY_USAGE_OCCURRENCE('Screw:1','Screw:1','',#12,#23,$)",
        "#189=(ASSEMBLY_COMPONENT_USAGE($)\
         PRODUCT_DEFINITION_RELATIONSHIP('Screw:1','Screw:1','',#12,#23)\
         PRODUCT_DEFINITION_USAGE()PROMISSORY_USAGE_OCCURRENCE())",
    ] {
        let got = read_text(&replaced(QUANTIFIED, usage, promissory));
        let names: Vec<&str> = tree(&got).iter().map(|t| t.0).collect();
        assert_eq!(names, ["Assembly", "Screw"]);
        let one = |w: &ImportWarning| {
            matches!(
                w,
                ImportWarning::Unused {
                    count: 1,
                    first: 189,
                    ..
                }
            )
        };
        let warnings = &got.report.warnings;
        assert!(warnings.len() == 1 && one(&warnings[0]), "{warnings:?}");
    }
}
