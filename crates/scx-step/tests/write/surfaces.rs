// Written for solidcorex (docs/research/100-step-pmi.md, issue 938). Apache-2.0.
//! Surface texture and hardness in the schema's own form, and what the values, the texts beside
//! them and one another say of the same faces. `symbols.rs` has the form with named limits.

use super::symbols::{SURFACES, file_with};
use super::*;
use scx_step::pmi::surface::{Finding, Hardness, Kind, Requirement, Texture};
use scx_step::pmi::{FileItem, Read, Skip, read as read_pmi};

/// The units, the context and the aspect #90003 on the second face.
const COMMON: &str = r"
#90011=DESCRIPTIVE_REPRESENTATION_ITEM('','a note');
#90100=(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MICRO.,.METRE.));
#90101=(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.));
#90102=REPRESENTATION_CONTEXT('','');
#90103=GEOMETRIC_ITEM_SPECIFIC_USAGE('',$,#90003,$REP,$F1);
#90128=DIMENSIONAL_EXPONENTS(0.,0.,0.,0.,0.,0.,0.);
";

/// A texture on the first face as the schema has it (`SURFACE_TEXTURE_REPRESENTATION`, WR1 to
/// WR4): the method is its one description, each measure has its parameter's name.
const TEXTURE: &str = r"
#90200=PROPERTY_DEFINITION('surface texture',$,#90001);
#90201=PROPERTY_DEFINITION_REPRESENTATION(#90200,#90202);
#90202=SURFACE_TEXTURE_REPRESENTATION('surface texture',(#90203,#90204,#90205,#90208,#90209),#90102);
#90203=DESCRIPTIVE_REPRESENTATION_ITEM('measuring method','stylus');
#90204=MEASURE_REPRESENTATION_ITEM('Ra',LENGTH_MEASURE(0.8),#90100);
#90205=VALUE_RANGE('Rz',SET_REPRESENTATION_ITEM((#90206,#90207)));
#90206=MEASURE_REPRESENTATION_ITEM('upper limit',LENGTH_MEASURE(6.3),#90100);
#90207=MEASURE_REPRESENTATION_ITEM('lower limit',LENGTH_MEASURE(0.0016),#90101);
#90208=MEASURE_REPRESENTATION_ITEM('machining allowance',LENGTH_MEASURE(0.5),#90101);
#90209=MEASURE_REPRESENTATION_ITEM('Rsk',RATIO_MEASURE(0.5),#90101);
#90210=REPRESENTATION('measuring direction',(#90011),#90102);
#90211=REPRESENTATION_RELATIONSHIP('',$,#90202,#90210);
";

/// A hardness on the second face as the schema has it (`HARDNESS_REPRESENTATION`, WR1 to WR5).
const HARDNESS: &str = r"
#90300=PROPERTY_DEFINITION('hardness',$,#90003);
#90301=PROPERTY_DEFINITION_REPRESENTATION(#90300,#90302);
#90302=HARDNESS_REPRESENTATION('hardness',(#90303,#90304,#90305,#90306),#90102);
#90303=DESCRIPTIVE_REPRESENTATION_ITEM('measuring method','Vickers');
#90304=DESCRIPTIVE_REPRESENTATION_ITEM('measuring position','tooth root');
#90305=MEASURE_REPRESENTATION_ITEM('hardness',NUMERIC_MEASURE(640.),#90307);
#90306=MEASURE_REPRESENTATION_ITEM('depth',LENGTH_MEASURE(0.3),#90101);
#90307=CONTEXT_DEPENDENT_UNIT(#90128,'HV30/20');
";

fn read_of(records: &str) -> Read {
    read_pmi(&file_with(&format!("{COMMON}{records}")).0)
}

/// The one requirement of the file.
fn only(records: &str) -> Requirement {
    let read = read_of(records);
    let [part] = &read.parts[..] else { panic!() };
    let [one] = &part.pmi.surfaces[..] else {
        panic!()
    };
    one.requirement.clone()
}

fn textures(r: &Requirement) -> &[Texture] {
    let Kind::Texture(all) = &r.kind else {
        panic!()
    };
    all
}

fn hardness(r: &Requirement) -> &Hardness {
    let Kind::Hardness(h) = &r.kind else { panic!() };
    h
}

/// A texture limit in mm.
fn mm(length: Option<scx_step::pmi::surface::Length>) -> f64 {
    length.unwrap().mm
}

#[test]
fn a_texture_in_the_schemas_form_has_each_parameter_by_its_name() {
    let texture = only(TEXTURE);
    let [ra, rz] = textures(&texture) else {
        panic!()
    };
    assert_eq!(texture.method.as_deref(), Some("stylus"));
    assert_eq!(ra.parameter.as_deref(), Some("Ra"));
    close(mm(ra.value), 0.0008, 1e-16);
    assert_eq!((ra.lower, ra.upper), (None, None));
    // The lower limit is the one named so, whatever the order and the units.
    assert_eq!(rz.parameter.as_deref(), Some("Rz"));
    close(mm(rz.lower), 0.0016, 1e-16);
    close(mm(rz.upper), 0.0063, 1e-16);
    assert_eq!(rz.value, None);
    // An allowance is no parameter and a skewness no length; both are named, as the direction is.
    assert_eq!(texture.findings, [90208, 90209, 90211].map(Finding::Unread),);
}

/// Both forms in one file, on the same two faces: the one with named limits (`SURFACES`) and the
/// schema's. Each reads as it does alone, and they give no value of one quantity twice.
#[test]
fn the_two_forms_read_beside_each_other() {
    let exponents = "#90128=DIMENSIONAL_EXPONENTS(0.,0.,0.,0.,0.,0.,0.);\n";
    let both = format!("{SURFACES}{exponents}{TEXTURE}{HARDNESS}");
    let read = read_pmi(&file_with(&both).0);
    assert!(read.unbound_surfaces.is_empty());
    let part = &read.parts[0];
    assert_eq!(part.ids.surfaces, [90107, 90121, 90201, 90301]);
    let [limits, rockwell, texture, vickers] = &part.pmi.surfaces[..] else {
        panic!()
    };
    assert_eq!(limits.faces, texture.faces);
    assert_eq!(rockwell.faces, vickers.faces);
    let named = &textures(&limits.requirement)[0];
    assert_eq!(named.parameter.as_deref(), Some("Ra"));
    close(mm(named.lower), 0.0004, 1e-16);
    close(mm(named.upper), 0.0008, 1e-16);
    assert_eq!(limits.requirement.findings, []);
    assert_eq!(textures(&texture.requirement), textures(&only(TEXTURE)));
    assert_eq!(
        texture.requirement.findings,
        [90208, 90209, 90211].map(Finding::Unread)
    );
    let h = hardness(&rockwell.requirement);
    assert_eq!((h.value, h.scale.as_deref()), (Some(60.0), Some("HRC")));
    assert_eq!(rockwell.requirement.findings, []);
    assert_eq!(vickers.requirement, only(HARDNESS));
}

#[test]
fn a_range_is_two_limits_by_name_or_none() {
    for (from, to) in [
        (
            "'lower limit',LENGTH_MEASURE(0.0016)",
            "'upper limit',LENGTH_MEASURE(0.0016)",
        ),
        ("LENGTH_MEASURE(6.3)", "PLANE_ANGLE_MEASURE(6.3)"),
        ("(#90206,#90207)", "(#90206)"),
        ("(#90206,#90207)", "(#90206,#99999)"),
    ] {
        let r = only(&TEXTURE.replace(from, to));
        assert_eq!(textures(&r).len(), 1, "{to}");
        assert!(r.findings.contains(&Finding::Unread(90205)), "{to}");
    }
    // A limit's name is read up to a length, as an item's is.
    for (space, read) in [(100, true), (200, false)] {
        let name = format!("'lower limit{}'", " ".repeat(space));
        let r = only(&TEXTURE.replace("'lower limit'", &name));
        assert_eq!(textures(&r).len(), if read { 2 } else { 1 });
        assert_eq!(r.findings.contains(&Finding::Unread(90205)), !read);
    }
    // The same parameter twice: the first stays, the second is named.
    let twice = only(&TEXTURE.replace("'Rz'", "'Ra'"));
    assert_eq!(textures(&twice).len(), 1);
    assert!(twice.findings.contains(&Finding::Duplicate(90205)));
    let reversed = only(&TEXTURE.replace("LENGTH_MEASURE(6.3)", "LENGTH_MEASURE(1.)"));
    assert!(reversed.findings.contains(&Finding::ReversedLimits));
}

#[test]
fn a_hardness_in_the_schemas_form_has_its_scale_load_and_dwell_time_by_its_unit() {
    let r = only(HARDNESS);
    let h = hardness(&r);
    assert_eq!((h.value, h.lower, h.upper), (Some(640.0), None, None));
    assert_eq!(h.scale.as_deref(), Some("HV30/20"));
    assert_eq!(h.unit, Some((90307, "HV30/20".to_owned())));
    assert_eq!(h.position.as_deref(), Some("tooth root"));
    assert_eq!(mm(h.depth), 0.3);
    assert_eq!(r.findings, []);

    let range = HARDNESS.replace("'HV30/20'", "'HRC'").replace(
        "MEASURE_REPRESENTATION_ITEM('hardness',NUMERIC_MEASURE(640.),#90307)",
        "VALUE_RANGE('hardness',SET_REPRESENTATION_ITEM((#90308,#90309)))",
    );
    let limits = "#90308=MEASURE_REPRESENTATION_ITEM('lower limit',NUMERIC_MEASURE(58.),#90307);\n\
                  #90309=MEASURE_REPRESENTATION_ITEM('upper limit',NUMERIC_MEASURE(62.),#90307);\n";
    let r = only(&format!("{range}{limits}"));
    let h = hardness(&r);
    assert_eq!((h.value, h.lower, h.upper), (None, Some(58.0), Some(62.0)));
    assert_eq!(h.scale.as_deref(), Some("HRC"));
    assert_eq!(r.findings, []);

    // Limits on two scales are no range.
    let mixed = limits.replace("(62.),#90307", "(62.),#90310");
    let other = "#90310=CONTEXT_DEPENDENT_UNIT(#90128,'HRA');\n";
    let r = only(&format!("{range}{mixed}{other}"));
    assert_eq!((hardness(&r).lower, hardness(&r).upper), (None, None));
    assert!(r.findings.contains(&Finding::Unread(90305)));

    // A number of newtons per square millimetre, or of a length, is on no hardness scale.
    for unit in [
        "(CONTEXT_DEPENDENT_UNIT('HV') LENGTH_UNIT() NAMED_UNIT(#90128))",
        "(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.))",
    ] {
        let r = only(&HARDNESS.replace("CONTEXT_DEPENDENT_UNIT(#90128,'HV30/20')", unit));
        assert_eq!(hardness(&r).value, None, "{unit}");
        assert!(r.findings.contains(&Finding::Unread(90305)), "{unit}");
    }
}

/// A note with `text` on the aspect `on`.
fn note(id: u64, on: u64, text: &str) -> String {
    let (rep, item, link) = (id + 1, id + 2, id + 3);
    format!(
        "#{id}=PROPERTY_DEFINITION('semantic text',$,#{on});\n\
         #{rep}=REPRESENTATION('',(#{item}),#90102);\n\
         #{item}=DESCRIPTIVE_REPRESENTATION_ITEM('','{text}');\n\
         #{link}=PROPERTY_DEFINITION_REPRESENTATION(#{id},#{rep});\n"
    )
}

#[test]
fn a_hardness_text_is_compared_with_its_scale_load_and_dwell_time() {
    let agree = &[][..];
    let differs = &[Finding::Disagreement(90400)][..];
    let open = &[Finding::NotCompared(90400)][..];
    for (scale, text, expected) in [
        ("HV30/20", "640 HV30/20", agree),
        ("HV30/20", "640 HV 30/20", agree),
        ("HV30/20", "600 HV 30/20", differs),
        // Another load or dwell time is another test.
        ("HV30/20", "640 HV10", differs),
        ("HV30/20", "640 HV30/10", differs),
        ("HV30/20", "640 HV3", differs),
        // Less than the scale says: the number is told apart, sameness is not certain.
        ("HV30/20", "640 HV30", open),
        ("HV30/20", "640 HV", open),
        ("HV30/20", "600 HV", differs),
        // The number may be the load.
        ("HV", "HV 30", open),
        ("HV", "640 HRC", differs),
        ("HBW 5/750", "640 HBW 5/750", agree),
        ("HBW 5/750", "640 HBW 10/3000", differs),
        // One load, however it is written; and digits apart are no one number.
        ("HV30/20", "640 HV 30.0/20", agree),
        ("HV30/20", "640 HV 3 0/20", open),
        ("HV30/20", "640 HV3 0/20", open),
        ("HRC", "640 HRC", agree),
        ("HRC", "HRC 640", agree),
        ("HRC", "HRC 60", differs),
        ("HR30N", "640 HR30N", agree),
        ("HR30N", "640 HR15N", differs),
        // The ball's material is said on one side only.
        ("HRBW", "640 HRB", open),
        ("HRC", "hardened to 640 HRC", open),
        ("HRC", "640 +2 HRC", open),
        // Two lines, one of which says something else.
        ("HRC", "640 HRC\\X\\0A60 HRC", differs),
        ("HRC", "640 HRC\\X\\0Aquenched", open),
    ] {
        let records = HARDNESS.replace("'HV30/20'", &format!("'{scale}'"));
        let r = only(&format!("{records}{}", note(90400, 90003, text)));
        assert_eq!(r.findings, expected, "{scale}: {text}");
        assert_eq!(r.text.len(), 1, "{scale}: {text}");
    }
}

/// The limits 0.4 and 0.8 um of `SURFACES`, for another parameter, standard and note.
#[test]
fn a_texture_text_is_compared_by_every_value_it_gives() {
    let whole = SURFACES;
    let agree = &[][..];
    let differs = &[Finding::Disagreement(90104)][..];
    let open = &[Finding::NotCompared(90104)][..];
    let symbol = r"SRFMRR\\w\\w\\wTURN\\w";
    for (parameter, standard, text, expected) in [
        ("Ra", "ISO 21920-1", "0.8 / Ra 0.8", agree),
        ("Ra", "ISO 21920-1:2021", "0.8 / Ra 0.8", agree),
        ("Ra", "DIN EN ISO 1302:2002", "0.8 / Ra 1.6", differs),
        // The unit of any other standard's symbol is not said.
        ("Ra", "ASME Y14.36", "0.8 / Ra 0.8", open),
        // Both limits, a second parameter that no value is for, and a line not understood.
        ("Ra", "ISO 1302", "Ra 0.8\\X\\0ARa 0.4", agree),
        ("Ra", "ISO 1302", "Ra 0.8\\X\\0ARa 0.2", differs),
        ("Ra", "ISO 1302", "Ra 0.8\\X\\0ARz 3.2", open),
        ("Ra", "ISO 1302", "Ra 0.8\\X\\0AL Ra 0.4", open),
        // A spacing is not in micrometres by the convention for heights.
        ("Rsm", "ISO 1302", "Rsm 0.8", open),
    ] {
        let records = whole
            .replace("'parameter','Ra'", &format!("'parameter','{parameter}'"))
            .replace("'ISO 21920-1'", &format!("'{standard}'"))
            .replace(&format!("{symbol}0.8 / Ra 0.8"), &format!("{symbol}{text}"));
        let read = read_pmi(&file_with(&records).0);
        let r = &read.parts[0].pmi.surfaces[0].requirement;
        assert_eq!(r.findings, expected, "{standard}: {text}");
    }
}

/// Systems give each annotation an aspect of its own. One on the same face that contradicts the
/// value is kept with it; one that is about something else, or on another face, is not.
#[test]
fn a_note_on_the_same_face_by_another_aspect_contradicts_too() {
    let aspect = |face: &str| {
        format!(
            "#90410=SHAPE_ASPECT('',$,$PDS,.T.);\n\
             #90411=GEOMETRIC_ITEM_SPECIFIC_USAGE('',$,#90410,$REP,{face});\n"
        )
    };
    for (face, text, expected) in [
        ("$F1", "600 HV30/20", &[Finding::Disagreement(90400)][..]),
        ("$F1", "640 HV30/20", &[]),
        ("$F1", "deburr", &[]),
        ("$F0", "600 HV30/20", &[]),
    ] {
        let records = format!("{HARDNESS}{}{}", aspect(face), note(90400, 90410, text));
        let r = only(&records);
        assert_eq!(r.findings, expected, "{face}: {text}");
        let texts: Vec<_> = r.text.iter().map(|i| (i.source, &i.text[..])).collect();
        let kept = if expected.is_empty() {
            vec![]
        } else {
            vec![(90400, text)]
        };
        assert_eq!(texts, kept, "{face}: {text}");
    }
}

/// The hardness of the second face again, at another depth and with another value.
fn second(depth: &str, value: &str) -> String {
    HARDNESS
        .replace("#903", "#905")
        .replace("LENGTH_MEASURE(0.3)", depth)
        .replace("640.", value)
}

#[test]
fn two_requirements_on_one_face_contradict_only_where_they_are_of_one_quantity() {
    for (depth, value, contradict) in [
        ("LENGTH_MEASURE(0.3)", "600.", true),
        ("LENGTH_MEASURE(0.3)", "640.", false),
        ("LENGTH_MEASURE(1.)", "450.", false),
    ] {
        let read = read_of(&format!("{HARDNESS}{}", second(depth, value)));
        let [a, b] = &read.parts[0].pmi.surfaces[..] else {
            panic!()
        };
        let expected = |link| {
            if contradict {
                vec![Finding::Disagreement(link)]
            } else {
                vec![]
            }
        };
        assert_eq!(a.requirement.findings, expected(90501), "{depth} {value}");
        assert_eq!(b.requirement.findings, expected(90301), "{depth} {value}");
    }
    // A note for each of two depths, on the one aspect: each is said by one of them.
    let notes = note(90400, 90003, "640 HV30/20") + &note(90410, 90003, "450 HV30/20");
    let two = second("LENGTH_MEASURE(1.)", "450.");
    let read = read_of(&format!("{HARDNESS}{two}{notes}"));
    for s in &read.parts[0].pmi.surfaces {
        assert_eq!(s.requirement.findings, []);
        assert_eq!(s.requirement.text.len(), 2);
    }
}

#[test]
fn a_value_outside_its_own_limits_is_named() {
    let item = "#90115=MEASURE_REPRESENTATION_ITEM('value',LENGTH_MEASURE(1.6),#90100);\n";
    let records = SURFACES.replace("#90114),#90102", "#90114,#90115),#90102");
    let read = read_pmi(&file_with(&format!("{records}{item}")).0);
    let r = &read.parts[0].pmi.surfaces[0].requirement;
    assert_eq!(textures(r).len(), 1);
    assert!(
        r.findings.contains(&Finding::OutsideLimits),
        "{:?}",
        r.findings
    );
    // The symbol's 0.8 is the upper limit and not the value: neither yes nor no.
    assert!(r.findings.contains(&Finding::NotCompared(90104)));
}

/// A requirement of the whole part is good STEP, but on no named face.
#[test]
fn a_requirement_of_the_part_itself_is_kept_beside_the_faces() {
    let read = read_of(&HARDNESS.replace("'hardness',$,#90003", "'hardness',$,$PDS"));
    let [r] = &read.unbound_surfaces[..] else {
        panic!()
    };
    assert_eq!(hardness(r).value, Some(640.0));
    let why = read.skipped.iter().find(|s| s.entity == 90301).unwrap();
    assert_eq!(why.why, Skip::NotFaces);
}

/// Many links on one long representation: what is past the limit is named, and what was read
/// before it is whole.
#[test]
fn many_links_on_one_representation_meet_a_limit_of_their_own() {
    const EACH: u64 = 400;
    let items: Vec<String> = (0..EACH).map(|k| format!("#{}", 91_000 + k)).collect();
    let mut records = format!(
        "#90999=SURFACE_TEXTURE_REPRESENTATION('',(#90998,{}),#90102);\n\
         #90998=MEASURE_REPRESENTATION_ITEM('Ra',LENGTH_MEASURE(0.8),#90100);\n",
        items.join(",")
    );
    for k in 0..EACH {
        let (item, property, link) = (91_000 + k, 92_000 + k, 93_000 + k);
        records += &format!(
            "#{item}=DESCRIPTIVE_REPRESENTATION_ITEM('','');\n\
             #{property}=PROPERTY_DEFINITION('surface texture',$,#90001);\n\
             #{link}=PROPERTY_DEFINITION_REPRESENTATION(#{property},#90999);\n"
        );
    }
    let read = read_of(&records);
    let whole = &read.parts[0].pmi.surfaces;
    let left: Vec<_> = read.skipped.iter().filter(|s| s.entity >= 93_000).collect();
    assert!(!whole.is_empty() && !left.is_empty());
    assert_eq!(whole.len() + left.len(), 400);
    assert!(left.iter().all(|s| s.why == Skip::TooManySurfaces));
    for s in whole {
        assert_eq!(s.faces.len(), 1);
        assert!(matches!(s.faces[0], FileItem::Face(_)));
        assert_eq!(s.requirement.text.len(), 400);
        close(mm(textures(&s.requirement)[0].value), 0.0008, 1e-16);
    }
    assert!(read.unbound_surfaces.is_empty());
}

/// The hardness of `second`, on the first face.
fn on_the_first(depth: &str, value: &str) -> String {
    second(depth, value).replace("$,#90003", "$,#90001")
}

/// One descriptive item in the representations of two faces, of which it is right for one.
#[test]
fn a_shared_text_is_held_against_each_face_it_is_given_for() {
    let item = "#90700=DESCRIPTIVE_REPRESENTATION_ITEM('indication','640 HV30/20');\n";
    let with_item = |records: String| {
        records
            .replace("#90306),#90102", "#90306,#90700),#90102")
            .replace("#90506),#90102", "#90506,#90700),#90102")
    };
    for (first, other) in [("640.", "450."), ("450.", "640.")] {
        let two = HARDNESS.replace("640.", first) + &on_the_first("LENGTH_MEASURE(0.3)", other);
        let read = read_of(&format!("{}{item}", with_item(two)));
        for s in &read.parts[0].pmi.surfaces {
            let r = &s.requirement;
            let right = hardness(r).value == Some(640.0);
            let expected = if right {
                vec![]
            } else {
                vec![Finding::Disagreement(90700)]
            };
            assert_eq!(r.findings, expected, "{first} {}", r.link);
            assert_eq!(r.text[0].name.as_deref(), Some("indication"));
        }
        assert_eq!(read.parts[0].pmi.surfaces.len(), 2);
    }
}

/// Two requirements on one face by two features, the note on the second's.
#[test]
fn a_note_is_compared_with_the_other_feature_of_its_faces_too() {
    let aspect = "#90410=SHAPE_ASPECT('',$,$PDS,.T.);\n\
                  #90411=GEOMETRIC_ITEM_SPECIFIC_USAGE('',$,#90410,$REP,$F1);\n";
    let deeper = second("LENGTH_MEASURE(1.)", "450.").replace("$,#90003", "$,#90410");
    let both = &[Finding::Disagreement(90400)][..];
    let none = &[][..];
    for (text, expected) in [
        // Wrong for both, right for its own feature's, right for the other's.
        ("600 HV30/20", [both, both]),
        ("450 HV30/20", [none, none]),
        ("640 HV30/20", [none, both]),
    ] {
        let note = note(90400, 90410, text);
        let read = read_of(&format!("{HARDNESS}{aspect}{deeper}{note}"));
        let [a, b] = &read.parts[0].pmi.surfaces[..] else {
            panic!()
        };
        let found = [a, b].map(|s| &s.requirement.findings[..]);
        assert_eq!(found, expected, "{text}");
    }
}

/// The scale's own name and the number's unit are read together, whichever says more.
#[test]
fn a_scale_and_a_unit_that_says_more_are_compared_as_one() {
    let differs = &[Finding::Disagreement(90400)][..];
    let open = &[Finding::NotCompared(90400)][..];
    let item = "#90308=DESCRIPTIVE_REPRESENTATION_ITEM('scale','SCALE');\n";
    let stated = |scale: &str, unit: &str| {
        let records = HARDNESS.replace("#90306),#90102", "#90306,#90308),#90102");
        let records = records.replace("'HV30/20'", &format!("'{unit}'"));
        records + &item.replace("SCALE", scale)
    };
    for (scale, unit) in [("HV", "HV30/20"), ("HV30/20", "HV")] {
        for (text, expected) in [
            ("640 HV", open),
            ("640 HV10", differs),
            ("640 HV30/20", &[]),
            ("600 HV", differs),
        ] {
            let records = stated(scale, unit);
            let r = only(&format!("{records}{}", note(90400, 90003, text)));
            assert_eq!(r.findings, expected, "{scale}, {unit}: {text}");
            assert_eq!(hardness(&r).scale.as_deref(), Some(scale));
            assert_eq!(hardness(&r).unit, Some((90307, unit.to_owned())));
        }
        // Another requirement with the whole scale in one name.
        let other = second("LENGTH_MEASURE(0.3)", "600.");
        let read = read_of(&format!("{}{other}", stated(scale, unit)));
        let found: Vec<_> = read.parts[0].pmi.surfaces.iter().collect();
        assert_eq!(
            found[0].requirement.findings,
            [Finding::Disagreement(90501)]
        );
        assert_eq!(
            found[1].requirement.findings,
            [Finding::Disagreement(90301)]
        );
    }
    // Two that contradict: the unit is named, and a text can't settle which one is meant.
    let records = stated("HV10", "HV30/20") + &note(90400, 90003, "640 HV10");
    let expected = [Finding::Disagreement(90307), Finding::NotCompared(90400)];
    assert_eq!(only(&records).findings, expected);
}

/// Many links on one representation with many relationships: each link has all of them or says
/// once that they are not all named, and every value is there.
#[test]
fn many_links_and_relationships_do_not_multiply() {
    const EACH: u64 = 400;
    let mut records = TEXTURE.replace(
        "#90201=PROPERTY_DEFINITION_REPRESENTATION(#90200,#90202);",
        "",
    );
    for k in 0..EACH {
        let (property, link, relation) = (92_000 + k, 93_000 + k, 94_000 + k);
        records += &format!(
            "#{property}=PROPERTY_DEFINITION('surface texture',$,#90001);\n\
             #{link}=PROPERTY_DEFINITION_REPRESENTATION(#{property},#90202);\n\
             #{relation}=REPRESENTATION_RELATIONSHIP('',$,#90202,#90210);\n"
        );
    }
    let read = read_of(&records);
    let all = &read.parts[0].pmi.surfaces;
    assert_eq!(all.len(), 400);
    let (mut whole, mut cut) = (0, 0);
    for s in all {
        let findings = &s.requirement.findings;
        assert_eq!(textures(&s.requirement).len(), 2);
        if findings.contains(&Finding::Unfinished) {
            // The two items that are not read, and the mark.
            assert_eq!(findings.len(), 3);
            cut += 1;
        } else {
            assert_eq!(findings.len(), 2 + 401);
            whole += 1;
        }
    }
    // The room is 65,536 entries for a file of this size.
    assert!(
        cut > 0 && whole > 0 && whole * 401 <= 1 << 16,
        "{whole} {cut}"
    );
}

/// A note that cannot be read does not hide the next one.
#[test]
fn an_unreadable_note_does_not_hide_the_next() {
    let broken = note(90400, 90003, "640 HV30/20").replace("(#90402)", "$");
    let next = note(90410, 90003, "600 HV30/20");
    let r = only(&format!("{HARDNESS}{broken}{next}"));
    let expected = [Finding::Unread(90400), Finding::Disagreement(90410)];
    assert_eq!(r.findings, expected);
}
