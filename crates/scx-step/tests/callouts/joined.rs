// Written for solidcorex. Apache-2.0.
//! What the review of the callouts added: malformed lists, a stop, shared styles, whole turns and
//! whose a callout is.

use scx_num::budget::Stop;
use scx_step::callouts::read_until;
use scx_step::presentation::presentation;

use super::*;

/// Angles a whole turn apart are a circle also where the conversion of 20 and 380 degrees left
/// them a rounding more than that apart; a short arc stays one, and angles past every number are
/// no arc.
#[test]
fn a_whole_turn_from_anywhere_is_a_circle() {
    let turned = 20f64.to_radians();
    let whole = 380f64.to_radians();
    assert!(whole - turned != TAU, "the case is one with a rounding");
    let trimmed = |a: f64, b: f64| {
        format!(
            "#120=TRIMMED_CURVE('',#110,(PARAMETER_VALUE({a:?})),(PARAMETER_VALUE({b:?})),.T.,.PARAMETER.);\n"
        )
    };
    for (a, b, sweep) in [(turned, whole, TAU), (1.0, 1.0 + 1e-9, 1e-9)] {
        let (p, r) = paths("#120", &trimmed(a, b));
        assert!(r.skipped.is_empty(), "{:?}", r.skipped);
        let [Stroke::Arc(arc)] = &p[0][..] else {
            panic!("{p:?}")
        };
        assert!((arc.sweep - sweep).abs() < 1e-15, "{arc:?}");
    }
    let far = "#120=TRIMMED_CURVE('',#110,(PARAMETER_VALUE(-1.E308)),(PARAMETER_VALUE(1.E308)),.T.,.PARAMETER.);\n";
    let (p, r) = paths("#120", far);
    assert!(p.is_empty(), "{p:?}");
    assert_eq!(why(&r), [(120, &Skip::Curve("TRIMMED_CURVE".into()))]);
}

/// A list with something that is no entity is listed, and the rest of it is read; a plane that
/// does not say what is on it has nothing wrong.
#[test]
fn a_list_with_no_entity_in_it_is_listed() {
    let (p, r) = paths("1,#110", "");
    assert_eq!((p.len(), why(&r)), (1, vec![(103, &Skip::Broken)]));
    let ex = file(
        AP242,
        MM,
        "#100=DRAUGHTING_MODEL('',(#101,#104,#105),#5);\n#101=DRAUGHTING_CALLOUT('c',(1,#102));\n\
         #105=ANNOTATION_PLANE('',(),#106,$);\n#106=PLANE('',#107);\n#107=AXIS2_PLACEMENT_3D('',#108,$,$);\n\
         #108=CARTESIAN_POINT('',(0.,0.,0.));\n\
         #102=ANNOTATION_CURVE_OCCURRENCE('c',(),#103);\n#103=GEOMETRIC_CURVE_SET('note',$);\n\
         #104=DRAUGHTING_CALLOUT('d',$);\n",
    );
    let r = read(&ex, &ReadOptions::default());
    let broken = [101, 104, 102].map(|id| (id, &Skip::Broken));
    assert_eq!((r.callouts.len(), why(&r)), (2, broken.to_vec()));
    assert_eq!(r.planes.len(), 1);
}

/// With the stop set nothing is drawn, and every callout that has something to draw says so.
#[test]
fn a_set_stop_ends_the_read() {
    let ex = file(
        AP242,
        MM,
        "#100=DRAUGHTING_MODEL('',(#101),#5);\n#101=DRAUGHTING_CALLOUT('c',(#102));\n\
         #102=ANNOTATION_CURVE_OCCURRENCE('c',(),#103);\n#103=GEOMETRIC_CURVE_SET('note',(#110));\n\
         #110=POLYLINE('',(#111,#112));\n#111=CARTESIAN_POINT('',(0.,0.,0.));\n\
         #112=CARTESIAN_POINT('',(1.,0.,0.));\n#120=SHAPE_ASPECT('','',#13,.T.);\n\
         #121=DRAUGHTING_MODEL_ITEM_ASSOCIATION('','',#120,#100,#101);\n",
    );
    let stop = Stop::new();
    let r = read_until(&ex, &ReadOptions::default(), &stop);
    assert_eq!(r, read(&ex, &ReadOptions::default()));
    assert_eq!(r.callouts[0].drawings.len(), 1);
    stop.set();
    let r = read_until(&ex, &ReadOptions::default(), &stop);
    assert_eq!((r.callouts.len(), r.callouts[0].drawings.len()), (1, 0));
    assert_eq!(why(&r), [(101, &Skip::Cancelled), (120, &Skip::Cancelled)]);
}

/// What many callouts share and does not read is listed once.
#[test]
fn a_shared_curve_that_is_not_read_is_listed_once() {
    let ids: Vec<u64> = (0..20).map(|k| 100 + 2 * k).collect();
    let callout = |id: &u64| {
        let drawn = id + 1;
        format!(
            "#{id}=DRAUGHTING_CALLOUT('c',(#{drawn}));\n\
             #{drawn}=ANNOTATION_CURVE_OCCURRENCE('c',(),#50);\n"
        )
    };
    let callouts: String = ids.iter().map(callout).collect();
    let shown: Vec<String> = ids.iter().map(|id| format!("#{id}")).collect();
    let entities = format!(
        "#50=GEOMETRIC_CURVE_SET('note',(#51,#52));\n#51=ELLIPSE('',$,1.,2.);\n{callouts}\
         #99=DRAUGHTING_MODEL('',({}),#5);\n",
        shown.join(",")
    );
    let r = read(&file(AP242, MM, &entities), &ReadOptions::default());
    assert_eq!(r.callouts.len(), 20);
    assert_eq!(
        why(&r),
        [(51, &Skip::Curve("ELLIPSE".into())), (52, &Skip::Broken)]
    );
}

/// A colour behind thousands of repeated references is found, and by each item that shares the
/// style: the search has a limit of entities, not of references.
#[test]
fn a_colour_far_down_a_long_style_is_found() {
    let repeated = "#61,".repeat(5000);
    let ex = file(
        AP242,
        MM,
        &format!(
            "#60=PRESENTATION_STYLE_ASSIGNMENT(({repeated}#62));\n#61=NULL_STYLE(.NULL.);\n\
             #62=COLOUR_RGB('deep',0.25,0.5,1.);\n#63=STYLED_ITEM('',(#60),#21);\n#64=STYLED_ITEM('',(#60),#22);\n"
        ),
    );
    let styles = presentation(&ex).styles;
    for face in [21, 22] {
        assert_eq!(styles[&face].colour, [0.25, 0.5, 1.0]);
    }
}

/// A callout is the part's whose shape its model shows through several plain relationships, one
/// of them a complex instance; a link to a centre of symmetry says the part and is geometry.
#[test]
fn a_callout_finds_its_part_through_a_chain() {
    let ex = file(
        AP242,
        MM,
        "#30=PRODUCT_DEFINITION('design','',$,$);\n#31=PRODUCT_DEFINITION_SHAPE('','',#30);\n\
         #32=SHAPE_REPRESENTATION('',(#40),#5);\n#33=SHAPE_DEFINITION_REPRESENTATION(#31,#32);\n\
         #34=SHAPE_REPRESENTATION('',(#40),#5);\n#36=SHAPE_REPRESENTATION('',(#40),#5);\n\
         #35=( REPRESENTATION_RELATIONSHIP('','',#32,#34) SHAPE_REPRESENTATION_RELATIONSHIP() );\n\
         #37=SHAPE_REPRESENTATION_RELATIONSHIP('','',#36,#34);\n\
         #40=AXIS2_PLACEMENT_3D('',#41,$,$);\n#41=CARTESIAN_POINT('',(0.,0.,0.));\n\
         #44=REPRESENTATION_MAP(#40,#36);\n#45=MAPPED_ITEM('',#44,#40);\n\
         #100=DRAUGHTING_MODEL('',(#45,#101),#5);\n#101=DRAUGHTING_CALLOUT('chain',());\n\
         #110=DRAUGHTING_MODEL('',(#111),#5);\n#111=DRAUGHTING_CALLOUT('centre',());\n\
         #112=DRAUGHTING_MODEL_ITEM_ASSOCIATION('','',#113,#110,#111);\n\
         #113=CENTRE_OF_SYMMETRY('','',#31,.F.);\n#114=SHAPE_ASPECT('','',#31,.T.);\n\
         #115=SHAPE_ASPECT_DERIVING_RELATIONSHIP('','',#113,#114);\n\
         #116=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#114,#20,#21);\n",
    );
    let r = read(&ex, &ReadOptions::default());
    assert!(r.skipped.is_empty(), "{:?}", r.skipped);
    let shapes: Vec<_> = r.callouts.iter().map(|c| c.shape).collect();
    assert_eq!(shapes, [Some(31), Some(31)]);
    assert_eq!(r.callouts[1].links[0].to, LinkTo::Geometry);
    assert_eq!(r.aspects[&113], [FileItem::Centre(21)]);
}

/// Of two sections' callouts of one id the first is read, contents and all.
#[test]
fn the_first_of_two_callouts_of_one_id_is_read() {
    let ex = file(
        AP242,
        MM,
        "#100=DRAUGHTING_MODEL('',(#101),#5);\n#101=DRAUGHTING_CALLOUT('kept',(#102));\n\
         #102=ANNOTATION_CURVE_OCCURRENCE('c',(),#103);\n#103=GEOMETRIC_CURVE_SET('note',(#110));\n\
         #110=POLYLINE('',(#111,#112));\n#111=CARTESIAN_POINT('',(0.,0.,0.));\n\
         #112=CARTESIAN_POINT('',(1.,0.,0.));\n",
    );
    let text = scx_p21::write(&ex).unwrap();
    let text = text.replacen("DATA;", &format!("DATA('one',('{AP242}'));"), 1);
    let (first, end) = text.split_at(text.rfind("ENDSEC;").unwrap());
    let text = format!(
        "{first}ENDSEC;\nDATA('two',('{AP242}'));\n#101=DRAUGHTING_CALLOUT('shadow',());\n{end}"
    );
    let ex = scx_p21::parse(&text).unwrap().exchange;
    let r = read(&ex, &ReadOptions::default());
    assert!(r.skipped.is_empty(), "{:?}", r.skipped);
    assert_eq!(
        (r.callouts[0].name.as_str(), r.callouts[0].drawings.len()),
        ("kept", 1)
    );
}

/// An occurrence with a long style list of its own that many callouts have, in contexts of two
/// units, keeps its colour in each, and its width in the unit of each.
#[test]
fn a_shared_occurrence_keeps_its_look_in_every_callout() {
    let repeated = "#61,".repeat(5000);
    let ex = file(
        AP242,
        MM,
        &format!(
            "#60=PRESENTATION_STYLE_ASSIGNMENT((#63));\n#61=NULL_STYLE(.NULL.);\n\
             #62=COLOUR_RGB('deep',0.25,0.5,1.);\n#63=CURVE_STYLE('',#64,LENGTH_MEASURE(2.),#62);\n\
             #64=DRAUGHTING_PRE_DEFINED_CURVE_FONT('dashed');\n#8={INCH};\n\
             #9=( GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNIT_ASSIGNED_CONTEXT((#8,#2)) \
             REPRESENTATION_CONTEXT('','3D') );\n\
             #100=DRAUGHTING_MODEL('',(#101),#5);\n#101=DRAUGHTING_CALLOUT('a',(#103));\n\
             #110=DRAUGHTING_MODEL('',(#111),#9);\n#111=DRAUGHTING_CALLOUT('b',(#103));\n\
             #103=ANNOTATION_CURVE_OCCURRENCE('c',({repeated}#60),#104);\n\
             #104=GEOMETRIC_CURVE_SET('note',(#105));\n#105=POLYLINE('',(#106,#107));\n\
             #106=CARTESIAN_POINT('',(0.,0.,0.));\n#107=CARTESIAN_POINT('',(1.,0.,0.));\n"
        ),
    );
    let r = read(&ex, &ReadOptions::default());
    assert!(r.skipped.is_empty(), "{:?}", r.skipped);
    let widths: Vec<_> = r
        .callouts
        .iter()
        .map(|c| {
            let look = &c.drawings[0].look;
            assert_eq!(look.colour, Some([0.25, 0.5, 1.0]));
            assert_eq!(look.font.as_deref(), Some("dashed"));
            look.width.unwrap()
        })
        .collect();
    assert_eq!(widths.len(), 2);
    assert!((widths[0] - 2.0).abs() < 1e-12 && (widths[1] - 50.8).abs() < 1e-12);
}
