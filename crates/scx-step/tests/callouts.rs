// Written for solidcorex. Apache-2.0.
//! The callouts, annotation planes, links and placeholders of a file's drawn PMI
//! (`scx_step::callouts`): small files written here, whose expected values follow from the
//! numbers in them, files made to be costly or broken, and the NIST PMI corpus against its own
//! entity counts and the validation figures it states.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use std::collections::BTreeMap;
use std::f64::consts::{FRAC_PI_2, PI, TAU};

use scx_num::vector3d::Point3;
use scx_p21::exchange::{Exchange, Param};
use scx_p21::units::{MissingUnits, UnitsFault};
use scx_step::ReadOptions;
use scx_step::callouts::{
    Arc, Callout, Drawing, LeaderEnd, LinkTo, MAX_CALLOUTS, MAX_ITEMS, MAX_POINTS, Read, Role,
    Skip, Stroke, Symbol, read,
};
use scx_step::pmi::FileItem;

#[path = "callouts/corpus.rs"]
mod corpus;
#[path = "callouts/files.rs"]
mod files;
#[path = "callouts/hostile.rs"]
mod hostile;
#[path = "callouts/joined.rs"]
mod joined;
#[path = "callouts/uses.rs"]
mod uses;

const MM: &str = "( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.) )";
/// The inch as a conversion of the millimetre #6.
const INCH: &str = "( CONVERSION_BASED_UNIT('INCH',#7) LENGTH_UNIT() NAMED_UNIT(*) )";

/// A file of one part (its shape #13) with the faces #21 and #22 and `entities`, in the unit
/// `unit` (#1) and radians; its context is #5.
fn file(schema: &str, unit: &str, entities: &str) -> Exchange {
    let text = format!(
        "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\n\
         FILE_NAME('t','',(''),(''),'','','');\nFILE_SCHEMA(('{schema}'));\nENDSEC;\nDATA;\n\
         #1={unit};\n#2=( NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.) );\n\
         #5=( GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNIT_ASSIGNED_CONTEXT((#1,#2)) \
         REPRESENTATION_CONTEXT('','3D') );\n\
         #6={MM};\n#7=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#6);\n\
         #12=PRODUCT_DEFINITION('design','',$,$);\n#13=PRODUCT_DEFINITION_SHAPE('','',#12);\n\
         #20=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#21,#22),#5);\n\
         #21=ADVANCED_FACE('',(),$,.T.);\n#22=ADVANCED_FACE('',(),$,.T.);\n\
         #23=SHAPE_DEFINITION_REPRESENTATION(#13,#20);\n\
         {entities}ENDSEC;\nEND-ISO-10303-21;\n"
    );
    scx_p21::parse(&text).unwrap().exchange
}

const AP242: &str = "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF";

fn near(a: Point3, b: [f64; 3]) {
    assert!(a.distance(Point3::from_array(b)) < 1e-12, "{a:?} {b:?}");
}

fn why(r: &Read) -> Vec<(u64, &Skip)> {
    r.skipped.iter().map(|s| (s.entity, &s.why)).collect()
}

/// An AP214 file as the polyline practice writes it: no `DRAUGHTING_CALLOUT`; the text and the
/// frame of one annotation are two occurrences of one name, related; a second annotation is
/// filled; an occurrence no model shows is no callout. Lengths are inches.
#[test]
fn an_ap214_file_s_occurrences_are_its_callouts() {
    let ex = file(
        "AUTOMOTIVE_DESIGN { 1 0 10303 214 3 1 1 }",
        INCH,
        "#100=DRAUGHTING_MODEL('all',(#110,#150),#5);\n\
         #110=ANNOTATION_PLANE('Front',(),#111,(#120,#130));\n\
         #111=PLANE('',#112);\n#112=AXIS2_PLACEMENT_3D('',#113,#114,#115);\n\
         #113=CARTESIAN_POINT('',(0.,0.,2.));\n#114=DIRECTION('',(0.,-1.,0.));\n#115=DIRECTION('',(1.,0.,0.));\n\
         #120=ANNOTATION_CURVE_OCCURRENCE('Flat.1',(#121),#125);\n\
         #121=PRESENTATION_STYLE_ASSIGNMENT((#122));\n#122=CURVE_STYLE('',#123,POSITIVE_LENGTH_MEASURE(0.01),#124);\n\
         #123=DRAUGHTING_PRE_DEFINED_CURVE_FONT('continuous');\n#124=COLOUR_RGB('',0.25,0.5,1.);\n\
         #125=GEOMETRIC_CURVE_SET('flatness',(#126,#127));\n\
         #126=POLYLINE('',(#128,#129));\n#127=POLYLINE('',(#129,#113,#128));\n\
         #128=CARTESIAN_POINT('',(0.,0.,0.));\n#129=CARTESIAN_POINT('',(3.,0.,2.));\n\
         #130=ANNOTATION_CURVE_OCCURRENCE('Flat.1',(#121),#131);\n#131=GEOMETRIC_CURVE_SET('flatness',(#126));\n\
         #140=ANNOTATION_OCCURRENCE_RELATIONSHIP('','',#120,#130);\n\
         #150=ANNOTATION_FILL_AREA_OCCURRENCE('Note.1',(),#151,#128);\n#151=ANNOTATION_FILL_AREA('note',(#127));\n\
         #160=ANNOTATION_CURVE_OCCURRENCE('sheet',(),#126);\n\
         #170=ANNOTATION_OCCURRENCE_RELATIONSHIP('','',#150,#120);\n",
    );
    let r = read(&ex, &ReadOptions::default());
    assert_eq!(why(&r), [(160, &Skip::NotShown)]);
    assert!(!r.callouts[0].hidden);
    // Flat.1 is one callout of two occurrences. Note.1 is related to it, but is no part of it:
    // its name is another.
    assert_eq!(
        r.callouts.iter().map(|c| c.entity).collect::<Vec<_>>(),
        [120, 150]
    );
    let flat = &r.callouts[0];
    assert_eq!((flat.name.as_str(), flat.shape), ("Flat.1", Some(13)));
    assert_eq!(
        (&flat.models[..], &flat.planes[..]),
        (&[100][..], &[110][..])
    );
    assert_eq!(
        flat.drawings.iter().map(|d| d.entity).collect::<Vec<_>>(),
        [120, 130]
    );
    let d = &flat.drawings[0];
    assert_eq!((d.presents.as_str(), d.filled), ("flatness", false));
    assert_eq!(d.look.colour, Some([0.25, 0.5, 1.0]));
    assert_eq!(d.look.font.as_deref(), Some("continuous"));
    assert!((d.look.width.unwrap() - 0.254).abs() < 1e-15);
    let Stroke::Line(p) = &d.paths[0][0] else {
        panic!()
    };
    near(p[1], [76.2, 0.0, 50.8]);
    // sqrt(3² + 2²), then 3 and 2: in inches.
    assert!((d.length() - 25.4 * (2.0 * 13f64.sqrt() / 2.0 + 5.0)).abs() < 1e-12);
    let note = &r.callouts[1];
    assert_eq!((&note.models[..], &note.planes[..]), (&[100][..], &[][..]));
    assert!(note.drawings[0].filled);
    assert_eq!(note.drawings[0].paths.len(), 1);
    let plane = &r.planes[0];
    assert_eq!(
        (plane.name.as_str(), &plane.callouts[..], plane.size),
        ("Front", &[120][..], None)
    );
    near(plane.at.origin(), [0.0, 0.0, 50.8]);
    assert_eq!(plane.at.z().as_vec().to_array(), [0.0, -1.0, 0.0]);
    assert_eq!(plane.at.y().as_vec().to_array(), [0.0, 0.0, 1.0]);
}

/// The paths of a curve set of the curves `list`, which `curves` defines, in millimetres.
fn paths(list: &str, curves: &str) -> (Vec<Vec<Stroke>>, Read) {
    let ex = file(
        AP242,
        MM,
        &format!(
            "#100=DRAUGHTING_MODEL('',(#101),#5);\n#101=DRAUGHTING_CALLOUT('c',(#102));\n\
             #102=ANNOTATION_CURVE_OCCURRENCE('c',(),#103);\n#103=GEOMETRIC_CURVE_SET('note',({list}));\n\
             #110=CIRCLE('',#111,2.);\n#111=AXIS2_PLACEMENT_3D('',#112,#113,#114);\n\
             #112=CARTESIAN_POINT('',(10.,0.,0.));\n#113=DIRECTION('',(0.,0.,1.));\n#114=DIRECTION('',(1.,0.,0.));\n\
             #115=CARTESIAN_POINT('',(12.,0.,0.));\n#116=CARTESIAN_POINT('',(10.,2.,0.));\n\
             #117=CARTESIAN_POINT('',(0.,0.,0.));\n#118=LINE('',#117,#119);\n#119=VECTOR('',#114,5.);\n{curves}"
        ),
    );
    let r = read(&ex, &ReadOptions::default());
    let paths = r.callouts[0].drawings[0].paths.clone();
    (paths, r)
}

/// Arcs keep their direction and their extent: a quarter from (12, 0) to (10, 2) with the
/// circle, the other three quarters against it, both by points and by angles; a whole circle.
#[test]
fn arcs_run_from_their_first_trim_to_their_second() {
    let (p, r) = paths(
        "#120,#121,#122,#123,#110,#124",
        "#120=TRIMMED_CURVE('',#110,(#115),(#116),.T.,.CARTESIAN.);\n\
         #121=TRIMMED_CURVE('',#110,(#115),(#116),.F.,.CARTESIAN.);\n\
         #122=TRIMMED_CURVE('',#110,(#116,PARAMETER_VALUE(0.)),(PARAMETER_VALUE(1.5707963267948966)),.T.,.PARAMETER.);\n\
         #123=TRIMMED_CURVE('',#110,(PARAMETER_VALUE(4.71238898038469)),(PARAMETER_VALUE(0.)),.T.,.UNSPECIFIED.);\n\
         #124=TRIMMED_CURVE('',#118,(PARAMETER_VALUE(1.)),(#117),.F.,.PARAMETER.);\n",
    );
    assert!(r.skipped.is_empty(), "{:?}", r.skipped);
    let arc = |k: usize| match &p[k][..] {
        [Stroke::Arc(a)] => *a,
        x => panic!("{x:?}"),
    };
    for (k, sweep, from, mid, to) in [
        (
            0,
            FRAC_PI_2,
            [12.0, 0.0],
            [10.0 + 2f64.sqrt(), 2f64.sqrt()],
            [10.0, 2.0],
        ),
        (
            1,
            1.5 * PI,
            [12.0, 0.0],
            [10.0 - 2f64.sqrt(), -(2f64.sqrt())],
            [10.0, 2.0],
        ),
        (
            2,
            FRAC_PI_2,
            [12.0, 0.0],
            [10.0 + 2f64.sqrt(), 2f64.sqrt()],
            [10.0, 2.0],
        ),
        (
            3,
            FRAC_PI_2,
            [10.0, -2.0],
            [10.0 + 2f64.sqrt(), -(2f64.sqrt())],
            [12.0, 0.0],
        ),
        (4, TAU, [12.0, 0.0], [8.0, 0.0], [12.0, 0.0]),
    ] {
        let a = arc(k);
        assert!((a.sweep - sweep).abs() < 1e-12, "{k} {a:?}");
        for (t, want) in [(0.0, from), (0.5, mid), (1.0, to)] {
            near(a.point(t), [want[0], want[1], 0.0]);
        }
        assert!((p[k][0].length() - 2.0 * sweep).abs() < 1e-11);
    }
    let [Stroke::Line(l)] = &p[5][..] else {
        panic!()
    };
    near(l[0], [5.0, 0.0, 0.0]);
    near(l[1], [0.0, 0.0, 0.0]);
}

/// A composite curve is one path of its segments, each in its sense; one inside another turned
/// round runs back to front.
#[test]
fn a_composite_curve_is_one_path_in_its_sense() {
    let (p, r) = paths(
        "#130,#140",
        "#120=TRIMMED_CURVE('',#110,(#115),(#116),.T.,.CARTESIAN.);\n#121=POLYLINE('',(#117,#115));\n\
         #130=COMPOSITE_CURVE('',(#131,#132),.F.);\n\
         #131=COMPOSITE_CURVE_SEGMENT(.CONTINUOUS.,.T.,#121);\n#132=COMPOSITE_CURVE_SEGMENT(.DISCONTINUOUS.,.T.,#120);\n\
         #140=COMPOSITE_CURVE('',(#141),.F.);\n#141=COMPOSITE_CURVE_SEGMENT(.DISCONTINUOUS.,.F.,#130);\n",
    );
    assert!(r.skipped.is_empty(), "{:?}", r.skipped);
    let ends = |s: &Stroke| match s {
        Stroke::Line(l) => (l[0], l[l.len() - 1]),
        Stroke::Arc(a) => (a.point(0.0), a.point(1.0)),
    };
    let (first, second) = (ends(&p[0][0]), ends(&p[0][1]));
    near(first.0, [0.0, 0.0, 0.0]);
    near(first.1, [12.0, 0.0, 0.0]);
    near(second.0, [12.0, 0.0, 0.0]);
    near(second.1, [10.0, 2.0, 0.0]);
    let (first, second) = (ends(&p[1][0]), ends(&p[1][1]));
    near(first.0, [10.0, 2.0, 0.0]);
    near(first.1, [12.0, 0.0, 0.0]);
    near(second.0, [12.0, 0.0, 0.0]);
    near(second.1, [0.0, 0.0, 0.0]);
}

/// A tessellated drawing in inches: a strip of 3-4-5 lines, a strip of triangles that is a
/// 3 x 4 rectangle with a jump of no area in it, moved with their set to stand on the
/// x-z plane at y = 10; and a triangle in a set inside the set.
#[test]
fn a_tessellated_drawing_is_where_it_is_repositioned_to() {
    let ex = file(
        AP242,
        INCH,
        "#100=DRAUGHTING_MODEL('',(#101),#5);\n#101=DRAUGHTING_CALLOUT('c',(#102));\n\
         #102=TESSELLATED_ANNOTATION_OCCURRENCE('c',(),#103);\n\
         #103=(GEOMETRIC_REPRESENTATION_ITEM()REPOSITIONED_TESSELLATED_ITEM(#104)REPRESENTATION_ITEM('position')\
         TESSELLATED_GEOMETRIC_SET((#110,#111,#112))TESSELLATED_ITEM());\n\
         #104=AXIS2_PLACEMENT_3D('',#105,#106,#107);\n#105=CARTESIAN_POINT('',(0.,10.,0.));\n\
         #106=DIRECTION('',(0.,-1.,0.));\n#107=DIRECTION('',(1.,0.,0.));\n\
         #108=COORDINATES_LIST('',5,((0.,0.,0.),(3.,0.,0.),(0.,4.,0.),(3.,4.,0.),(9.,9.,9.)));\n\
         #110=TESSELLATED_CURVE_SET('',#108,((1,2,3),(4,3)));\n\
         #111=COMPLEX_TRIANGULATED_SURFACE_SET('',#108,5,(),(),((1,2,3,3,2,4)),());\n\
         #112=TESSELLATED_GEOMETRIC_SET('',(#113));\n\
         #113=TRIANGULATED_SURFACE_SET('',#108,4,(),(1,2,4,3),((1,2,3)));\n",
    );
    let r = read(&ex, &ReadOptions::default());
    assert!(r.skipped.is_empty(), "{:?}", r.skipped);
    let d = &r.callouts[0].drawings[0];
    assert_eq!(d.presents, "position");
    assert_eq!(d.paths.len(), 2);
    assert!((d.length() - 25.4 * (3.0 + 5.0 + 3.0)).abs() < 1e-12);
    let Stroke::Line(l) = &d.paths[0][0] else {
        panic!()
    };
    near(l[2], [0.0, 254.0, 101.6]);
    // Two triangles of the strip (its two of no area left out) and the one listed: 12 + 6.
    assert_eq!(d.triangles.triangles.len(), 3);
    assert!((d.triangles.area() - 25.4 * 25.4 * 18.0).abs() < 1e-9);
    // The strip uses four points and the listed triangle three.
    assert_eq!(d.triangles.points.len(), 7);
    assert!(
        d.triangles
            .points
            .iter()
            .all(|p| (p.y - 254.0).abs() < 1e-12)
    );
}

/// What an annotation is not drawn with is listed with its type, and the rest of the set is
/// read.
#[test]
fn a_curve_that_is_not_read_leaves_the_others() {
    let (p, r) = paths(
        "#120,#121,#999",
        "#120=ELLIPSE('',#111,3.,2.);\n#121=POLYLINE('',(#117,#115));\n",
    );
    assert_eq!(p.len(), 1);
    assert_eq!(
        why(&r),
        [(120, &Skip::Curve("ELLIPSE".into())), (999, &Skip::Broken)]
    );
}

/// Every end a link can have, the items of its aspects, and a relation that shows both ways.
#[test]
fn links_say_what_a_callout_is_about() {
    let ex = file(
        AP242,
        MM,
        "#100=(CHARACTERIZED_OBJECT(*,*)CHARACTERIZED_REPRESENTATION()DRAUGHTING_MODEL()REPRESENTATION('all',(#101,#103),#5));\n\
         #101=DRAUGHTING_CALLOUT('a',(#102));\n#102=ANNOTATION_CURVE_OCCURRENCE('a',(),#105);\n\
         #103=DRAUGHTING_CALLOUT('b',(#104));\n#104=ANNOTATION_CURVE_OCCURRENCE('b',(),#105);\n\
         #105=GEOMETRIC_CURVE_SET('position',(#106));\n#106=POLYLINE('',(#107,#108));\n\
         #107=CARTESIAN_POINT('',(0.,0.,0.));\n#108=CARTESIAN_POINT('',(1.,0.,0.));\n\
         #109=DRAUGHTING_CALLOUT_RELATIONSHIP('','',#101,#103);\n\
         #110=DATUM_FEATURE('',$,#13,.T.);\n#111=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#110,#20,#21);\n\
         #112=SHAPE_ASPECT('',$,#13,.T.);\n#113=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#112,#20,#22);\n\
         #114=DIMENSIONAL_SIZE(#112,'diameter');\n#115=DIMENSIONAL_LOCATION('linear distance','',#110,#112);\n\
         #116=(GEOMETRIC_TOLERANCE('','',$,#114)GEOMETRIC_TOLERANCE_WITH_DATUM_REFERENCE(())POSITION_TOLERANCE());\n\
         #117=PROPERTY_DEFINITION('semantic text','',#112);\n#118=SHAPE_ASPECT('',$,#13,.T.);\n\
         #119=COMPONENT_PATH_SHAPE_ASPECT('',$,#13,.T.,#120,#112);\n\
         #120=NEXT_ASSEMBLY_USAGE_OCCURRENCE('','','',#12,#12,$);\n\
         #201=DRAUGHTING_MODEL_ITEM_ASSOCIATION('','',#110,#100,#101);\n\
         #202=DRAUGHTING_MODEL_ITEM_ASSOCIATION('','',#112,#100,#101);\n\
         #203=DRAUGHTING_MODEL_ITEM_ASSOCIATION('','',#114,#100,#101);\n\
         #204=DRAUGHTING_MODEL_ITEM_ASSOCIATION('','',#115,#100,#101);\n\
         #205=DRAUGHTING_MODEL_ITEM_ASSOCIATION('','',#116,#100,#102);\n\
         #206=DRAUGHTING_MODEL_ITEM_ASSOCIATION('','',#117,#100,#101);\n\
         #207=DRAUGHTING_MODEL_ITEM_ASSOCIATION('','',#13,#100,#101);\n\
         #208=DRAUGHTING_MODEL_ITEM_ASSOCIATION('','',#118,#100,#101);\n\
         #209=DRAUGHTING_MODEL_ITEM_ASSOCIATION('','',#119,#100,#101);\n\
         #210=DRAUGHTING_MODEL_ITEM_ASSOCIATION('','',#110,#100,#21);\n\
         #211=INVISIBILITY((#104));\n",
    );
    let r = read(&ex, &ReadOptions::default());
    let c = r.callout(101).unwrap();
    assert_eq!(
        c.links
            .iter()
            .map(|l| (l.definition, l.to))
            .collect::<Vec<_>>(),
        [
            (110, LinkTo::Datum),
            (112, LinkTo::Geometry),
            (114, LinkTo::Dimension),
            (115, LinkTo::Dimension),
            (116, LinkTo::Tolerance),
            (117, LinkTo::Property),
            (13, LinkTo::Part),
            (118, LinkTo::Geometry),
            (119, LinkTo::Component { aspect: 112 }),
        ]
    );
    assert_eq!(why(&r), [(210, &Skip::NoCallout), (118, &Skip::NoItems)]);
    assert_eq!(
        r.aspects,
        BTreeMap::from([
            (110, vec![FileItem::Face(21)]),
            (112, vec![FileItem::Face(22)])
        ])
    );
    assert_eq!(
        (c.shape, c.hidden, &c.related[..]),
        (Some(13), false, &[103][..])
    );
    let b = r.callout(103).unwrap();
    assert_eq!(
        (b.shape, b.hidden, &b.related[..]),
        (Some(13), true, &[101][..])
    );
    assert_eq!(b.models, [100]);
}

/// A placeholder with everything edition 3 gives it, in inches, beside the drawing of the same
/// callout; its link names it.
#[test]
fn a_placeholder_says_where_and_what_its_annotation_is() {
    let ex = file(
        AP242,
        INCH,
        "#100=DRAUGHTING_MODEL('',(#101),#5);\n#101=DRAUGHTING_CALLOUT('Pos.1',(#102,#130));\n\
         #102=ANNOTATION_PLACEHOLDER_OCCURRENCE_WITH_LEADER_LINE('Pos.1',(),#103,.GPS_DATA.,0.5,(#110,#111,#112,#113));\n\
         #103=GEOMETRIC_SET('position',(#104,#106,#108));\n#104=AXIS2_PLACEMENT_3D('',#105,$,$);\n\
         #105=CARTESIAN_POINT('',(1.,2.,3.));\n#106=PLANAR_BOX('',2.,0.5,#107);\n\
         #107=AXIS2_PLACEMENT_3D('',#108,$,$);\n#108=CARTESIAN_POINT('',(1.,1.75,3.));\n\
         #110=ANNOTATION_TO_MODEL_LEADER_LINE('',(#120,#121));\n#111=ANNOTATION_TO_ANNOTATION_LEADER_LINE('',(#122,#123));\n\
         #112=AUXILIARY_LEADER_LINE('',(#124,#125),#110);\n#113=ANNOTATION_TO_MODEL_LEADER_LINE('',());\n\
         #120=APLL_POINT('',(0.,0.,0.),.NONE.);\n#121=APLL_POINT_WITH_SURFACE('',(0.,0.,1.),.POSITIVE_ARROWHEAD.,#21);\n\
         #122=APLL_POINT('',(0.,0.,0.),.INTERNAL_PAIR_FORWARD_ARROWHEAD.);\n#123=APLL_POINT('',(0.,1.,0.),.INTERNAL_PAIR_REVERSE_ARROWHEAD.);\n\
         #124=APLL_POINT('',(0.,0.,0.),.CIRCLE.);\n#125=APLL_POINT_WITH_SURFACE('',(0.,0.,1.),.TRIANGLE.,#22);\n\
         #130=ANNOTATION_CURVE_OCCURRENCE('Pos.1',(),#131);\n#131=POLYLINE('',(#105,#108));\n\
         #140=DATUM_FEATURE('',$,#13,.T.);\n#141=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#140,#20,#21);\n\
         #142=DRAUGHTING_MODEL_ITEM_ASSOCIATION_WITH_PLACEHOLDER('','',#140,#100,#101,#102);\n",
    );
    let r = read(&ex, &ReadOptions::default());
    assert_eq!(why(&r), [(113, &Skip::Broken)]);
    let c = &r.callouts[0];
    assert_eq!(c.links[0].placeholder, Some(102));
    assert_eq!(c.drawings.len(), 1);
    let p = &c.placeholders[0];
    assert_eq!(
        (p.entity, p.presents.as_str(), p.role),
        (102, "position", Role::Gps)
    );
    assert!((p.line_spacing.unwrap() - 12.7).abs() < 1e-14);
    near(p.at.origin(), [25.4, 50.8, 76.2]);
    let e = p.extent.unwrap();
    near(e.at.origin(), [25.4, 44.45, 76.2]);
    assert!((e.size[0] - 50.8).abs() < 1e-12 && (e.size[1] - 12.7).abs() < 1e-12);
    near(p.points[0], [25.4, 44.45, 76.2]);
    let lines: Vec<_> = p
        .leaders
        .iter()
        .map(|l| {
            (
                l.entity,
                l.end,
                l.points
                    .iter()
                    .map(|p| (p.symbol, p.face))
                    .collect::<Vec<_>>(),
            )
        })
        .collect();
    assert_eq!(
        lines,
        [
            (
                110,
                LeaderEnd::Model,
                vec![(Symbol::None, None), (Symbol::Arrow, Some(21))]
            ),
            (
                111,
                LeaderEnd::Annotation,
                vec![(Symbol::PairForward, None), (Symbol::PairReverse, None)]
            ),
            (
                112,
                LeaderEnd::Auxiliary(110),
                vec![(Symbol::Circle, None), (Symbol::Triangle, Some(22))]
            ),
        ]
    );
    near(p.leaders[0].points[1].at, [0.0, 0.0, 25.4]);
}

/// A representation with no units is not guessed at: the callout is there with nothing drawn,
/// unless the caller states the units.
#[test]
fn a_callout_without_units_draws_nothing_unless_they_are_assumed() {
    let entities = "#100=DRAUGHTING_MODEL('',(#101),$);\n#101=DRAUGHTING_CALLOUT('c',(#102));\n\
         #102=ANNOTATION_CURVE_OCCURRENCE('c',(),#103);\n#103=POLYLINE('',(#104,#105));\n\
         #104=CARTESIAN_POINT('',(0.,0.,0.));\n#105=CARTESIAN_POINT('',(4.,0.,0.));\n";
    let ex = file(AP242, MM, entities);
    let r = read(&ex, &ReadOptions::default());
    assert!(
        matches!(why(&r)[..], [(101, Skip::Units(_))]),
        "{:?}",
        r.skipped
    );
    assert!(r.callouts[0].drawings.is_empty());
    let units = scx_p21::units::Units {
        len: 10.0,
        ang: 1.0,
    };
    let r = read(&ex, &ReadOptions::default().assuming_units(units));
    assert!(r.skipped.is_empty());
    assert!((r.callouts[0].drawings[0].length() - 40.0).abs() < 1e-12);
}

/// The drawing a callout has, for the modules here.
/// The coordinates of a tessellated drawing are plain numbers in the unit of the
/// `TESSELLATED_SHAPE_REPRESENTATION` that lists it (RP 4.1 §8.2), here inches, and not of the
/// model that shows it; a polyline beside it is in the model's.
#[test]
fn a_tessellated_drawing_has_the_unit_of_its_own_representation() {
    for listed in ["#102", "#103"] {
        let ex = file(
            AP242,
            MM,
            &format!(
                "#90=( GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNIT_ASSIGNED_CONTEXT((#91,#2)) \
                 REPRESENTATION_CONTEXT('','') );\n\
                 #91=( CONVERSION_BASED_UNIT('INCH',#92) LENGTH_UNIT() NAMED_UNIT(*) );\n\
                 #92=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#93);\n\
                 #93=( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.) );\n\
                 #99=TESSELLATED_SHAPE_REPRESENTATION('',({listed}),#90);\n\
                 #100=DRAUGHTING_MODEL('',(#101),#5);\n#101=DRAUGHTING_CALLOUT('c',(#102,#110));\n\
                 #102=TESSELLATED_ANNOTATION_OCCURRENCE('c',(),#103);\n\
                 #103=TESSELLATED_GEOMETRIC_SET('note',(#104));\n\
                 #104=TESSELLATED_CURVE_SET('',#105,((1,2)));\n\
                 #105=COORDINATES_LIST('',2,((0.,0.,0.),(3.,0.,0.)));\n\
                 #110=ANNOTATION_CURVE_OCCURRENCE('c',(),#111);\n#111=POLYLINE('',(#112,#113));\n\
                 #112=CARTESIAN_POINT('',(0.,0.,0.));\n#113=CARTESIAN_POINT('',(3.,0.,0.));\n"
            ),
        );
        let r = read(&ex, &ReadOptions::default());
        assert!(r.skipped.is_empty(), "{:?}", r.skipped);
        let lengths: Vec<f64> = r.callouts[0].drawings.iter().map(Drawing::length).collect();
        assert!((lengths[0] - 76.2).abs() < 1e-12, "{lengths:?}");
        assert!((lengths[1] - 3.0).abs() < 1e-12, "{lengths:?}");
    }
}

/// A tessellated drawing needs a length unit and no angle unit (Codex on #468): two points 3 in
/// apart, moved by the set's own placement, read where the `TESSELLATED_SHAPE_REPRESENTATION`
/// names inches alone, and where the model itself does. A trimmed circle beside it in the same
/// context needs the angle, and is listed for it with its callout.
#[test]
fn a_tessellated_drawing_needs_no_angle_unit() {
    let inch = "#90=( GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNIT_ASSIGNED_CONTEXT((#91)) \
         REPRESENTATION_CONTEXT('','') );\n\
         #91=( CONVERSION_BASED_UNIT('INCH',#92) LENGTH_UNIT() NAMED_UNIT(*) );\n\
         #92=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#93);\n\
         #93=( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.) );\n";
    let own = "#99=TESSELLATED_SHAPE_REPRESENTATION('',(#102),#90);\n";
    for (listed, context, contents, width) in [
        (own, "#5", "#102", 0.5),
        (own, "$", "#102", 12.7),
        ("", "#90", "#102", 12.7),
        ("", "#90", "#102,#120", 12.7),
    ] {
        let circle = if contents.contains("#120") {
            "#120=ANNOTATION_CURVE_OCCURRENCE('c',(),#121);\n"
        } else {
            ""
        };
        let ex = file(
            AP242,
            MM,
            &format!(
                "{inch}{listed}#100=DRAUGHTING_MODEL('',(#101),{context});\n\
                 #101=DRAUGHTING_CALLOUT('c',({contents}));\n\
                 #102=TESSELLATED_ANNOTATION_OCCURRENCE('c',(#110),#103);\n\
                 #103=( GEOMETRIC_REPRESENTATION_ITEM() REPOSITIONED_TESSELLATED_ITEM(#106) \
                 REPRESENTATION_ITEM('note') TESSELLATED_GEOMETRIC_SET((#104)) TESSELLATED_ITEM() );\n\
                 #104=TESSELLATED_CURVE_SET('',#105,((1,2)));\n\
                 #105=COORDINATES_LIST('',2,((0.,0.,0.),(3.,0.,0.)));\n\
                 #106=AXIS2_PLACEMENT_3D('',#107,$,$);\n#107=CARTESIAN_POINT('',(1.,0.,0.));\n\
                 #110=PRESENTATION_STYLE_ASSIGNMENT((#111));\n\
                 #111=CURVE_STYLE('',$,POSITIVE_LENGTH_MEASURE(0.5),$);\n\
                 {circle}#121=TRIMMED_CURVE('',#122,(PARAMETER_VALUE(0.)),(PARAMETER_VALUE(1.)),.T.,.PARAMETER.);\n\
                 #122=CIRCLE('',#106,1.);\n"
            ),
        );
        let r = read(&ex, &ReadOptions::default());
        let angle = MissingUnits {
            length: false,
            angle: true,
        };
        let missing = Skip::Units(UnitsFault::Missing(angle));
        let want = if contents == "#102" {
            vec![]
        } else {
            vec![(101, &missing)]
        };
        assert_eq!(why(&r), want, "{listed}{context}");
        let [d] = &r.callouts[0].drawings[..] else {
            panic!("{:?}", r.callouts)
        };
        let Stroke::Line(l) = &d.paths[0][0] else {
            panic!()
        };
        near(l[0], [25.4, 0.0, 0.0]);
        near(l[1], [101.6, 0.0, 0.0]);
        assert!((d.look.width.unwrap() - width).abs() < 1e-12);
    }
}

/// Occurrences that are one callout are hidden when all of them are, whichever comes first; a
/// `DRAUGHTING_CALLOUT` hides what it has.
#[test]
fn a_group_is_hidden_when_all_of_it_is() {
    for (hidden, want) in [
        ("#120", [false, false]),
        ("#130", [false, false]),
        ("#120,#130", [true, false]),
        ("#140", [false, true]),
        ("#141", [false, true]),
    ] {
        let ex = file(
            AP242,
            MM,
            &format!(
                "#100=DRAUGHTING_MODEL('',(#120,#130,#140),#5);\n#103=POLYLINE('',(#104,#104));\n\
                 #104=CARTESIAN_POINT('',(0.,0.,0.));\n\
                 #120=ANNOTATION_CURVE_OCCURRENCE('a',(),#103);\n\
                 #130=ANNOTATION_CURVE_OCCURRENCE('a',(),#103);\n\
                 #135=ANNOTATION_OCCURRENCE_RELATIONSHIP('','',#130,#120);\n\
                 #140=DRAUGHTING_CALLOUT('b',(#141));\n#141=ANNOTATION_CURVE_OCCURRENCE('b',(),#103);\n\
                 #150=INVISIBILITY(({hidden}));\n"
            ),
        );
        let r = read(&ex, &ReadOptions::default());
        let got: Vec<_> = r.callouts.iter().map(|c| (c.entity, c.hidden)).collect();
        assert_eq!(got, [(120, want[0]), (140, want[1])], "{hidden}");
    }
}

/// Triangles whose set is a complex instance with its own placement (RP 4.1 §8.2) are read where
/// it puts them: a right triangle of 3 by 4, moved by 10 along x.
#[test]
fn a_repositioned_surface_set_is_read_where_it_is_put() {
    for own in [
        "COMPLEX_TRIANGULATED_SURFACE_SET((),((1,2,3)),())",
        "TRIANGULATED_SURFACE_SET((),((1,2,3)))",
    ] {
        let ex = file(
            AP242,
            MM,
            &format!(
                "#100=DRAUGHTING_MODEL('',(#101),#5);\n#101=DRAUGHTING_CALLOUT('c',(#102));\n\
                 #102=TESSELLATED_ANNOTATION_OCCURRENCE('c',(),#103);\n\
                 #103=TESSELLATED_GEOMETRIC_SET('note',(#104));\n\
                 #104=( {own} GEOMETRIC_REPRESENTATION_ITEM() REPOSITIONED_TESSELLATED_ITEM(#106) \
                 REPRESENTATION_ITEM('') TESSELLATED_ITEM() TESSELLATED_SURFACE_SET(#105,3,()) );\n\
                 #105=COORDINATES_LIST('',3,((0.,0.,0.),(3.,0.,0.),(0.,4.,0.)));\n\
                 #106=AXIS2_PLACEMENT_3D('',#107,$,$);\n#107=CARTESIAN_POINT('',(10.,0.,0.));\n"
            ),
        );
        let r = read(&ex, &ReadOptions::default());
        assert!(r.skipped.is_empty(), "{:?}", r.skipped);
        let t = &r.callouts[0].drawings[0].triangles;
        assert!((t.area() - 6.0).abs() < 1e-12);
        near(t.points[0], [10.0, 0.0, 0.0]);
    }
}

/// The planes of a file of two data sections are in the order of their ids.
#[test]
fn planes_of_several_data_sections_are_in_id_order() {
    let plane = |id: u64| {
        format!(
            "#{id}=ANNOTATION_PLANE('',(),#{},());\n#{}=PLANE('',#9);\n",
            id + 1,
            id + 1
        )
    };
    let whole = file(
        AP242,
        MM,
        "#9=AXIS2_PLACEMENT_3D('',#10,$,$);\n#10=CARTESIAN_POINT('',(0.,0.,0.));\n",
    );
    let text = scx_p21::write(&whole).unwrap();
    let text = text.replacen("DATA;", &format!("DATA('one',('{AP242}'));"), 1);
    let (first, end) = text.split_at(text.rfind("ENDSEC;").unwrap());
    let text = format!(
        "{first}{}#50=DRAUGHTING_MODEL('',(#100,#200,#300),#5);\nENDSEC;\nDATA('two',('{AP242}'));\n{}{}{end}",
        plane(300),
        plane(100),
        plane(200)
    );
    let r = read(
        &scx_p21::parse(&text).unwrap().exchange,
        &ReadOptions::default(),
    );
    assert!(r.skipped.is_empty(), "{:?}", r.skipped);
    let ids: Vec<_> = r.planes.iter().map(|p| p.entity).collect();
    assert_eq!(ids, [100, 200, 300]);
}

/// A callout with no link is the part's whose shape its model maps, itself or through a plain
/// relationship, where two parts share the context; one whose model maps both, or none, is no
/// part's. A link goes before the model.
#[test]
fn an_unlinked_callout_is_the_part_s_its_model_shows() {
    let ex = file(
        AP242,
        MM,
        "#30=PRODUCT_DEFINITION('design','',$,$);\n#31=PRODUCT_DEFINITION_SHAPE('','',#30);\n\
         #32=SHAPE_REPRESENTATION('',(#40),#5);\n#33=SHAPE_DEFINITION_REPRESENTATION(#31,#32);\n\
         #34=SHAPE_REPRESENTATION('',(#40),#5);\n#35=SHAPE_REPRESENTATION_RELATIONSHIP('','',#32,#34);\n\
         #40=AXIS2_PLACEMENT_3D('',#41,$,$);\n#41=CARTESIAN_POINT('',(0.,0.,0.));\n\
         #42=REPRESENTATION_MAP(#40,#20);\n#43=MAPPED_ITEM('',#42,#40);\n\
         #44=REPRESENTATION_MAP(#40,#34);\n#45=MAPPED_ITEM('',#44,#40);\n#46=STYLED_ITEM('',(),#45);\n\
         #100=DRAUGHTING_MODEL('',(#43,#101),#5);\n#101=DRAUGHTING_CALLOUT('one',());\n\
         #110=DRAUGHTING_MODEL('',(#46,#111),#5);\n#111=DRAUGHTING_CALLOUT('two',());\n\
         #120=DRAUGHTING_MODEL('',(#43,#45,#121),#5);\n#121=DRAUGHTING_CALLOUT('both',());\n\
         #130=DRAUGHTING_MODEL('',(#131),#5);\n#131=DRAUGHTING_CALLOUT('none',());\n\
         #140=DRAUGHTING_MODEL('',(#43,#141),#5);\n#141=DRAUGHTING_CALLOUT('linked',());\n\
         #142=DRAUGHTING_MODEL_ITEM_ASSOCIATION('','',#31,#140,#141);\n",
    );
    let r = read(&ex, &ReadOptions::default());
    assert!(r.skipped.is_empty(), "{:?}", r.skipped);
    let shapes: Vec<_> = r.callouts.iter().map(|c| c.shape).collect();
    assert_eq!(shapes, [Some(13), Some(31), None, None, Some(31)]);
}

/// A link and a placeholder written as complex instances read as simple ones do.
#[test]
fn complex_links_and_placeholders_read() {
    let ex = file(
        AP242,
        MM,
        "#100=DRAUGHTING_MODEL('',(#101),#5);\n#101=DRAUGHTING_CALLOUT('c',(#102));\n\
         #102=( ANNOTATION_OCCURRENCE() ANNOTATION_PLACEHOLDER_OCCURRENCE(.GPS_DATA.,2.) \
         ANNOTATION_PLACEHOLDER_OCCURRENCE_WITH_LEADER_LINE((#106)) \
         GEOMETRIC_REPRESENTATION_ITEM() REPRESENTATION_ITEM('c') STYLED_ITEM((),#103) );\n\
         #103=( GEOMETRIC_REPRESENTATION_ITEM() GEOMETRIC_SET((#104)) REPRESENTATION_ITEM('note') );\n\
         #104=AXIS2_PLACEMENT_3D('',#105,$,$);\n#105=CARTESIAN_POINT('',(1.,2.,3.));\n\
         #106=ANNOTATION_TO_MODEL_LEADER_LINE('',(#107));\n#107=APLL_POINT('',(0.,0.,0.),.DOT.);\n\
         #108=( DRAUGHTING_MODEL_ITEM_ASSOCIATION() \
         DRAUGHTING_MODEL_ITEM_ASSOCIATION_WITH_PLACEHOLDER(#102) \
         ITEM_IDENTIFIED_REPRESENTATION_USAGE('','',#13,#100,#101) );\n",
    );
    let r = read(&ex, &ReadOptions::default());
    assert!(r.skipped.is_empty(), "{:?}", r.skipped);
    let c = &r.callouts[0];
    let p = &c.placeholders[0];
    assert_eq!((p.presents.as_str(), p.line_spacing), ("note", Some(2.0)));
    near(p.at.origin(), [1.0, 2.0, 3.0]);
    assert_eq!(p.leaders.len(), 1);
    let link = c.links[0];
    assert_eq!(
        (link.to, link.definition, link.placeholder),
        (LinkTo::Part, 13, Some(102))
    );
}

fn drawn(c: &Callout) -> bool {
    !c.drawings.is_empty()
}

fn str_at(e: &scx_p21::Instance, k: usize) -> &str {
    e.params().get(k).and_then(Param::as_str).unwrap_or("")
}

/// The bound the hostile files run into.
const POINTS: usize = MAX_POINTS;
