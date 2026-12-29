// Written for solidcorex. Apache-2.0.
//! The saved views of a file (`scx_step::views`): the camera, the section, what a view shows and
//! what the file states of it. Expected values follow from the numbers in the small files
//! written here, from a box cut in two, and from what the NIST PMI files state of themselves.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use std::fmt::Write as _;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::Stop;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_p21::Exchange;
use scx_step::callouts::{self, Callout, Shows};
use scx_step::views::counts::{Count, Mismatch, On};
use scx_step::views::{
    MAX_ENTRIES, MAX_SECTION_PARTS, Projection, Section, Setup, Skip, Skipped, Views, counts, read,
};
use scx_step::write::{Body, WriteOptions, write_bodies};
use scx_step::{ReadOptions, import};

#[path = "views/corpus.rs"]
mod corpus;
#[path = "callouts/files.rs"]
mod files;
#[path = "views/shown.rs"]
mod shown;

/// Runs `f` with a context in the default document.
fn run<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// A block from the corner `o`.
fn block(o: [f64; 3], size: [f64; 3]) -> Brep {
    let at = Frame::new(Point3::from_array(o), Vec3::Z, Vec3::X).unwrap();
    let doc = Document::default();
    scx_make::block(&at, size.map(Length::from_mm), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// The volume and the centroid of `b`.
fn measure(b: &Brep) -> (f64, Point3) {
    run(|cx| {
        let spec = MassSpec::new(RelAccuracy::new(1e-9).unwrap()).with_about(Point3::ORIGIN);
        let m = mass(b, &spec, cx.scratch, &mut cx.budget(), cx.stop).unwrap();
        (m.volume, (m.first / m.volume).to_point())
    })
}

/// The views of `ex` and its callouts.
fn views(ex: &Exchange) -> (callouts::Read, Views) {
    let opts = ReadOptions::default();
    let drawn = callouts::read(ex, &opts);
    let v = read(ex, &opts, &drawn);
    (drawn, v)
}

/// The parsed file `text` with `entities` at the end of its data.
fn with(text: &str, entities: &str) -> Exchange {
    let end = text.rfind("ENDSEC;").unwrap();
    let text = format!("{}{entities}{}", &text[..end], &text[end..]);
    scx_p21::parse(&text).unwrap().exchange
}

/// A file with the box from the origin to (10, 20, 30), as this crate writes it, and a view
/// of it with the section `clip` (`#5000` and what it needs, from `#5000` on; empty for none).
fn boxed_view(clip: &str) -> Exchange {
    let b = block([0.0; 3], [10.0, 20.0, 30.0]);
    let w = run(|cx| write_bodies("box", &[Body::new("box", &b)], &WriteOptions::default(), cx))
        .unwrap();
    let file = w.into_parts().0;
    let id = |name: &str| {
        file.exchange
            .instances()
            .find(|(_, e)| e.has(name))
            .unwrap()
            .0
    };
    let context = id("GEOMETRIC_REPRESENTATION_CONTEXT");
    let brep = id("ADVANCED_BREP_SHAPE_REPRESENTATION");
    let camera = if clip.is_empty() {
        "CAMERA_MODEL_D3('cut',#4010,#4020)"
    } else {
        "CAMERA_MODEL_D3_MULTI_CLIPPING('cut',#4010,#4020,(#5000))"
    };
    with(
        &file.text,
        &format!(
            "#4000=DRAUGHTING_MODEL('what',(#4001,#4002),#{context});\n#4001={camera};\n\
             #4002=MAPPED_ITEM('',#4003,#4005);\n#4003=REPRESENTATION_MAP(#4005,#{brep});\n\
             #4005=AXIS2_PLACEMENT_3D('',#4006,$,$);\n#4006=CARTESIAN_POINT('',(0.,0.,0.));\n\
             #4010=AXIS2_PLACEMENT_3D('',#4011,#4012,#4013);\n#4011=CARTESIAN_POINT('',(5.,10.,130.));\n\
             #4012=DIRECTION('',(0.,0.,-1.));\n#4013=DIRECTION('',(-1.,0.,0.));\n\
             #4020=VIEW_VOLUME(.PARALLEL.,#4006,100.,0.,.F.,0.,.F.,.F.,#4021);\n\
             #4021=PLANAR_BOX('',40.,30.,#4022);\n#4022=AXIS2_PLACEMENT_3D('',#4023,$,$);\n\
             #4023=CARTESIAN_POINT('',(-20.,-15.,100.));\n#4030=MODEL_GEOMETRIC_VIEW('Section A-A','',#4001,#4000);\n\
             {clip}"
        ),
    )
}

/// The plane x = `x` as `#id`, its normal along x or, with `back`, against it.
fn plane(id: u64, x: f64, back: bool) -> String {
    let z = if back { "-1." } else { "1." };
    format!(
        "#{id}=PLANE('',#{});\n#{}=AXIS2_PLACEMENT_3D('',#{},#{},#{});\n\
         #{}=CARTESIAN_POINT('',({x:?},0.,0.));\n#{}=DIRECTION('',({z},0.,0.));\n#{}=DIRECTION('',(0.,1.,0.));\n",
        id + 1,
        id + 1,
        id + 2,
        id + 3,
        id + 4,
        id + 2,
        id + 3,
        id + 4
    )
}

/// The half box: a section at x = 4 whose normal points along x leaves the side from 4 to 10,
/// and one whose normal points back leaves the side from 0 to 4 (§9.4.3: "the contents of the
/// negative half spaces will be removed"). The box is the one the file has, cut in two there.
#[test]
fn a_section_leaves_the_side_its_normal_points_to() {
    for (back, volume, centre) in [(false, 3600.0, 7.0), (true, 2400.0, 2.0)] {
        let ex = boxed_view(&plane(5000, 4.0, back));
        let (_, v) = views(&ex);
        assert!(v.skipped.is_empty(), "{:?}", v.skipped);
        let view = &v.views[0];
        assert!(matches!(view.section, Some(Section::Plane(_))));
        let imported = run(|cx| import(&ex, &ReadOptions::default(), cx)).unwrap();
        let whole = &imported.built[0].body;
        let below = block([-1.0, -1.0, -1.0], [5.0, 22.0, 32.0]);
        let halves = [BooleanOp::Subtract, BooleanOp::Intersect]
            .map(|op| run(|cx| boolean(whole, &below, op, cx)).unwrap().body);
        let kept: Vec<_> = halves.iter().filter(|h| view.keeps(measure(h).1)).collect();
        assert_eq!(kept.len(), 1);
        let (got, c) = measure(kept[0]);
        assert!((got - volume).abs() < 1e-6, "{got}");
        assert!((c.x - centre).abs() < 1e-9, "{c:?}");
        // The half that stays does so whole: each of its vertices, those on the plane too.
        assert!(kept[0].vertices().all(|x| view.keeps(x.point())));
    }
}

/// The issue's box (#426): from x = -10 to 10, cut by x = 0 with the normal along x, half of the
/// volume stays, and what is left goes from x = 0 to 10.
#[test]
fn a_box_cut_at_nought_keeps_the_half_with_positive_x() {
    let (_, v) = views(&boxed_view(&plane(5000, 0.0, false)));
    let whole = block([-10.0, 0.0, 0.0], [20.0, 20.0, 30.0]);
    let below = block([-11.0, -1.0, -1.0], [11.0, 22.0, 32.0]);
    let halves = [BooleanOp::Subtract, BooleanOp::Intersect]
        .map(|op| run(|cx| boolean(&whole, &below, op, cx)).unwrap().body);
    let kept: Vec<_> = halves
        .iter()
        .filter(|h| v.views[0].keeps(measure(h).1))
        .collect();
    assert_eq!(kept.len(), 1);
    let share = measure(kept[0]).0 / measure(&whole).0;
    assert!((share - 0.5).abs() < 1e-9, "{share}");
    let corners: Vec<[f64; 3]> = kept[0].vertices().map(|x| x.point().to_array()).collect();
    for (k, (low, high)) in [(0.0, 10.0), (0.0, 20.0), (0.0, 30.0)]
        .into_iter()
        .enumerate()
    {
        let of = || corners.iter().map(|c| c[k]);
        assert!((of().fold(f64::INFINITY, f64::min) - low).abs() < 1e-9);
        assert!((of().fold(f64::NEG_INFINITY, f64::max) - high).abs() < 1e-9);
    }
}

/// Whether a point stays, by the sides of the planes at x, y and z it is on.
type Rule = fn(bool, bool, bool) -> bool;

/// The cases of Figure 104: one plane, a union, an intersection, and the step, an intersection
/// of a plane with a union. Planes x >= 4, y >= 6 and z >= 8 as sides of space.
#[test]
fn unions_and_intersections_of_planes_leave_what_they_say() {
    let at = |id: u64, n: &str, p: &str| {
        format!(
            "#{id}=PLANE('',#{});\n#{}=AXIS2_PLACEMENT_3D('',#{},#{},$);\n#{}=CARTESIAN_POINT('',({p}));\n#{}=DIRECTION('',({n}));\n",
            id + 1,
            id + 1,
            id + 2,
            id + 3,
            id + 2,
            id + 3
        )
    };
    let planes = at(5100, "1.,0.,0.", "4.,0.,0.")
        + &at(5200, "0.,1.,0.", "0.,6.,0.")
        + &at(5300, "0.,0.,1.", "0.,0.,8.");
    let cases: [(&str, Rule); 4] = [
        (
            "#5000=CAMERA_MODEL_D3_MULTI_CLIPPING_UNION('',(#5100,#5200));",
            |x, y, _| x || y,
        ),
        (
            "#5000=CAMERA_MODEL_D3_MULTI_CLIPPING_UNION('',(#5001,#5300));\n\
          #5001=CAMERA_MODEL_D3_MULTI_CLIPPING_INTERSECTION('',(#5100,#5200));",
            |x, y, z| x && y || z,
        ),
        (
            "#5000=CAMERA_MODEL_D3_MULTI_CLIPPING_INTERSECTION('',(#5100,#5300));",
            |x, _, z| x && z,
        ),
        (
            "#5000=CAMERA_MODEL_D3_MULTI_CLIPPING_INTERSECTION('',(#5001,#5300));\n\
          #5001=CAMERA_MODEL_D3_MULTI_CLIPPING_UNION('',(#5100,#5200));",
            |x, y, z| (x || y) && z,
        ),
    ];
    for (clip, rule) in cases {
        let ex = boxed_view(&format!("{clip}\n{planes}"));
        let (_, v) = views(&ex);
        assert!(v.skipped.is_empty(), "{clip} {:?}", v.skipped);
        for k in 0..8 {
            let [x, y, z] = [1, 2, 4].map(|bit| k & bit != 0);
            let side = |on: bool, at: f64| if on { at + 1.0 } else { at - 1.0 };
            let p = Point3::new(side(x, 4.0), side(y, 6.0), side(z, 8.0));
            assert_eq!(v.views[0].keeps(p), rule(x, y, z), "{clip} {p:?}");
        }
    }
    // Several elements of the camera itself are all to hold.
    let text = format!("#5000=CARTESIAN_POINT('',(0.,0.,0.));\n{planes}");
    let ex = boxed_view(&text);
    let edited = scx_p21::write(&ex)
        .unwrap()
        .replace("(#5000)", "(#5100,#5200)");
    let (_, v) = views(&scx_p21::parse(&edited).unwrap().exchange);
    assert!(matches!(&v.views[0].section, Some(Section::Intersection(s)) if s.len() == 2));
}

/// The camera as the practice sets it up, looking down on the box from 100 mm above its top:
/// the eye, the directions on the screen, the target, the window and the scale R / D.
#[test]
fn a_camera_says_what_is_seen_from_where() {
    let (_, v) = views(&boxed_view(""));
    let view = &v.views[0];
    assert_eq!(
        (view.name.as_str(), view.entity, view.camera, view.model),
        ("Section A-A", Some(4030), 4001, 4000)
    );
    assert!(!view.default && view.section.is_none() && view.keeps(Point3::ORIGIN));
    let c = view.at;
    assert_eq!(
        (c.setup, c.projection),
        (Setup::Practice, Projection::Parallel)
    );
    assert_eq!((c.front, c.back, c.sides), (None, None, false));
    assert_eq!(c.looks().to_array(), [0.0, 0.0, -1.0]);
    // Seen from above with y up, x is to the right.
    assert_eq!(c.up().to_array(), [0.0, 1.0, 0.0]);
    assert!((c.right() - Vec3::X).length() < 1e-15);
    assert!(c.target().distance(Point3::new(5.0, 10.0, 30.0)) < 1e-12);
    assert_eq!(
        (c.window.corner, c.window.size),
        ([-20.0, -15.0], [40.0, 30.0])
    );
    // The circle round a 40 x 30 window has radius 25.
    assert!((c.scale().unwrap() - 0.25).abs() < 1e-15);
    let m = v.model(4000).unwrap();
    assert_eq!(m.representations.len(), 1);
    assert!(m.shape.is_some() && !m.global && m.callouts.is_empty());
}

/// A file of the entities given and a part #13, in millimetres (context #5).
fn file(entities: &str) -> Exchange {
    let text = format!(
        "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\nFILE_NAME('t','',(''),(''),'','','');\n\
         FILE_SCHEMA(('AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF'));\nENDSEC;\nDATA;\n\
         #1=( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.) );\n#2=( NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.) );\n\
         #5=( GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNIT_ASSIGNED_CONTEXT((#1,#2)) REPRESENTATION_CONTEXT('','3D') );\n\
         #12=PRODUCT_DEFINITION('design','',$,$);\n#13=PRODUCT_DEFINITION_SHAPE('','',#12);\n\
         #14=SHAPE_REPRESENTATION('',(#20),#5);\n#15=SHAPE_DEFINITION_REPRESENTATION(#13,#14);\n\
         #20=AXIS2_PLACEMENT_3D('',#21,$,$);\n#21=CARTESIAN_POINT('',(0.,0.,0.));\n\
         #22=VIEW_VOLUME(.CENTRAL.,#21,10.,1.,.T.,99.,.T.,.T.,#23);\n#23=PLANAR_BOX('',6.,8.,#20);\n\
         #24=VIEW_VOLUME(.PARALLEL.,#25,0.,50.,.F.,-50.,.F.,.F.,#23);\n#25=CARTESIAN_POINT('',(0.,0.,7.));\n\
         {entities}ENDSEC;\nEND-ISO-10303-21;\n"
    );
    scx_p21::parse(&text).unwrap().exchange
}

/// What each of the callouts of the test below is drawn with: nothing much.
fn callout(id: u64, presents: &str) -> String {
    format!(
        "#{id}=DRAUGHTING_CALLOUT('c{id}',(#{}));\n#{}=ANNOTATION_CURVE_OCCURRENCE('',(),#{});\n\
         #{}=GEOMETRIC_CURVE_SET('{presents}',(#{}));\n#{}=POLYLINE('',(#21,#25));\n",
        id + 1,
        id + 1,
        id + 2,
        id + 2,
        id + 3,
        id + 3
    )
}

/// Two cameras of one model, a view without a name of its own, one that is the default, a camera
/// in the older setup, a component hidden in one view, the global model, and a set of
/// callouts with no camera. The figures the file states are checked: those that are right are
/// silent.
#[test]
fn views_models_and_their_figures() {
    let ex = file(
        &(callout(100, "flatness")
            + &callout(110, "datum")
            + &callout(120, "linear dimension")
            + &callout(130, "note")
            + "#200=(CHARACTERIZED_OBJECT(*,*)CHARACTERIZED_REPRESENTATION()DRAUGHTING_MODEL()REPRESENTATION('A',(#201,#202,#100,#110,#210,#212),#5));\n\
           #201=CAMERA_MODEL_D3('front',#20,#22);\n#202=CAMERA_MODEL_D3('back',#20,#22);\n\
           #203=MODEL_GEOMETRIC_VIEW('',$,#201,#200);\n#204=DEFAULT_MODEL_GEOMETRIC_VIEW('Start',$,#202,#200,'Start',$,#13,*);\n\
           #210=CONTEXT_DEPENDENT_OVER_RIDING_STYLED_ITEM('',(#211),#14,$,(#216,#217));\n\
           #211=PRESENTATION_STYLE_ASSIGNMENT((NULL_STYLE(.NULL.)));\n\
           #212=CONTEXT_DEPENDENT_OVER_RIDING_STYLED_ITEM('',(#213),#14,$,(#216));\n#213=PRESENTATION_STYLE_ASSIGNMENT((#214));\n\
           #214=CURVE_STYLE('',$,$,$);\n#215=MECHANICAL_DESIGN_AND_DRAUGHTING_RELATIONSHIP('','',#200,#300);\n\
           #216=MAPPED_ITEM('',$,#20);\n#217=SHAPE_REPRESENTATION_RELATIONSHIP('','',$,$);\n\
           #300=DRAUGHTING_MODEL('',(#301),#5);\n#301=ANNOTATION_PLANE('',(),#302,(#100,#110,#120,#130));\n#302=PLANE('',#20);\n\
           #400=DRAUGHTING_MODEL('front',(#401,#120),#5);\n#401=CAMERA_MODEL_D3('front',#20,#24);\n\
           #500=DRAUGHTING_MODEL('notes',(#130),#5);\n\
           #600=DRAUGHTING_MODEL('',(#601,#602),#5);\n#601=CAMERA_MODEL_D2('flat',#20);\n#602=CAMERA_MODEL_D3('broken',#20,#23);\n\
           #700=PROPERTY_DEFINITION('pmi validation property','',#13);\n#701=PROPERTY_DEFINITION_REPRESENTATION(#700,#702);\n\
           #702=REPRESENTATION('',(#703,#704),#5);\n#703=VALUE_REPRESENTATION_ITEM('number of views',COUNT_MEASURE(3.));\n\
           #704=INTEGER_REPRESENTATION_ITEM('number of annotations',5);\n\
           #710=PROPERTY_DEFINITION('pmi validation property','',#200);\n#711=PROPERTY_DEFINITION_REPRESENTATION(#710,#712);\n\
           #712=REPRESENTATION('',(#713,#714,#715,#716),#5);\n#713=INTEGER_REPRESENTATION_ITEM('number of annotations',2.);\n\
           #714=INTEGER_REPRESENTATION_ITEM('number of tolerance annotations',1.);\n#715=INTEGER_REPRESENTATION_ITEM('number of datum annotations',0.);\n\
           #716=INTEGER_REPRESENTATION_ITEM('number of dimension annotations',0.);\n\
           #720=PROPERTY_DEFINITION('pmi validation property','',#204);\n#721=PROPERTY_DEFINITION_REPRESENTATION(#720,#722);\n\
           #722=REPRESENTATION('',(#723,#724,#725),#5);\n#723=REAL_REPRESENTATION_ITEM('saved view scale',0.75);\n\
           #724=COORDINATES_LIST('saved view world coordinates',2,((0.,0.,0.),(1.,2.,3.)));\n\
           #725=COORDINATES_LIST('saved view camera coordinates',2,((0.,0.,0.),(1.,2.,3.5)));\n"),
    );
    let (drawn, v) = views(&ex);
    assert_eq!(
        v.skipped,
        [
            Skipped {
                entity: 601,
                why: Skip::Kind("CAMERA_MODEL_D2".into())
            },
            Skipped {
                entity: 602,
                why: Skip::Camera
            },
        ]
    );
    let got: Vec<_> = v
        .views
        .iter()
        .map(|v| (v.camera, v.model, v.name.as_str(), v.default))
        .collect();
    assert_eq!(
        got,
        [
            (201, 200, "front", false),
            (202, 200, "Start", true),
            (401, 400, "front", false)
        ]
    );
    // The two of one name take their models' names.
    assert_eq!(v.unique_names(), ["front A", "Start", "front front"]);
    let c = v.views[0].at;
    assert_eq!(
        (c.projection, c.front, c.back, c.sides),
        (Projection::Central, Some(1.0), Some(99.0), true)
    );
    // The older setup looks against its z axis, and has no distance to scale by.
    let c = v.views[2].at;
    assert_eq!((c.setup, c.scale()), (Setup::Part46, None));
    assert_eq!(c.looks().to_array(), [0.0, 0.0, -1.0]);
    assert!((c.right() - Vec3::X).length() < 1e-15);
    let models: Vec<_> = v
        .models
        .iter()
        .map(|m| (m.entity, m.global, &m.callouts[..], m.shape))
        .collect();
    assert_eq!(
        models,
        [
            (200, false, &[100, 110][..], Some(13)),
            (300, true, &[100, 110, 120, 130][..], Some(13)),
            (400, false, &[120][..], Some(13)),
            (500, false, &[130][..], Some(13)),
            (600, false, &[][..], Some(13)),
        ]
    );
    let o = &v.models[0].overrides;
    assert_eq!(
        o.iter().map(|o| (o.entity, o.hidden)).collect::<Vec<_>>(),
        [(210, true), (212, false)]
    );
    assert_eq!((o[0].item, &o[0].path[..]), (14, &[216, 217][..]));
    assert_eq!(
        drawn
            .callouts
            .iter()
            .map(Callout::shows)
            .collect::<Vec<_>>(),
        [
            Shows::Tolerance,
            Shows::Datum,
            Shows::Dimension,
            Shows::Other
        ]
    );
    // Wrong on purpose: five annotations of four, no datum of one, a scale of 0.75 of 0.5, and a
    // point half a millimetre off.
    let stated = counts::stated(&ex, &ReadOptions::default()).stated;
    assert_eq!(stated.len(), 8);
    let bad = counts::check(&stated, &drawn, &v);
    let [a, b, c, d] = &bad[..] else {
        panic!("{bad:?}")
    };
    assert_eq!(
        *a,
        Mismatch::Count {
            on: On::Part(13),
            count: Count::Annotations,
            stated: 5,
            read: 4
        }
    );
    assert_eq!(
        *b,
        Mismatch::Count {
            on: On::Model(200),
            count: Count::Datums,
            stated: 0,
            read: 1
        }
    );
    assert_eq!(
        *c,
        Mismatch::Scale {
            on: On::View(204),
            stated: 0.75,
            read: Some(0.5)
        }
    );
    assert!(
        matches!(d, Mismatch::Position { on: On::View(204), off } if (off - 0.5).abs() < 1e-12)
    );
}

/// Unions of unions that name one another, in a ring or many times over, end; the view is there
/// without its section, and says so.
#[test]
fn a_section_made_to_be_endless_is_left_out() {
    let mut deep = String::new();
    // Ten levels of ten: 10^10 planes were it followed.
    for level in 0..10 {
        let id = 5000 + level;
        let kind = if level % 2 == 0 {
            "UNION"
        } else {
            "INTERSECTION"
        };
        let next = if level == 9 { 5100 } else { id + 1 };
        let list = vec![format!("#{next}"); 10].join(",");
        writeln!(
            deep,
            "#{id}=CAMERA_MODEL_D3_MULTI_CLIPPING_{kind}('',({list}));"
        )
        .unwrap();
    }
    deep += &plane(5100, 4.0, false);
    assert!(10usize.pow(10) > MAX_SECTION_PARTS);
    for clip in [
        deep.as_str(),
        "#5000=CAMERA_MODEL_D3_MULTI_CLIPPING_UNION('',(#5000));\n",
        "#5000=CAMERA_MODEL_D3_MULTI_CLIPPING_UNION('',());\n",
        "#5000=PLANE('',#4006);\n",
        "#5000=CYLINDRICAL_SURFACE('',#4010,3.);\n",
    ] {
        let (_, v) = views(&boxed_view(clip));
        assert_eq!(
            v.skipped,
            [Skipped {
                entity: 4001,
                why: Skip::Section
            }]
        );
        assert!(v.views[0].section.is_none());
    }
}

/// Names that are shared, and shared again with the model's name after them, take letters, and
/// none is given twice.
#[test]
fn shared_names_take_letters() {
    let mut s = String::new();
    for k in 0..30 {
        writeln!(
            s,
            "#{}=DRAUGHTING_MODEL('m',(#{}),#5);\n#{}=CAMERA_MODEL_D3('v',#20,#22);",
            100 + 2 * k,
            101 + 2 * k,
            101 + 2 * k
        )
        .unwrap();
    }
    s += "#200=DRAUGHTING_MODEL('',(#201),#5);\n#201=CAMERA_MODEL_D3('v m_B',#20,#22);\n";
    let (_, v) = views(&file(&s));
    let names = v.unique_names();
    assert_eq!(
        (names[0].as_str(), names[1].as_str(), names[30].as_str()),
        ("v m_A", "v m_C", "v m_B")
    );
    assert_eq!(
        (names[24].as_str(), names[25].as_str(), names[29].as_str()),
        ("v m_Z", "v m_AA", "v m_AE")
    );
    let distinct: std::collections::BTreeSet<_> = names.iter().collect();
    assert_eq!(distinct.len(), 31);
}

/// One override with a long path in many models, one with many styles, one long camera name in
/// many views, and one long list of figures of many properties: each is counted every time it is
/// named, and what is past the budget is listed.
#[test]
fn what_many_models_share_stops_at_the_budget() {
    let (n, m) = (100_000, 30);
    let many = |one: &str| vec![one; n].join(",");
    let models = |item: &str| {
        let mut s = String::new();
        for k in 0..m {
            writeln!(s, "#{}=DRAUGHTING_MODEL('',({item}),#5);", 100 + k).unwrap();
        }
        s
    };
    let over = |v: &Views| v.skipped.iter().filter(|s| s.why == Skip::TooMuch).count();
    let fits = MAX_ENTRIES / n;
    let item = "=CONTEXT_DEPENDENT_OVER_RIDING_STYLED_ITEM('',(#211),#14,$,";
    let path = models("#210") + &format!("#210{item}({}));\n", many("#14"));
    let (_, v) = views(&file(&path));
    let paths: usize = v
        .models
        .iter()
        .flat_map(|m| &m.overrides)
        .map(|o| o.path.len())
        .sum();
    assert_eq!((paths, over(&v)), ((fits - 1) * n, m - fits + 1));
    let null = "NULL_STYLE(.NULL.)";
    let styles = models("#210")
        + &format!(
            "#210{item}());\n#211=PRESENTATION_STYLE_ASSIGNMENT(({}));\n",
            many(null)
        );
    let (_, v) = views(&file(&styles));
    let hidden = v.models.iter().flat_map(|m| &m.overrides);
    assert_eq!(
        (hidden.filter(|o| o.hidden).count(), over(&v)),
        (fits - 1, m - fits + 1)
    );
    let named =
        models("#210") + &format!("#210=CAMERA_MODEL_D3('{}',#20,#22);\n", "n".repeat(16 * n));
    let (_, v) = views(&file(&named));
    assert_eq!((v.views.len(), over(&v)), (fits, m - fits));
    let mut figures = format!(
        "#90=REPRESENTATION('',({}),#5);\n#91=INTEGER_REPRESENTATION_ITEM('number of views',1);\n",
        many("#91")
    );
    for k in 0..m {
        let id = 100 + 2 * k;
        writeln!(
            figures,
            "#{id}=PROPERTY_DEFINITION('pmi validation property','',#13);\n\
             #{}=PROPERTY_DEFINITION_REPRESENTATION(#{id},#90);",
            id + 1
        )
        .unwrap();
    }
    let stated = counts::stated(&file(&figures), &ReadOptions::default()).stated;
    assert_eq!(stated.len(), 1_000_000);
}

/// A `MODEL_GEOMETRIC_VIEW` written as a complex instance names its view as a simple one does.
#[test]
fn a_complex_view_has_its_name() {
    let ex = file(
        "#100=DRAUGHTING_MODEL('m',(#101),#5);\n#101=CAMERA_MODEL_D3('camera',#20,#22);\n\
         #102=( CHARACTERIZED_ITEM_WITHIN_REPRESENTATION(#101,#100) CHARACTERIZED_OBJECT('Top',$) \
         DEFAULT_MODEL_GEOMETRIC_VIEW() MODEL_GEOMETRIC_VIEW() SHAPE_ASPECT('Top',$,#13,.F.) );\n",
    );
    let (_, v) = views(&ex);
    let v = &v.views[0];
    assert_eq!(
        (v.entity, v.name.as_str(), v.default),
        (Some(102), "Top", true)
    );
}

/// A drawn callout and one with a placeholder are one annotation where they have one name, and
/// two where they have none.
#[test]
fn callouts_without_a_name_are_counted_each() {
    for (name, count) in [("Flat.1", 1), ("", 2)] {
        let ex = file(&format!(
            "#100=DRAUGHTING_MODEL('',(#101,#110),#5);\n#101=DRAUGHTING_CALLOUT('{name}',(#102));\n\
             #102=ANNOTATION_CURVE_OCCURRENCE('',(),#103);\n#103=POLYLINE('',(#21,#25));\n\
             #110=DRAUGHTING_CALLOUT('{name}',(#111));\n\
             #111=ANNOTATION_PLACEHOLDER_OCCURRENCE('',(),#112,.GPS_DATA.,2.);\n#112=GEOMETRIC_SET('',(#20));\n\
             #120=PROPERTY_DEFINITION('pmi validation property','',#13);\n#121=PROPERTY_DEFINITION_REPRESENTATION(#120,#122);\n\
             #122=REPRESENTATION('',(#123),#5);\n#123=INTEGER_REPRESENTATION_ITEM('number of annotations',{count});\n"
        ));
        let (drawn, v) = views(&ex);
        assert_eq!(drawn.callouts.len(), 2);
        let stated = counts::stated(&ex, &ReadOptions::default()).stated;
        assert_eq!(stated.len(), 1);
        assert_eq!(counts::check(&stated, &drawn, &v), [], "{name:?}");
    }
}

/// Of a file of two data sections with the models' ids mixed, every model is found by its id.
#[test]
fn models_of_several_data_sections_are_found() {
    const SCHEMA: &str = "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF";
    let model = |id: u64| {
        format!(
            "#{id}=DRAUGHTING_MODEL('m{id}',(#{}),#5);\n#{}=CAMERA_MODEL_D3('v{id}',#20,#22);\n",
            id + 1,
            id + 1
        )
    };
    let whole = file("");
    let text = scx_p21::write(&whole).unwrap();
    let text = text.replacen("DATA;", &format!("DATA('one',('{SCHEMA}'));"), 1);
    let end = text.rfind("ENDSEC;").unwrap();
    let text = format!(
        "{}{}ENDSEC;\nDATA('two',('{SCHEMA}'));\n{}{}{}",
        &text[..end],
        model(300),
        model(100),
        model(200),
        &text[end..]
    );
    let (_, v) = views(&scx_p21::parse(&text).unwrap().exchange);
    let ids: Vec<_> = v.models.iter().map(|m| m.entity).collect();
    assert_eq!(ids, [100, 200, 300]);
    for id in ids {
        assert_eq!(v.model(id).unwrap().entity, id);
    }
    let shown: Vec<_> = v.views.iter().map(|v| v.model).collect();
    assert_eq!(shown, [100, 200, 300]);
}

/// A camera and the points a file states of it have lengths and directions: a context that names
/// no angle unit gives both.
#[test]
fn a_view_needs_no_angle_unit() {
    let ex = file(
        "#90=( GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNIT_ASSIGNED_CONTEXT((#1)) REPRESENTATION_CONTEXT('','') );\n\
         #100=DRAUGHTING_MODEL('m',(#101),#90);\n#101=CAMERA_MODEL_D3('v',#20,#22);\n\
         #102=MODEL_GEOMETRIC_VIEW('v','',#101,#100);\n\
         #110=PROPERTY_DEFINITION('pmi validation property','',#102);\n#111=PROPERTY_DEFINITION_REPRESENTATION(#110,#112);\n\
         #112=REPRESENTATION('',(#113,#114),#90);\n\
         #113=COORDINATES_LIST('saved view world coordinates',1,((1.,2.,3.)));\n\
         #114=COORDINATES_LIST('saved view camera coordinates',1,((1.,2.,3.)));\n",
    );
    let (drawn, v) = views(&ex);
    assert!(v.skipped.is_empty(), "{:?}", v.skipped);
    assert_eq!((v.views.len(), v.views[0].at.distance), (1, 10.0));
    let stated = counts::stated(&ex, &ReadOptions::default()).stated;
    assert_eq!(stated.len(), 1);
    assert_eq!(counts::check(&stated, &drawn, &v), []);
}
