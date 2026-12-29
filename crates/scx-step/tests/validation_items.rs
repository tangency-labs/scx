// Written for solidcorex. Apache-2.0.
//! What a file states of some of a part's geometry (its bodies, faces and edges by themselves)
//! and of the box about a part, compared with what was built and written
//! ([`scx_step::validation::compare`]), and the limits each kind of value has
//! ([`scx_step::validation::Limits`]).
//!
//! The bodies are blocks, a sphere and sheets with a corner or the centre at a place the test
//! gives, so every expected value is worked out by hand in its documentation.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write as _;
use std::sync::Arc;

use scx_bodyq::BodyqError;
use scx_brep::iso_face::{box_loops, iso_sheet};
use scx_brep::{Brep, Entity};
use scx_curve::Curve;
use scx_mass::{MassError, RelAccuracy};
use scx_num::budget::Budget;
use scx_num::cert::{Basis, Owed, Recorded};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_p21::Exchange;
use scx_p21::exchange::Param;
use scx_planar::{Region, Segment};
use scx_step::validation::{
    Kind, Limits, Near, On, Outcome, Report, Unchecked, Value, Why, compare, measure_items, needed,
};
use scx_step::write::{Body, ItemValidation, Omitted, Part, WriteError, WriteOptions, write};
use scx_step::{ClosedModels, Note};
use scx_surface::{Extrusion, Offset, Procedural, Surface};

mod validation_files;

use validation_files::{
    Opened, at, block, cells, cube_with_a_flap, described, file, frame, gaps_inside, open, open_as,
    round_in_a_cube, run, sheet,
};

/// The file of one part of `bodies`, with the values of the items `which` has.
fn part(bodies: &[&Brep], which: ItemValidation) -> String {
    let mut opts = WriteOptions::default();
    opts.item_validation = which;
    let part = Part {
        name: "part",
        bodies: bodies.iter().map(|b| Body::new("body", b)).collect(),
        ..Part::default()
    };
    file(&[part], &opts)
}

/// `text` without any validation property of its own, and `entities` after its last.
fn stating(bodies: &[&Brep], entities: &str) -> String {
    let part = Part {
        name: "part",
        bodies: bodies.iter().map(|b| Body::new("body", b)).collect(),
        ..Part::default()
    };
    let text = file(&[part], &WriteOptions::default().without_validation());
    let end = text.rfind("ENDSEC;").unwrap();
    format!("{}{entities}{}", &text[..end], &text[end..])
}

/// The entities of the kind `name`, in the file's order.
fn all(ex: &Exchange, name: &str) -> Vec<u64> {
    ex.instances()
        .filter(|(_, e)| e.has(name))
        .map(|(id, _)| id)
        .collect()
}

/// The one entity of the kind `name`.
fn the(text: &str, name: &str) -> u64 {
    let ex = scx_p21::parse(text).unwrap().exchange;
    let [one] = all(&ex, name)[..] else {
        panic!("{name}: {:?}", all(&ex, name))
    };
    one
}

/// The answers that say something else than that the file does not state the value.
fn stated(report: &Report) -> Vec<(On, Kind, Outcome)> {
    report
        .answers
        .iter()
        .filter(|a| a.outcome != Outcome::NotStated)
        .map(|a| (a.on, a.kind, a.outcome))
        .collect()
}

const fn not(why: Why) -> Outcome {
    Outcome::NotChecked { why }
}

/// The property #9000 of `#target` with the items `items`, which `defined` defines, in context
/// `#context`; #9010 is the cubic, #9012 the square millimetre, of the millimetre `#mm`.
fn property([target, context, mm]: [u64; 3], items: &str, defined: &str) -> String {
    format!(
        "#9000=PROPERTY_DEFINITION('geometric validation property','',#{target});\n\
         #9001=REPRESENTATION('',({items}),#{context});\n\
         #9002=PROPERTY_DEFINITION_REPRESENTATION(#9000,#9001);\n\
         #9010=DERIVED_UNIT((#9011));\n#9011=DERIVED_UNIT_ELEMENT(#{mm},3.);\n\
         #9012=DERIVED_UNIT((#9013));\n#9013=DERIVED_UNIT_ELEMENT(#{mm},2.);\n{defined}"
    )
}

/// The entities a hand-written property hangs on, in the file of `bodies`: the part's shape, the
/// context and the millimetre.
fn anchors(bodies: &[&Brep]) -> [u64; 3] {
    let text = stating(bodies, "");
    [
        the(&text, "PRODUCT_DEFINITION_SHAPE"),
        the(&text, "GEOMETRIC_REPRESENTATION_CONTEXT"),
        the(&text, "LENGTH_UNIT"),
    ]
}

/// The one answer for the item #9020, `defined` as an instance's text, of the part of `bodies`
/// itself, with `limits`.
fn of_part(bodies: &[&Brep], defined: &str, limits: Limits) -> Outcome {
    let entities = property(anchors(bodies), "#9020", &format!("#9020={defined};\n"));
    let opened = open(&stating(bodies, &entities));
    let report = compare(&opened.ex, &opened.found().within(limits));
    let [(On::Part(_), _, outcome)] = stated(&report)[..] else {
        panic!("{report:?}")
    };
    outcome
}

fn volume(v: f64) -> String {
    format!("MEASURE_REPRESENTATION_ITEM('volume measure',VOLUME_MEASURE({v:?}),#9010)")
}

fn area(a: f64) -> String {
    format!("MEASURE_REPRESENTATION_ITEM('surface area measure',AREA_MEASURE({a:?}),#9012)")
}

fn length(l: f64, mm: u64) -> String {
    format!("MEASURE_REPRESENTATION_ITEM('curve length measure',LENGTH_MEASURE({l:?}),#{mm})")
}

fn point(name: &str, [x, y, z]: [f64; 3]) -> String {
    format!("CARTESIAN_POINT('{name}',({x:?},{y:?},{z:?}))")
}

/// The value each measure named `name` states.
fn measures(ex: &Exchange, name: &str) -> Vec<f64> {
    let mut out: Vec<f64> = ex
        .instances()
        .filter_map(|(_, e)| {
            let item = e.record("MEASURE_REPRESENTATION_ITEM")?;
            let Param::Typed { value, .. } = item.get(1)? else {
                return None;
            };
            (item[0].as_str() == Some(name)).then(|| value.as_f64())?
        })
        .collect();
    out.sort_by(f64::total_cmp);
    out
}

fn same(found: &[f64], want: &[f64]) -> bool {
    found.len() == want.len()
        && found
            .iter()
            .zip(want)
            .all(|(a, b)| (a - b).abs() < 1e-6 * b)
}

/// The block 10 x 20 x 30, with the values of its body, its faces and its edges asked for. The
/// body's are the part's (6000 mm³, 2200 mm², centre (5, 10, 15)), the faces' are 200, 300 and
/// 600 mm² twice each, the edges' 10, 20 and 30 mm four times each, and all are right when read
/// back: the part's three and its box, the body's three, six faces, twelve edges. Each has an
/// aspect of its own with an identifier no other has, and one usage that names its item.
#[test]
fn a_block_states_the_values_of_its_body_faces_and_edges() {
    let block = block([10.0, 20.0, 30.0]);
    let opened = open(&part(&[&block], ItemValidation::ALL));
    let ex = &opened.ex;
    assert!(same(&measures(ex, "volume measure"), &[6000.0; 2]));
    assert!(same(
        &measures(ex, "surface area measure"),
        &[200.0, 200.0, 300.0, 300.0, 600.0, 600.0, 2200.0, 2200.0]
    ));
    let mut edges = [10.0, 20.0, 30.0].map(|l| [l; 4]).concat();
    edges.sort_by(f64::total_cmp);
    assert!(same(&measures(ex, "curve length measure"), &edges));

    let report = opened.compare();
    assert!(
        report.answers.iter().all(|a| a.outcome == Outcome::Matches),
        "{report:#?}"
    );
    assert_eq!(report.answers.len(), 4 + 3 + 6 + 12);
    assert_eq!(all(ex, "SHAPE_ASPECT").len(), 1 + 6 + 12);
    let mut names = BTreeSet::new();
    let mut identified = BTreeSet::new();
    for (_, e) in ex.instances() {
        if let Some(id) = e.record("ID_ATTRIBUTE") {
            names.insert(id[0].as_str().unwrap().to_owned());
            identified.insert(id[1].as_ref_id().unwrap());
        }
    }
    let aspects: BTreeSet<u64> = all(ex, "SHAPE_ASPECT").into_iter().collect();
    assert_eq!(identified, aspects);
    assert_eq!(names.len(), aspects.len());
    let used: BTreeSet<u64> = ex
        .instances()
        .filter_map(|(_, e)| e.record("GEOMETRIC_ITEM_SPECIFIC_USAGE")?[2].as_ref_id())
        .collect();
    assert_eq!(used, aspects);
    assert_eq!(all(ex, "GEOMETRIC_ITEM_SPECIFIC_USAGE").len(), 1 + 6 + 12);
    let shown = report.answers.iter().find(|a| a.kind == Kind::Length);
    let shown = shown.unwrap().to_string();
    assert!(
        shown.starts_with("shape aspect #")
            && shown.contains(": its length is as the file states, compared to within 0."),
        "{shown}"
    );
}

/// Nothing but the part's own values is stated unless it is asked for, and each kind of item by
/// itself.
#[test]
fn items_state_values_only_where_they_are_asked_to() {
    let block = block([10.0, 20.0, 30.0]);
    let aspects = |which| all(&open(&part(&[&block], which)).ex, "SHAPE_ASPECT").len();
    assert_eq!(aspects(ItemValidation::default()), 0);
    assert_eq!(aspects(ItemValidation::BODIES), 1);
    for (faces, edges, want) in [(true, false, 6), (false, true, 12)] {
        let mut which = ItemValidation::default();
        (which.faces, which.edges) = (faces, edges);
        assert_eq!(aspects(which), want);
    }
    let mut opts = WriteOptions::default().without_validation();
    opts.item_validation = ItemValidation::ALL;
    let bare = Part {
        name: "part",
        bodies: vec![Body::new("body", &block)],
        ..Part::default()
    };
    let ex = open(&file(&[bare], &opts)).ex;
    assert!(all(&ex, "SHAPE_ASPECT").is_empty(), "no accuracy is given");
}

/// Two blocks of one part, of 1000 and 2000 mm³, whose bodies' values are exchanged in the file:
/// the part's totals still match, and the bodies' volumes, areas (600 and 1000 mm²) and centres
/// differ, with what was built.
#[test]
fn bodies_exchanged_in_the_file_show_where_the_part_does_not() {
    let small = block([10.0; 3]);
    let large = run(|cx| {
        let size = [10.0, 10.0, 20.0].map(Length::from_mm);
        scx_make::block(&at([50.0, 0.0, 0.0]), size, cx)
    })
    .unwrap()
    .body;
    let text = part(&[&small, &large], ItemValidation::BODIES);
    let ex = scx_p21::parse(&text).unwrap().exchange;
    let [a, b] = all(&ex, "SHAPE_ASPECT")[..] else {
        panic!("an aspect of each body")
    };
    let exchanged: String = text
        .lines()
        .map(|line| {
            let line = if line.contains("=PROPERTY_DEFINITION(") {
                let (a, b) = (format!(",#{a});"), format!(",#{b});"));
                if line.ends_with(&a) {
                    line.replace(&a, &b)
                } else {
                    line.replace(&b, &a)
                }
            } else {
                line.to_owned()
            };
            line + "\n"
        })
        .collect();
    assert_ne!(exchanged, text);
    let report = open(&exchanged).compare();
    let (mut whole, mut single) = (Vec::new(), Vec::new());
    for (on, kind, outcome) in stated(&report) {
        match on {
            On::Part(_) => whole.push(outcome),
            _ => single.push((on, kind, outcome)),
        }
    }
    assert_eq!(whole, [Outcome::Matches; 4]);
    assert_eq!(single.len(), 6, "{report:#?}");
    let differs = |on, kind| {
        let found = single.iter().find(|s| (s.0, s.1) == (On::Aspect(on), kind));
        let Outcome::Differs { stated, found } = found.unwrap().2 else {
            panic!("{report:#?}")
        };
        (stated, found)
    };
    let near = |v: Value, want: f64| matches!(v, Value::Number(v) if (v - want).abs() < 1e-3);
    let (s, f) = differs(a, Kind::Volume);
    assert!(near(s, 2000.0) && near(f, 1000.0), "{s:?} {f:?}");
    let (s, f) = differs(b, Kind::Area);
    assert!(near(s, 600.0) && near(f, 1000.0), "{s:?} {f:?}");
    let (s, f) = differs(a, Kind::Centre);
    // (55, 5, 10) from (5, 5, 5).
    assert!((s.distance(f).unwrap() - 2525.0_f64.sqrt()).abs() < 1e-6);
}

/// The practice's other form (section 4.5.2), which older systems write: a shape representation of
/// the aspect lists the items, here beside an origin. Two faces of a block 10 x 20 x 30, and all
/// its faces by their shell (2200 mm²).
#[test]
fn an_aspect_can_name_its_items_in_a_shape_representation() {
    let body = block([10.0, 20.0, 30.0]);
    let [shape, context, mm] = anchors(&[&body]);
    let plain = stating(&[&body], "");
    let ex = scx_p21::parse(&plain).unwrap().exchange;
    let faces = all(&ex, "ADVANCED_FACE");
    let origin = all(&ex, "AXIS2_PLACEMENT_3D")[0];
    let shell = the(&plain, "CLOSED_SHELL");
    let opened = open(&plain);
    let each = |id: u64| {
        let (_, face) = opened.import.built[0]
            .faces
            .iter()
            .find(|f| f.0 == id)
            .unwrap();
        run(|cx| {
            let face = opened.import.built[0].body.face(*face).unwrap();
            let accuracy = RelAccuracy::new(1e-9).unwrap();
            scx_mass::face_area(face, accuracy, cx.scratch, &mut cx.budget(), cx.stop)
        })
        .unwrap()
        .value
    };
    let two = each(faces[0]) + each(faces[1]);
    for (items, stated_area) in [
        (format!("#{},#{},#{origin}", faces[0], faces[1]), two),
        (format!("#{origin},#{shell}"), 2200.0),
    ] {
        for (stated_area, right) in [(stated_area, true), (1.01 * stated_area, false)] {
            let aspect = format!(
                "#9030=SHAPE_ASPECT('some faces','',#{shape},.F.);\n\
                 #9031=PROPERTY_DEFINITION('','Shape for Validation Properties',#9030);\n\
                 #9032=SHAPE_REPRESENTATION('',({items}),#{context});\n\
                 #9033=SHAPE_DEFINITION_REPRESENTATION(#9031,#9032);\n\
                 #9020={};\n",
                area(stated_area)
            );
            let entities = property([9030, context, mm], "#9020", &aspect);
            let report = open(&stating(&[&body], &entities)).compare();
            let [(on, kind, outcome)] = stated(&report)[..] else {
                panic!("{report:?}")
            };
            assert_eq!((on, kind), (On::Aspect(9030), Kind::Area));
            assert_eq!(outcome == Outcome::Matches, right, "{outcome:?}");
            assert_eq!(&*report.answers[0].name, "some faces");
        }
    }
}

/// A body the file has as two solids and a surface model: the solids are named together, in an
/// `ITEM_IDENTIFIED_REPRESENTATION_USAGE`, and the sheet by itself. Two unit cubes that meet along
/// an edge (2 mm³, 12 mm², their centre on that edge at half height) and a unit sheet from it.
#[test]
fn a_body_of_several_solids_and_a_sheet_has_an_aspect_for_each_kind() {
    let a = block([1.0; 3]);
    let b = run(|cx| {
        let size = [Length::from_mm(1.0); 3];
        scx_make::block(&at([1.0, 1.0, 0.0]), size, cx)
    })
    .unwrap()
    .body;
    let on = frame([1.0, 1.0, 0.0], [1.0, 1.0, 0.0], [0.0, 0.0, 1.0]);
    let union = |a: &Brep, b: &Brep| {
        run(|cx| scx_boolean::boolean(a, b, scx_boolean::BooleanOp::Union, cx))
            .unwrap()
            .body
    };
    let body = union(&union(&a, &b), &sheet(&on, [1.0, 1.0]));
    let opened = open(&part(&[&body], ItemValidation::BODIES));
    let solids = all(&opened.ex, "MANIFOLD_SOLID_BREP").len();
    let sets = all(&opened.ex, "ITEM_IDENTIFIED_REPRESENTATION_USAGE").len();
    assert_eq!((solids, sets), (2, 1));
    let report = opened.compare();
    let of_items: Vec<(Kind, Outcome)> = stated(&report)
        .into_iter()
        .filter(|s| matches!(s.0, On::Aspect(_)))
        .map(|s| (s.1, s.2))
        .collect();
    let right = Outcome::Matches;
    assert_eq!(
        of_items,
        [
            (Kind::Volume, right),
            (Kind::Area, right),
            (Kind::Centre, right),
            (Kind::SheetArea, right),
            (Kind::SheetCentre, right),
        ]
    );
}

/// A sheet's body and face state the sheet's kind of area: 20 x 30 = 600 mm², and for the body
/// its centre.
#[test]
fn a_sheets_items_state_an_independent_surfaces_area() {
    let sheet = sheet(&at([0.0; 3]), [20.0, 30.0]);
    let opened = open(&part(&[&sheet], ItemValidation::ALL));
    let areas = measures(&opened.ex, "independent surface area measure");
    assert!(same(&areas, &[600.0; 3]), "{areas:?}");
    assert!(measures(&opened.ex, "surface area measure").is_empty());
    let report = opened.compare();
    assert!(
        report.answers.iter().all(|a| a.outcome == Outcome::Matches),
        "{report:#?}"
    );
    // The part's area, centre and box, the body's area and centre, the face, four edges.
    assert_eq!(report.answers.len(), 3 + 2 + 1 + 4);
}

/// What keeps an item's value from being checked is said: an aspect that names nothing, a value
/// that is none of its item's, items of two kinds, an item of no kind compared, one that is no
/// reference, faces the caller has no size of, and a body that did not come in.
#[test]
fn what_keeps_an_items_value_from_being_checked_is_said() {
    let body = block([10.0, 20.0, 30.0]);
    let [shape, context, mm] = anchors(&[&body]);
    let plain = stating(&[&body], "");
    let ex = scx_p21::parse(&plain).unwrap().exchange;
    let face = all(&ex, "ADVANCED_FACE")[0];
    let edge = all(&ex, "EDGE_CURVE")[0];
    let vertex = all(&ex, "VERTEX_POINT")[0];
    let solid = the(&plain, "MANIFOLD_SOLID_BREP");
    let rep = the(&plain, "ADVANCED_BREP_SHAPE_REPRESENTATION");
    let file = |items: Option<&str>, value: &str| {
        let mut entities = format!("#9030=SHAPE_ASPECT('','',#{shape},.F.);\n#9020={value};\n");
        if let Some(items) = items {
            writeln!(
                entities,
                "#9031=ITEM_IDENTIFIED_REPRESENTATION_USAGE('','',#9030,#{rep},SET_REPRESENTATION_ITEM(({items})));"
            )
            .unwrap();
        }
        let entities = property([9030, context, mm], "#9020", &entities);
        open(&stating(&[&body], &entities))
    };
    let why = |opened: &Opened| {
        let report = opened.compare();
        let [(On::Aspect(9030), _, Outcome::NotChecked { why })] = stated(&report)[..] else {
            panic!("{report:?}")
        };
        why
    };
    let id = |id: u64| format!("#{id}");
    let one = volume(6000.0);
    assert_eq!(why(&file(None, &one)), Why::NoItem);
    assert_eq!(why(&file(Some(""), &one)), Why::NoItem);
    assert_eq!(why(&file(Some(&id(face)), &one)), Why::Item { item: face });
    assert_eq!(
        why(&file(Some(&id(edge)), &area(1.0))),
        Why::Item { item: edge }
    );
    assert_eq!(
        why(&file(
            Some(&id(face)),
            &point("surface centre point", [0.0; 3])
        )),
        Why::Item { item: face }
    );
    assert_eq!(
        why(&file(Some(&id(solid)), &length(10.0, mm))),
        Why::Unsupported
    );
    let mixed = format!("#{solid},#{face}");
    assert_eq!(why(&file(Some(&mixed), &one)), Why::Item { item: face });
    assert_eq!(
        why(&file(Some(&id(vertex)), &one)),
        Why::Item { item: vertex }
    );
    assert_eq!(why(&file(Some("#9999"), &one)), Why::Item { item: 9999 });
    let hole = format!("#{solid},$");
    assert_eq!(
        why(&file(Some(&hole), &one)),
        Why::Unreadable { entity: 9030 }
    );

    let mut opened = file(Some(&id(face)), &area(200.0));
    opened.sizes.clear();
    assert_eq!(why(&opened), Why::ItemUnmeasured { item: face });
    let mut opened = file(Some(&id(solid)), &one);
    let found = compare(&opened.ex, &opened.found());
    assert_eq!(stated(&found)[0].2, Outcome::Matches);
    assert_eq!(needed(&opened.ex, &opened.parts, None), [0]);
    opened.parts[0].items[0].body = None;
    let bodies = Why::Bodies {
        why: Unchecked::NotImported,
        item: solid,
    };
    assert_eq!(why(&opened), bodies);
    opened.parts[0].items.clear();
    assert_eq!(why(&opened), Why::Item { item: solid });
}

/// Only the faces and edges the file states a value of are measured.
#[test]
fn measure_items_measures_what_the_file_states() {
    let block = block([10.0, 20.0, 30.0]);
    let sizes = |which| open(&part(&[&block], which)).sizes;
    assert_eq!(sizes(ItemValidation::BODIES), BTreeMap::new());
    let mut edges = ItemValidation::default();
    edges.edges = true;
    let edges: Vec<f64> = sizes(edges).into_values().collect();
    assert_eq!(edges.len(), 12);
    assert!((edges.iter().sum::<f64>() - 240.0).abs() < 1e-6);
    let opened = open(&part(&[&block], ItemValidation::ALL));
    let cancelled = scx_num::budget::Stop::new();
    cancelled.set();
    let accuracy = RelAccuracy::new(1e-7).unwrap();
    let got = {
        let (doc, settings) = (scx_brep::Document::default(), scx_brep::op::Settings::new());
        let mut scratch = scx_brep::op::Scratch::default();
        let trace = scx_brep::op::NoTrace;
        let mut cx = scx_brep::op::Cx::new(&doc, &settings, &mut scratch, &cancelled, &trace);
        measure_items(&opened.ex, &opened.import.built, accuracy, &mut cx)
    };
    assert_eq!(got, Err(MassError::Cancelled));
}

/// The sphere of radius 10 about (1, 2, 3) has the box from (-9, -8, -7) to (11, 12, 13), which no
/// vertex or edge of it reaches on every side. It is written, and matches when it is read.
#[test]
fn a_sphere_states_the_box_about_it() {
    let ball = run(|cx| scx_make::sphere(&at([1.0, 2.0, 3.0]), Length::from_mm(10.0), cx))
        .unwrap()
        .body;
    let opened = open(&part(&[&ball], ItemValidation::default()));
    let mut corners: Vec<[f64; 3]> = opened
        .ex
        .instances()
        .filter_map(|(_, e)| {
            let p = e.record("CARTESIAN_POINT")?;
            (p[0].as_str() == Some("bounding box corner point")).then(|| {
                let c = p[1].as_list().unwrap();
                [0, 1, 2].map(|i| c[i].as_f64().unwrap())
            })
        })
        .collect();
    corners.sort_by(|a, b| a[0].total_cmp(&b[0]));
    assert_eq!(corners.len(), 2);
    for (corner, want) in corners.iter().zip([[-9.0, -8.0, -7.0], [11.0, 12.0, 13.0]]) {
        for (a, b) in corner.iter().zip(want) {
            assert!((a - b).abs() < 1e-9, "{corners:?}");
        }
    }
    let boxes: Vec<Outcome> = stated(&opened.compare())
        .into_iter()
        .filter(|s| s.1 == Kind::BoundingBox)
        .map(|s| s.2)
        .collect();
    assert_eq!(boxes, [Outcome::Matches]);
}

/// The box of a block 10 x 20 x 30, whose diagonal is √1400 = 37.417 mm: its limit is 0.5 % of
/// that, 0.18708 mm, for the farther of its corners. Any two opposite corners give it; one, or
/// three, do not. A length without a size and a caller without boxes keep it from being checked.
#[test]
fn a_box_is_compared_by_its_farther_corner() {
    let body = block([10.0, 20.0, 30.0]);
    let [shape, context, mm] = anchors(&[&body]);
    let file = |corners: &[[f64; 3]], context: u64, more: &str| {
        let ids: Vec<String> = (0..corners.len())
            .map(|i| format!("#{}", 9020 + i))
            .collect();
        let mut defined = more.to_owned();
        for (id, c) in ids.iter().zip(corners) {
            writeln!(defined, "{id}={};", point("bounding box corner point", *c)).unwrap();
        }
        let entities = property([shape, context, mm], &ids.join(","), &defined);
        open(&stating(&[&body], &entities))
    };
    let one = |opened: &Opened| {
        let report = opened.compare();
        let [(On::Part(_), Kind::BoundingBox, outcome)] = stated(&report)[..] else {
            panic!("{report:?}")
        };
        outcome
    };
    let of = |corners: &[[f64; 3]]| one(&file(corners, context, ""));
    let (low, high) = ([0.0; 3], [10.0, 20.0, 30.0]);
    assert_eq!(of(&[low, high]), Outcome::Matches);
    assert_eq!(of(&[high, low]), Outcome::Matches);
    assert_eq!(of(&[[10.0, 0.0, 0.0], [0.0, 20.0, 30.0]]), Outcome::Matches);
    assert_eq!(of(&[low, [10.0, 20.0, 30.187]]), Outcome::Matches);
    let Outcome::Differs { stated, found } = of(&[low, [10.0, 20.0, 30.188]]) else {
        panic!("past the limit")
    };
    assert_eq!(stated, Value::Box([low, [10.0, 20.0, 30.188]]));
    assert!((stated.distance(found).unwrap() - 0.188).abs() < 1e-4);
    let unreadable = not(Why::Unreadable { entity: 9001 });
    assert_eq!(of(&[low]), unreadable);
    assert_eq!(of(&[low, high, high]), unreadable);
    let spans = "#9040=( CONTEXT_DEPENDENT_UNIT('SPAN') LENGTH_UNIT() NAMED_UNIT(#9041) );\n\
                 #9041=DIMENSIONAL_EXPONENTS(1.,0.,0.,0.,0.,0.,0.);\n\
                 #9042=( GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNIT_ASSIGNED_CONTEXT((#9040)) REPRESENTATION_CONTEXT('','3D') );\n";
    assert_eq!(
        one(&file(&[low, high], 9042, spans)),
        not(Why::Unit { unit: Some(9042) })
    );
    let mut opened = file(&[low, high], context, "");
    let bare = scx_step::validation::Found::new(&opened.parts, &opened.measured);
    assert_eq!(
        stated_outcome(&compare(&opened.ex, &bare)),
        not(Why::NoBoxes)
    );
    opened.boxes.clear();
    assert!(matches!(
        one(&opened),
        Outcome::NotChecked {
            why: Why::Bodies {
                why: Unchecked::Unmeasured,
                ..
            }
        }
    ));
}

/// The one outcome that is not [`Outcome::NotStated`].
fn stated_outcome(report: &Report) -> Outcome {
    let [(_, _, outcome)] = stated(report)[..] else {
        panic!("{report:?}")
    };
    outcome
}

/// A body the file hides is not in the part's box (the practice's section 4.11: "only use visible
/// 3D elements"), and is in one of the body by itself.
#[test]
fn a_hidden_body_is_not_in_the_parts_box() {
    let shown = block([10.0; 3]);
    let hidden = run(|cx| {
        let size = [Length::from_mm(10.0); 3];
        scx_make::block(&at([90.0, 0.0, 0.0]), size, cx)
    })
    .unwrap()
    .body;
    let bodies = [&shown, &hidden];
    let anchors = anchors(&bodies);
    let ex = scx_p21::parse(&stating(&bodies, "")).unwrap().exchange;
    let second = all(&ex, "MANIFOLD_SOLID_BREP")[1];
    let of = |high: f64, more: &str| {
        let defined = format!(
            "#9020={};\n#9021={};\n{more}",
            point("bounding box corner point", [0.0; 3]),
            point("bounding box corner point", [high, 10.0, 10.0])
        );
        let entities = property(anchors, "#9020,#9021", &defined);
        stated_outcome(&open(&stating(&bodies, &entities)).compare())
    };
    let hide = format!("#9050=STYLED_ITEM('',(),#{second});\n#9051=INVISIBILITY((#9050));\n");
    assert_eq!(of(100.0, ""), Outcome::Matches);
    assert!(matches!(of(10.0, ""), Outcome::Differs { .. }));
    assert_eq!(of(10.0, &hide), Outcome::Matches);
    assert!(matches!(of(100.0, &hide), Outcome::Differs { .. }));
}

/// The practice's limits are the default, each with a value just inside and one just outside it,
/// of the block 10 x 20 x 30. A volume or an area may be 0.5 % of the file's off: 6000 mm³ against
/// 6030 (30.15) and 6031 (30.155), 2200 mm² against 2211 (11.055) and 2212 (11.06). The centre
/// may be 0.02 mm and 0.1 % of the diagonal √1400 off: 0.05742 mm.
#[test]
fn each_kind_of_value_has_the_practices_limit() {
    let body = block([10.0, 20.0, 30.0]);
    let at = |dz: f64| point("centre point", [5.0, 10.0, 15.0 + dz]);
    for (inside, outside) in [
        (volume(6030.0), volume(6031.0)),
        (volume(5971.0), volume(5970.0)),
        (area(2211.0), area(2212.0)),
        (at(0.0574), at(0.0575)),
    ] {
        let of = |defined: &str| of_part(&[&body], defined, Limits::default());
        assert_eq!(of(&inside), Outcome::Matches, "{inside}");
        assert!(matches!(of(&outside), Outcome::Differs { .. }), "{outside}");
    }
}

/// Without the caller's boxes the size a centre's limit goes by is the least diagonal a volume of
/// 6000 mm³ allows, a cube's: √3 · ∛6000 = 31.474 mm, so 0.05147 mm.
#[test]
fn a_centres_limit_goes_by_the_volume_without_a_box() {
    let body = block([10.0, 20.0, 30.0]);
    let of = |dz: f64| {
        let defined = format!("#9020={};\n", point("centre point", [5.0, 10.0, 15.0 + dz]));
        let entities = property(anchors(&[&body]), "#9020", &defined);
        let opened = open(&stating(&[&body], &entities));
        let found = scx_step::validation::Found::new(&opened.parts, &opened.measured);
        stated_outcome(&compare(&opened.ex, &found))
    };
    assert_eq!(of(0.0514), Outcome::Matches);
    assert!(matches!(of(0.0516), Outcome::Differs { .. }));
}

/// The caller changes a limit without the others: a volume 1 % off matches within 2 % and differs
/// within 0.5 %, a centre 0.05 mm off differs within 0.01 mm. A limit that is no number, or is
/// below 0, matches nothing, whatever the other part of it allows.
#[test]
fn the_caller_changes_the_limits() {
    let body = block([10.0, 20.0, 30.0]);
    let of = |defined: &str, change: fn(&mut Limits)| {
        let mut limits = Limits::default();
        change(&mut limits);
        of_part(&[&body], defined, limits) == Outcome::Matches
    };
    let off = volume(6060.0);
    assert!(!of(&off, |_| ()));
    assert!(of(&off, |l| l.volume = 0.02));
    assert!(!of(&off, |l| l.area = 0.02));
    let moved = point("centre point", [5.0, 10.0, 15.05]);
    assert!(of(&moved, |_| ()));
    assert!(!of(&moved, |l| l.centre = Near::new(0.01, 0.0)));
    assert!(!of(&volume(6000.0), |l| l.volume = f64::NAN));
    assert!(!of(&moved, |l| l.centre = Near::new(f64::NAN, 0.0)));
    assert!(!of(&moved, |l| l.centre = Near::new(-1.0, 1.0)));
    assert!(!of(&moved, |l| l.centre = Near::new(1.0, -1e-3)));
    // Nothing is within less than nothing of 0, and 0 is.
    let nothing = |limit: f64| {
        let [shape, context, mm] = anchors(&[&body]);
        let ex = scx_p21::parse(&stating(&[&body], "")).unwrap().exchange;
        let (face, rep) = (
            all(&ex, "ADVANCED_FACE")[0],
            the(&stating(&[&body], ""), "ADVANCED_BREP_SHAPE_REPRESENTATION"),
        );
        let entities = format!(
            "#9030=SHAPE_ASPECT('','',#{shape},.F.);\n#9020={};\n\
             #9031=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#9030,#{rep},#{face});\n",
            area(0.0)
        );
        let entities = property([9030, context, mm], "#9020", &entities);
        let mut opened = open(&stating(&[&body], &entities));
        opened.sizes.insert(face, 0.0);
        let mut limits = Limits::default();
        limits.area = limit;
        stated_outcome(&compare(&opened.ex, &opened.found().within(limits)))
    };
    assert_eq!(nothing(0.0), Outcome::Matches);
    assert!(matches!(nothing(-1.0), Outcome::Differs { .. }));
}

/// The length of an edge, in inches, against the block's edges of 25.4 mm: 1 in is right, 1.006 in
/// (0.6 %) is not.
#[test]
fn an_edges_length_is_read_in_its_unit() {
    let cube = block([25.4; 3]);
    let [shape, context, mm] = anchors(&[&cube]);
    let ex = scx_p21::parse(&stating(&[&cube], "")).unwrap().exchange;
    let edge = all(&ex, "EDGE_CURVE")[0];
    let rep = all(&ex, "ADVANCED_BREP_SHAPE_REPRESENTATION")[0];
    let of = |inches: f64| {
        let entities = format!(
            "#9030=SHAPE_ASPECT('','',#{shape},.F.);\n\
             #9031=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#9030,#{rep},#{edge});\n\
             #9040=( CONVERSION_BASED_UNIT('INCH',#9041) LENGTH_UNIT() NAMED_UNIT(#9042) );\n\
             #9041=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#{mm});\n\
             #9042=DIMENSIONAL_EXPONENTS(1.,0.,0.,0.,0.,0.,0.);\n#9020={};\n",
            length(inches, 9040)
        );
        let entities = property([9030, context, mm], "#9020", &entities);
        stated_outcome(&open(&stating(&[&cube], &entities)).compare())
    };
    assert_eq!(of(1.0), Outcome::Matches);
    let Outcome::Differs { stated, found } = of(1.006) else {
        panic!("0.6 % off")
    };
    assert_eq!(stated, Value::Number(1.006 * 25.4));
    assert!((found.distance(Value::Number(25.4)).unwrap()) < 1e-6);
}

/// Aspects that each name every face again ask for a number of steps that grows with the square
/// of the file's size: the comparison stops, says so, and says of nothing that it is missing.
#[test]
fn a_file_of_aspects_that_name_everything_is_cut_off() {
    let body = block([10.0; 3]);
    let [shape, context, mm] = anchors(&[&body]);
    let ex = scx_p21::parse(&stating(&[&body], "")).unwrap().exchange;
    let face = all(&ex, "ADVANCED_FACE")[0];
    let rep = all(&ex, "ADVANCED_BREP_SHAPE_REPRESENTATION")[0];
    let list = vec![format!("#{face}"); 2000].join(",");
    let mut entities = property([shape, context, mm], "", "");
    writeln!(entities, "#9020={};", area(100.0)).unwrap();
    writeln!(entities, "#9003=REPRESENTATION('',(#9020),#{context});").unwrap();
    for i in (10_000..11_000).step_by(4) {
        writeln!(
            entities,
            "#{i}=SHAPE_ASPECT('','',#{shape},.F.);\n\
             #{}=ITEM_IDENTIFIED_REPRESENTATION_USAGE('','',#{i},#{rep},SET_REPRESENTATION_ITEM(({list})));\n\
             #{}=PROPERTY_DEFINITION('geometric validation property','',#{i});\n\
             #{}=PROPERTY_DEFINITION_REPRESENTATION(#{},#9003);",
            i + 1,
            i + 2,
            i + 3,
            i + 2
        )
        .unwrap();
    }
    let report = open(&stating(&[&body], &entities)).compare();
    assert!(
        report
            .answers
            .iter()
            .any(|a| a.outcome == not(Why::TooMany)),
        "{:?}",
        report.answers.last()
    );
    assert!(
        report
            .answers
            .iter()
            .all(|a| a.outcome != Outcome::NotStated)
    );
}

/// Of a body whose cells share a face the file has it twice, and so do the values of the body by
/// itself: 6 and 10 mm² for the solids, or for the closed surfaces, of its cells.
#[test]
fn a_bodys_own_values_have_a_face_written_twice_twice() {
    for (solid, name) in [
        (true, "surface area measure"),
        (false, "independent surface area measure"),
    ] {
        let text = part(&[&cells([solid; 2])], ItemValidation::BODIES);
        let opened = open_as(&text, ClosedModels::Surfaces);
        // The part's, and the body's.
        let areas = measures(&opened.ex, name);
        assert!(same(&areas, &[16.0; 2]), "{areas:?}");
        let report = opened.compare();
        assert!(
            report.answers.iter().all(|a| a.outcome == Outcome::Matches),
            "{report:#?}"
        );
    }
}

/// A sheet inside a cube of 600 mm² is the surface model's, whose own values it has, and its face
/// states an independent surface's area: 16 mm² each, and for the part.
#[test]
fn a_sheet_inside_a_solid_has_a_sheets_values() {
    let opened = open(&part(&[&cube_with_a_flap()], ItemValidation::ALL));
    let sheets = measures(&opened.ex, "independent surface area measure");
    assert!(same(&sheets, &[16.0; 3]), "{sheets:?}");
    // The part, the solid and its six walls.
    let solids = measures(&opened.ex, "surface area measure");
    let walls = [100.0; 6].into_iter().chain([600.0; 2]);
    assert!(same(&solids, &walls.collect::<Vec<_>>()), "{solids:?}");
    // The sheet's side on the wall is a slit in it: the reader leaves that out, as it bounds
    // nothing, and has no edge to measure for the length the file states of it.
    let dropped = |n: &Note| matches!(n, Note::SlitDropped { edges: 1, .. });
    let mut notes = opened.import.built.iter().flat_map(|b| &b.notes);
    assert!(notes.any(dropped));
    let others = (opened.compare().answers.into_iter())
        .filter(|a| a.outcome != Outcome::Matches)
        .collect::<Vec<_>>();
    let [slit] = &others[..] else {
        panic!("{others:#?}")
    };
    assert_eq!(slit.kind, Kind::Length);
    let Outcome::NotChecked { why } = slit.outcome else {
        panic!("{slit:?}")
    };
    assert!(matches!(why, Why::ItemUnmeasured { .. }), "{why:?}");
}

/// The part, its body and each face state no area that is an estimate alone, and the report has them:
/// a cone that is a solid inside another, its wall's area an estimate about the apex. The cube's
/// walls and all edges have theirs. A cylinder there with gaps that are only sampled has every area
/// stated, and the file counts each figure that rests on them (row PF8739): the part's, its body's
/// and those of the two flat ends, a net each, written once for either solid. The gaps of the
/// cylinder's own wall are proved.
#[test]
fn an_items_area_that_no_bound_stands_behind_is_left_out() {
    let states = |body: &Brep| {
        let parts = [Part {
            name: "part",
            bodies: vec![Body::new("body", body)],
            ..Part::default()
        }];
        let mut opts = WriteOptions::default();
        opts.validation = Some(RelAccuracy::new(1e-2).unwrap());
        opts.item_validation = ItemValidation::ALL;
        let w = run(|cx| write(&parts, 0, &opts, cx)).unwrap();
        let omitted = w.omitted.clone();
        let sampled = w.provenance().sampled.get(&Owed::FigureGaps).copied();
        let ex = scx_p21::parse(&w.into_parts().0.text).unwrap().exchange;
        let areas = measures(&ex, "surface area measure");
        let edges = measures(&ex, "curve length measure").len();
        (areas, edges, omitted, sampled)
    };
    // Of the part, its two solids and the faces: six walls, and an inner one for each solid.
    for (cone, sampled, faces, bare) in [(false, true, 6, 0), (true, false, 4, 2)] {
        let (areas, edges, omitted, owes) = states(&round_in_a_cube(cone));
        assert_eq!((areas.len(), omitted.len()), (2 + 6 + faces, 0));
        assert_eq!(owes, None);
        let (left, same_edges, omitted, owes) =
            states(&gaps_inside(round_in_a_cube(cone), sampled));
        assert_eq!(owes, sampled.then_some(1 + 1 + 4));
        if sampled {
            assert_eq!((left.len(), same_edges), (areas.len(), edges));
            let same = |(a, b): (&f64, &f64)| (a - b).abs() < 1e-9;
            assert!(left.iter().zip(&areas).all(same), "{left:?} {areas:?}");
            assert!(omitted.is_empty(), "{omitted:?}");
            continue;
        }
        assert_eq!(left.len(), 6 + faces - bare, "{left:?}");
        assert_eq!(same_edges, edges);
        let [(0, Omitted::Inexact(v)), items @ ..] = &omitted[..] else {
            panic!("{omitted:?}")
        };
        assert_eq!((v.gaps_proved, v.area_owed.is_some()), (!sampled, cone));
        let mut ats = Vec::new();
        for (_, item) in items {
            let Omitted::Item {
                body: 0,
                at,
                error: None,
            } = item
            else {
                panic!("{item:?}")
            };
            ats.push(*at);
        }
        assert_eq!(ats.len(), 1 + bare);
        assert_eq!(ats[0], None);
        assert!(ats[1..].iter().all(|a| matches!(a, Some(Entity::Face(_)))));
    }
}

/// A cube of a thousandth of a millimetre states the box its corners reach. The certified box the
/// caller has of it is wider by the zone, more than 0.5 % of it: that is no difference, a corner
/// 0.001 mm off is.
#[test]
fn a_very_small_parts_box_matches() {
    let cube = block([1e-3; 3]);
    let report = open(&part(&[&cube], ItemValidation::default())).compare();
    let boxes: Vec<Outcome> = stated(&report)
        .into_iter()
        .filter(|s| s.1 == Kind::BoundingBox)
        .map(|s| s.2)
        .collect();
    assert_eq!(boxes, [Outcome::Matches]);
    let ends = [[0.0; 3], [2e-3, 1e-3, 1e-3]].map(|c| point("bounding box corner point", c));
    let defined = format!("#9020={};\n#9021={};\n", ends[0], ends[1]);
    let entities = property(anchors(&[&cube]), "#9020,#9021", &defined);
    let report = open(&stating(&[&cube], &entities)).compare();
    assert!(matches!(stated_outcome(&report), Outcome::Differs { .. }));
}

/// An aspect of the block 10 x 20 x 30 that names a face of it by the shell it is in, by an
/// oriented face, or by a usage, in simple and in complex instances: the area of the face, 200,
/// 300 or 600 mm², is found.
/// Where one of the lists does not read, the total of the others is not the value: nothing is
/// checked.
#[test]
fn a_list_that_does_not_read_gives_no_total_of_the_rest() {
    let body = block([10.0, 20.0, 30.0]);
    let [shape, context, mm] = anchors(&[&body]);
    let plain = stating(&[&body], "");
    let ex = scx_p21::parse(&plain).unwrap().exchange;
    let faces = all(&ex, "ADVANCED_FACE");
    let (face, other) = (faces[0], faces[1]);
    let rep = the(&plain, "ADVANCED_BREP_SHAPE_REPRESENTATION");
    let size = |id: u64| {
        let opened = open(&part(&[&body], ItemValidation::ALL));
        opened.sizes[&id]
    };
    let (one, two) = (size(face), size(other));
    let of = |value: f64, usage: &str, entities: &str| {
        let entities = format!(
            "#9030=SHAPE_ASPECT('','',#{shape},.F.);\n#9020={};\n{usage}{entities}",
            area(value)
        );
        let entities = property([9030, context, mm], "#9020", &entities);
        stated_outcome(&open(&stating(&[&body], &entities)).compare())
    };
    let usage = |items: &str| {
        format!(
            "#9031=ITEM_IDENTIFIED_REPRESENTATION_USAGE('','',#9030,#{rep},\
             SET_REPRESENTATION_ITEM(({items})));\n"
        )
    };
    // What reads.
    let shell = format!("#9032=OPEN_SHELL('',(#{other}));\n");
    let complex = format!(
        "#9032=( CONNECTED_FACE_SET((#9033)) OPEN_SHELL() REPRESENTATION_ITEM('') \
         TOPOLOGICAL_REPRESENTATION_ITEM() );\n\
         #9033=( FACE(*) ORIENTED_FACE(#{other},.T.) REPRESENTATION_ITEM('') \
         TOPOLOGICAL_REPRESENTATION_ITEM() );\n"
    );
    let oriented =
        format!("#9032=OPEN_SHELL('',(#9033));\n#9033=ORIENTED_FACE('',*,#{other},.T.);\n");
    let both = usage(&format!("#{face},#9032"));
    for more in [&shell, &complex, &oriented] {
        assert_eq!(of(one + two, &both, more), Outcome::Matches, "{more}");
    }
    let complex_usage = format!(
        "#9031=( GEOMETRIC_ITEM_SPECIFIC_USAGE() \
         ITEM_IDENTIFIED_REPRESENTATION_USAGE('','',#9030,#{rep},#{face}) );\n"
    );
    assert_eq!(of(one, &complex_usage, ""), Outcome::Matches);
    // A drawing's link to the aspect is no usage of geometry.
    let drawn = format!(
        "#9036=( DRAUGHTING_MODEL_ITEM_ASSOCIATION() \
         ITEM_IDENTIFIED_REPRESENTATION_USAGE('','',#9030,#{rep},#{context}) );\n"
    );
    assert_eq!(of(one, &complex_usage, &drawn), Outcome::Matches);
    let link = format!(
        "#9040=PROPERTY_DEFINITION('','',#9030);\n#9041=SHAPE_REPRESENTATION('',(#{face}),#{context});\n\
         #9042=( PROPERTY_DEFINITION_REPRESENTATION(#9040,#9041) SHAPE_DEFINITION_REPRESENTATION() );\n"
    );
    assert_eq!(of(one, "", &link), Outcome::Matches);
    // What does not: the face that does has the area stated.
    let unreadable = |entity| not(Why::Unreadable { entity });
    for shell in [
        "OPEN_SHELL('',$)",
        "OPEN_SHELL('')",
        "( CONNECTED_FACE_SET($) OPEN_SHELL() REPRESENTATION_ITEM('') )",
    ] {
        let more = format!("#9032={shell};\n");
        assert_eq!(of(one, &both, &more), unreadable(9032), "{shell}");
    }
    let short = "#9035=ITEM_IDENTIFIED_REPRESENTATION_USAGE('','',#9030);\n";
    let good = usage(&format!("#{face}"));
    assert_eq!(of(one, &good, short), unreadable(9030));
    let link = "#9040=PROPERTY_DEFINITION('','',#9030);\n\
                #9042=SHAPE_DEFINITION_REPRESENTATION(#9040,$);\n";
    assert_eq!(of(one, &good, link), unreadable(9030));
}

/// The members of a shell an aspect names are compared where they are faces alone. An edge of the
/// block 10 x 20 x 30 in it, by itself or turned by an oriented face, has a length, which the
/// caller measured for another aspect that names the edge; it is no area of as many mm².
#[test]
fn a_shells_member_that_is_no_face_has_no_area() {
    let body = block([10.0, 20.0, 30.0]);
    let [shape, context, mm] = anchors(&[&body]);
    let plain = stating(&[&body], "");
    let ex = scx_p21::parse(&plain).unwrap().exchange;
    let edge = all(&ex, "EDGE_CURVE")[0];
    let rep = the(&plain, "ADVANCED_BREP_SHAPE_REPRESENTATION");
    let size = open(&part(&[&body], ItemValidation::ALL)).sizes[&edge];
    for (member, entities) in [
        (edge, String::new()),
        (9033, format!("#9033=ORIENTED_FACE('',*,#{edge},.T.);\n")),
    ] {
        let entities = format!(
            "#9030=SHAPE_ASPECT('','',#{shape},.F.);\n#9020={};\n\
             #9031=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#9030,#{rep},#9032);\n\
             #9032=OPEN_SHELL('',(#{member}));\n{entities}\
             #9130=SHAPE_ASPECT('','',#{shape},.F.);\n#9120={};\n\
             #9131=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#9130,#{rep},#{edge});\n\
             #9100=PROPERTY_DEFINITION('geometric validation property','',#9130);\n\
             #9101=REPRESENTATION('',(#9120),#{context});\n\
             #9102=PROPERTY_DEFINITION_REPRESENTATION(#9100,#9101);\n",
            area(size),
            length(size, mm)
        );
        let entities = property([9030, context, mm], "#9020", &entities);
        let opened = open(&stating(&[&body], &entities));
        assert_eq!(opened.sizes.get(&edge), Some(&size));
        assert_eq!(
            stated(&opened.compare()),
            [
                (On::Aspect(9030), Kind::Area, not(Why::Item { item: edge })),
                (On::Aspect(9130), Kind::Length, Outcome::Matches),
            ]
        );
    }
}

/// A part's box rests on no integral. It is written beside totals that are left out, here for a
/// cone whose area has no bound at its apex, and is said to be missing where it was not found
/// either: with a budget of one unit of work nothing is measured.
#[test]
fn a_parts_box_does_not_go_by_its_totals() {
    let body = gaps_inside(round_in_a_cube(true), false);
    let parts = [Part {
        name: "part",
        bodies: vec![Body::new("body", &body)],
        ..Part::default()
    }];
    let opts = WriteOptions::default();
    let w = run(|cx| write(&parts, 0, &opts, cx)).unwrap();
    let [(0, Omitted::Inexact(v))] = &w.omitted[..] else {
        panic!("{:?}", w.omitted)
    };
    assert!(w.validation.is_empty());
    assert_eq!(v.bounding_box, Some([[0.0; 3], [10.0; 3]]));
    let report = open(&w.into_parts().0.text).compare();
    let [(On::Part(_), Kind::BoundingBox, Outcome::Matches)] = stated(&report)[..] else {
        panic!("{report:?}")
    };
    // A curved side takes work to box.
    let ends = [Point2::new(0.0, 0.0), Point2::new(10.0, 0.0)];
    let curved = Segment::Cubic {
        start: ends[1],
        c1: Point2::new(9.0, 3.0),
        c2: Point2::new(2.0, 4.0),
        end: ends[0],
    };
    let body = run(|cx| {
        let sides = vec![Segment::line(ends[0], ends[1]), curved];
        let region = Region::new(sides, vec![], cx.doc.resolution()).unwrap();
        scx_make::sheet(&[region], &at([0.0; 3]), cx)
    })
    .unwrap()
    .body;
    let parts = [Part {
        name: "part",
        bodies: vec![Body::new("body", &body)],
        ..Part::default()
    }];
    let w = run(|cx| cx.metered(&mut Budget::new(1), |cx| write(&parts, 0, &opts, cx))).unwrap();
    let [
        (0, Omitted::Mass(MassError::Exhausted { .. })),
        (0, Omitted::Box(BodyqError::Exhausted { .. })),
    ] = &w.omitted[..]
    else {
        panic!("{:?}", w.omitted)
    };
    assert!(!w.into_parts().0.text.contains("bounding box"));
}

/// The wall 1 mm outside a quarter cylinder of radius 5 whose weights are rounded has a box by its
/// base alone, off by more than is stated: it is left out and said to be. The area rests on none
/// of it and stands, and so does every value the file has when it is read.
#[test]
fn a_part_without_a_box_states_its_area() {
    let arc = NurbsCurve::<3>::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        vec![[5.1, 0.3, 0.0], [5.1, 5.3, 0.0], [0.1, 5.3, 0.0]],
        Some(vec![1.0, 0.5f64.sqrt(), 1.0]),
    )
    .unwrap();
    let (along, up) = (Extent1d::new(0.0, 1.0), Extent1d::new(0.0, 10.0));
    let z = Vec3::new(0.0, 0.0, 1.0);
    let arc = Curve::Nurbs(Arc::new(arc));
    let wall = Extrusion::new(&arc, along.unwrap(), z, up.unwrap()).unwrap();
    let wall = Surface::Procedural(Arc::new(Procedural::new(wall).unwrap()));
    let over = Extent2d::from_bounds(0.0, 0.0, 1.0, 10.0).unwrap();
    let body = run(|cx| {
        let (aim, one) = (cx.doc.resolution().approx().mm(), Length::from_mm(1.0));
        let budget = &mut Budget::unlimited();
        let wall = Offset::new(wall, one, over, aim, budget, cx.stop).unwrap();
        let wall = Procedural::new(wall).unwrap();
        let net = wall.net_over(&over).unwrap().0.clone();
        let wall = Surface::Procedural(Arc::new(wall));
        let loops = box_loops(&over).unwrap();
        iso_sheet(&wall, &net, loops, true, budget, *cx.doc)
    })
    .unwrap()
    .0;
    let parts = [Part {
        name: "part",
        bodies: vec![Body::new("body", &body)],
        ..Part::default()
    }];
    let mut opts = WriteOptions::default();
    opts.validation = Some(RelAccuracy::new(1e-4).unwrap());
    let w = run(|cx| write(&parts, 0, &opts, cx)).unwrap();
    let [(0, Omitted::InexactBox { error })] = w.omitted[..] else {
        panic!("{:?}", w.omitted)
    };
    assert!(error > 0.1, "{error}");
    let [v] = &w.validation[..] else {
        panic!("{:?}", w.validation)
    };
    assert_eq!(v.bounding_box, None);
    let area = v.sheet_area.unwrap();
    let truth = 6.0 * std::f64::consts::FRAC_PI_2 * 10.0;
    assert!((area - truth).abs() <= 1e-4 * truth, "{area} for {truth}");
    let text = w.into_parts().0.text;
    assert!(!text.contains("bounding box"));
    let said = stated(&open(&text).compare());
    assert!(said.iter().any(|s| s.1 == Kind::SheetArea));
    assert!(said.iter().all(|s| s.2 == Outcome::Matches), "{said:?}");
}

/// Once the caller's stop is set there is no file. The values that are not measured any more would
/// be left out of one as if they could not be: those of the part, its box, and its items. A body
/// with a void is stopped where the signs of its two shells' volumes are asked: that is no fault
/// of the body.
#[test]
fn a_stopped_write_gives_no_file() {
    let [body, void] = [block([10.0, 20.0, 30.0]), round_in_a_cube(false)];
    let mut items = WriteOptions::default();
    items.item_validation = ItemValidation::ALL;
    let plain = WriteOptions::default().without_validation();
    for (body, opts) in [
        (&body, WriteOptions::default()),
        (&body, items),
        (&body, plain.clone()),
        (&void, plain),
    ] {
        let parts = [Part {
            name: "part",
            bodies: vec![Body::new("body", body)],
            ..Part::default()
        }];
        let written = run(|cx| {
            cx.stop.set();
            write(&parts, 0, &opts, cx)
        });
        let e = written.map(|w| w.omitted.clone()).unwrap_err();
        assert_eq!(e, WriteError::Cancelled);
        assert_eq!(
            (e.kind(), e.name()),
            (ErrorKind::Cancelled, "step_write_cancelled")
        );
    }
}

/// A surface model of a closed shell and an open one, a box's surface of 2200 mm² and a sheet of
/// 600 mm² beside it, comes in as a body for each, and the figures of the part and of the model
/// are those of both. When the caller has nothing of one of its shells, no total of the others is
/// given for it.
#[test]
fn a_surface_model_of_several_shells_is_all_of_them() {
    let solid = block([10.0, 20.0, 30.0]);
    let mut draft = solid.edit();
    for r in solid.regions().filter(|r| r.is_solid()) {
        draft.region_mut(r.id()).unwrap().solid = false;
    }
    let closed = draft.finish(&scx_brep::Document::default()).unwrap().0;
    let flat = sheet(&at([0.0, 0.0, 50.0]), [20.0, 30.0]);
    let bodies = [&closed, &flat];
    let text = stating(&bodies, "");
    let ex = scx_p21::parse(&text).unwrap().exchange;
    let [a, b] = all(&ex, "SHELL_BASED_SURFACE_MODEL")[..] else {
        panic!("{text}")
    };
    let [c, o] = [the(&text, "CLOSED_SHELL"), the(&text, "OPEN_SHELL")];
    let rep = the(&text, "MANIFOLD_SURFACE_SHAPE_REPRESENTATION");
    let [shape, context, mm] = anchors(&bodies);
    // The first model has both shells, and the second is in no representation.
    let one = |text: &str| {
        let text = text.replace(&format!("(#{c}));"), &format!("(#{c},#{o}));"));
        text.replace(&format!("#{a},#{b},"), &format!("#{a},"))
    };
    let value = area(2800.0).replace("'surface", "'independent surface");
    let entities = format!(
        "#9030=SHAPE_ASPECT('','',#{shape},.F.);\n#9020={value};\n\
         #9031=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#9030,#{rep},#{a});\n\
         #9043=PROPERTY_DEFINITION('geometric validation property','',#{shape});\n\
         #9044=PROPERTY_DEFINITION_REPRESENTATION(#9043,#9001);\n"
    );
    let text = stating(&bodies, &property([9030, context, mm], "#9020", &entities));
    let mut opened = open(&one(&text));
    assert_eq!(opened.import.built.len(), 2);
    let right = |on| (on, Kind::SheetArea, Outcome::Matches);
    let of_both = stated(&opened.compare());
    let [(On::Aspect(9030), ..), (part @ On::Part(_), ..)] = of_both[..] else {
        panic!("{of_both:?}")
    };
    assert_eq!(of_both, [right(On::Aspect(9030)), right(part)]);

    // A caller that reads the shells and not the model.
    let items = &mut opened.parts[0].items;
    let kinds: Vec<bool> = items
        .iter()
        .map(|i| opened.import.built[i.body.unwrap()].body.faces().len() == 1)
        .collect();
    for (item, open) in items.iter_mut().zip(kinds) {
        item.item = if open { o } else { c };
    }
    assert_eq!(stated(&opened.compare()), of_both);
    opened.parts[0].items.retain(|i| i.item == c);
    assert_eq!(stated(&opened.compare())[0].2, not(Why::Item { item: o }));
}

/// The corners the writer states and how far off they may be, what it left out, and the answers a
/// reader has for the box.
type Boxed = (Option<[[f64; 3]; 2]>, f64, Vec<Omitted>, Vec<Outcome>);

/// The part of `body`, written: what the writer says of its box, and whether a reader finds the
/// box right.
fn boxed(body: &Brep) -> Boxed {
    let parts = [Part {
        name: "part",
        bodies: vec![Body::new("body", body)],
        ..Part::default()
    }];
    let w = run(|cx| write(&parts, 0, &WriteOptions::default(), cx)).unwrap();
    let omitted = w.omitted.iter().map(|o| o.1.clone()).collect();
    let (corners, error) = (
        w.validation[0].bounding_box,
        w.validation[0].bounding_box_error,
    );
    let report = open(&w.into_parts().0.text).compare();
    let read = stated(&report).into_iter();
    let read = read.filter(|s| s.1 == Kind::BoundingBox).map(|s| s.2);
    (corners, error, omitted, read.collect())
}

/// The box of a curved body that stands at a slant is that of its points, with an error that
/// holds, and is right when it is read back; so it is of the same body moved by 2^20 and by 2^29 mm
/// along each axis, where a coordinate has 1e-10 and 1e-7 mm to its last place.
/// - A cylinder of radius 3 and height 10 from the origin along a = (0.48, 0.6, 0.64): on axis i it
///   reaches 3 √(1 - aᵢ²) before the origin, and 10 aᵢ more than that past it.
/// - A torus of radii 8 and 2 about (1, 2, 3) with that axis: 8 √(1 - aᵢ²) + 2 to either side.
/// - The biquadratic net over 20 x 10 mm whose middle control point stands 8 mm out, z = 32 u(1-u)
///   v(1-v), turned about y by the angle of cosine 0.96 and sine 0.28: the height 5.6 u +
///   7.68 u(1-u) at v = 1/2 is largest at u = 1/2 + 5.6 / 15.36, inside the face, and the box of the
///   control points is higher by 4.9 mm. Along x it ends with its edges, at 0 and 19.2.
#[test]
fn the_box_of_a_slanting_curved_body_is_that_of_its_points() {
    for far in [0.0, 1_048_576.0, 536_870_912.0] {
        let axis = [0.48, 0.6, 0.64];
        let slant = |o: [f64; 3]| frame(o, axis, [0.8, 0.0, -0.6]);
        let across = axis.map(|a: f64| (1.0 - a * a).sqrt());
        let mm = Length::from_mm;
        let rod = run(|cx| scx_make::cylinder(&slant([far; 3]), mm(3.0), mm(10.0), cx));
        let ring = run(|cx| {
            scx_make::torus(
                &slant([1.0 + far, 2.0 + far, 3.0 + far]),
                mm(8.0),
                mm(2.0),
                cx,
            )
        });
        let mut net = Vec::new();
        for (i, x) in [0.0, 10.0, 20.0].into_iter().enumerate() {
            for (j, y) in [0.0, 5.0, 10.0].into_iter().enumerate() {
                let z = if i == 1 && j == 1 { 8.0 } else { 0.0 };
                net.push([0.96 * x - 0.28 * z, y, 0.28 * x + 0.96 * z].map(|x| x + far));
            }
        }
        let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let net = Net::new(3, 3, net).unwrap();
        let net = NurbsSurface::new(knots.clone(), knots, net, None).unwrap();
        let bump = run(|cx| scx_make::nurbs_sheet(net, None, cx));
        let u: f64 = 0.5 + 5.6 / 15.36;
        let around = [0, 1, 2].map(|i| 8.0 * across[i] + 2.0);
        for (body, low, high) in [
            (
                rod.unwrap().body,
                across.map(|c| -3.0 * c),
                [0, 1, 2].map(|i| 10.0 * axis[i] + 3.0 * across[i]),
            ),
            (
                ring.unwrap().body,
                [0, 1, 2].map(|i| (i + 1) as f64 - around[i]),
                [0, 1, 2].map(|i| (i + 1) as f64 + around[i]),
            ),
            (
                bump.unwrap().body,
                [0.0; 3],
                [19.2, 10.0, 5.6 * u + 7.68 * u * (1.0 - u)],
            ),
        ] {
            let (corners, error, omitted, read) = boxed(&body);
            assert!(omitted.is_empty(), "{omitted:?}");
            let off = Value::Box(corners.unwrap().map(|c| c.map(|x| x - far)))
                .distance(Value::Box([low, high]));
            let off = off.unwrap();
            assert!(
                off <= error && error <= 1e-3,
                "{far}: {off} {error} {corners:?}"
            );
            assert_eq!(read, [Outcome::Matches]);
        }
    }
}

/// A cube whose corners are recorded to be off by up to a gap: its box is known no better than that
/// and the zone of 0.00001 mm on each side, a corner √3 times as well. At 10 mm a gap of 0.0004 mm
/// leaves a corner known to 0.00071 mm, which is stated, and one of 0.002 mm does not. At 0.1 mm a
/// reader compares a corner by 0.0001 mm and 0.5 % of the diagonal, 0.000966 mm: a gap of
/// 0.00056 mm, a corner known to 0.000987 mm, is too much for it, though not for 0.001 mm.
#[test]
fn a_box_that_is_not_known_well_enough_is_left_out() {
    let loose = |size: f64, gap: f64| {
        let mut d = block([size; 3]).into_draft();
        let corners: Vec<_> = d.vertices().map(scx_brep::Vertex::id).collect();
        for v in corners {
            d.vertex_mut(v).unwrap().accuracy = Some(Arc::new(Recorded {
                acc: Accuracy::new(Length::from_mm(gap)).unwrap(),
                basis: Basis::Measured,
            }));
        }
        run(|cx| d.finish(cx.doc)).map_err(|u| u.cause).unwrap().0
    };
    for (size, gap, there) in [
        (10.0, 4e-4, true),
        (10.0, 2e-3, false),
        (0.1, 5.6e-4, false),
        (0.1, 3e-4, true),
    ] {
        let (corners, error, omitted, read) = boxed(&loose(size, gap));
        let known = 3.0_f64.sqrt() * (gap + 1e-5);
        if there {
            assert!((error - known).abs() < 1e-3 * known, "{error} {known}");
            assert_eq!(corners, Some([[0.0; 3], [size; 3]]));
            assert_eq!((omitted.len(), read), (0, vec![Outcome::Matches]));
        } else {
            let [Omitted::InexactBox { error }] = omitted[..] else {
                panic!("{omitted:?}")
            };
            assert!((error - known).abs() < 1e-3 * known, "{error} {known}");
            assert_eq!((corners, read), (None, vec![]));
        }
    }
}

/// A wrong value inside its limit says how far off it is and that no closer look was taken: 6025
/// mm³ stated of the block of 6000, within 0.5 % of it (30.125). So does one past it, and a value
/// that was not compared says neither.
#[test]
fn a_match_says_within_what_it_was_compared() {
    let body = block([10.0, 20.0, 30.0]);
    let answer = |defined: &str| {
        let entities = property(anchors(&[&body]), "#9020", &format!("#9020={defined};\n"));
        let mut report = open(&stating(&[&body], &entities)).compare();
        report.answers.retain(|a| a.outcome != Outcome::NotStated);
        assert_eq!(report.answers.len(), 1);
        report.answers.remove(0)
    };
    let near = answer(&volume(6025.0));
    assert_eq!(near.outcome, Outcome::Matches);
    let compared = near.compared.unwrap();
    assert!((compared.off - 25.0).abs() < 1e-6 && (compared.limit - 30.125).abs() < 1e-9);
    assert_eq!(
        near.to_string(),
        "part 'part': its volume is as the file states, compared to within 30.125000 mm³ \
         (25.000000 mm³ off)"
    );
    let past = answer(&volume(6060.0));
    assert!(matches!(past.outcome, Outcome::Differs { .. }));
    let compared = past.compared.unwrap();
    assert!((compared.off - 60.0).abs() < 1e-6 && (compared.limit - 30.3).abs() < 1e-9);
    assert_eq!(answer(&length(5.0, anchors(&[&body])[2])).compared, None);
}

/// A face that an aspect names twice in one usage, and once more in the older way, counts once.
#[test]
fn a_face_named_in_both_ways_counts_once() {
    let body = block([10.0, 20.0, 30.0]);
    let [shape, context, mm] = anchors(&[&body]);
    let plain = stating(&[&body], "");
    let ex = scx_p21::parse(&plain).unwrap().exchange;
    let face = all(&ex, "ADVANCED_FACE")[0];
    let rep = the(&plain, "ADVANCED_BREP_SHAPE_REPRESENTATION");
    let of = |stated_area: f64| {
        let aspect = format!(
            "#9030=SHAPE_ASPECT('','',#{shape},.F.);\n\
             #9031=ITEM_IDENTIFIED_REPRESENTATION_USAGE('','',#9030,#{rep},SET_REPRESENTATION_ITEM((#{face},#{face})));\n\
             #9032=PROPERTY_DEFINITION('','Shape for Validation Properties',#9030);\n\
             #9033=SHAPE_REPRESENTATION('',(#{face}),#{context});\n\
             #9034=SHAPE_DEFINITION_REPRESENTATION(#9032,#9033);\n#9020={};\n",
            area(stated_area)
        );
        let entities = property([9030, context, mm], "#9020", &aspect);
        let opened = open(&stating(&[&body], &entities));
        (opened.sizes[&face], stated_outcome(&opened.compare()))
    };
    let once = of(200.0).0;
    assert_eq!(of(once).1, Outcome::Matches);
    assert!(matches!(of(2.0 * once).1, Outcome::Differs { .. }));
}

/// Sizes that are numbers and add up to none a number holds are not compared.
#[test]
fn sizes_that_add_up_to_no_number_are_not_compared() {
    let body = block([10.0, 20.0, 30.0]);
    let [shape, context, mm] = anchors(&[&body]);
    let plain = stating(&[&body], "");
    let ex = scx_p21::parse(&plain).unwrap().exchange;
    let faces = all(&ex, "ADVANCED_FACE");
    let rep = the(&plain, "ADVANCED_BREP_SHAPE_REPRESENTATION");
    let aspect = format!(
        "#9030=SHAPE_ASPECT('','',#{shape},.F.);\n\
         #9031=ITEM_IDENTIFIED_REPRESENTATION_USAGE('','',#9030,#{rep},SET_REPRESENTATION_ITEM((#{},#{})));\n\
         #9020={};\n",
        faces[0],
        faces[1],
        area(200.0)
    );
    let entities = property([9030, context, mm], "#9020", &aspect);
    let mut opened = open(&stating(&[&body], &entities));
    opened.sizes.insert(faces[0], f64::MAX);
    opened.sizes.insert(faces[1], f64::MAX);
    assert_eq!(stated_outcome(&opened.compare()), not(Why::TooLarge));
}

/// A stop that is set before the shells of a hollow block are told apart, by the signs of their
/// volumes, is a stop and no fault of the body.
#[test]
fn a_stop_at_the_shells_of_a_hollow_body_is_a_stop() {
    let inner = validation_files::block_at([3.0; 3], [4.0; 3]);
    let hollow = run(|cx| {
        let op = scx_boolean::BooleanOp::Subtract;
        scx_boolean::boolean(&block([10.0; 3]), &inner, op, cx)
    })
    .unwrap()
    .body;
    let parts = [Part {
        name: "part",
        bodies: vec![Body::new("body", &hollow)],
        ..Part::default()
    }];
    let e = run(|cx| {
        cx.stop.set();
        write(&parts, 0, &WriteOptions::default(), cx)
    });
    assert_eq!(e.map(|w| w.omitted.clone()), Err(WriteError::Cancelled));
}

/// One item that came in as very many bodies, named by very many aspects, is cut off: 1,000 of
/// each would be a million bodies to add up.
#[test]
fn an_item_of_many_bodies_that_many_aspects_name_is_cut_off() {
    let body = block([10.0; 3]);
    let [shape, context, mm] = anchors(&[&body]);
    let plain = stating(&[&body], "");
    let solid = the(&plain, "MANIFOLD_SOLID_BREP");
    let rep = the(&plain, "ADVANCED_BREP_SHAPE_REPRESENTATION");
    let mut entities = property([shape, context, mm], "", "");
    writeln!(entities, "#9020={};", volume(1e6)).unwrap();
    writeln!(entities, "#9003=REPRESENTATION('',(#9020),#{context});").unwrap();
    for i in (10_000..14_000).step_by(4) {
        writeln!(
            entities,
            "#{i}=SHAPE_ASPECT('','',#{shape},.F.);\n\
             #{}=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#{i},#{rep},#{solid});\n\
             #{}=PROPERTY_DEFINITION('geometric validation property','',#{i});\n\
             #{}=PROPERTY_DEFINITION_REPRESENTATION(#{},#9003);",
            i + 1,
            i + 2,
            i + 3,
            i + 2
        )
        .unwrap();
    }
    let mut opened = open(&stating(&[&body], &entities));
    let one = opened.parts[0].items[0];
    opened.parts[0].items = vec![one; 1000];
    let answers = opened.compare().answers;
    assert!(answers.iter().any(|a| a.outcome == not(Why::TooMany)));
}

/// Values past what a number holds the square of, or holds at all, are no match for that.
/// - A box 1e160 mm wide on each side, against a stated one of 1 mm:
///   not the same, whatever is said, and with corners at ±1.7e308 the size itself is past a number,
///   so nothing is said.
/// - Sizes of 1.7e308 mm² against -1.7e308 stated, by a limit of 10 times: the difference and the
///   limit are both past a number.
#[test]
fn values_past_a_number_are_no_match() {
    let body = block([10.0, 20.0, 30.0]);
    let [shape, context, mm] = anchors(&[&body]);
    let low = point("bounding box corner point", [0.0; 3]);
    let high = point("bounding box corner point", [1.0; 3]);
    let defined = format!("#9020={low};\n#9021={high};\n");
    let entities = property([shape, context, mm], "#9020,#9021", &defined);
    let mut opened = open(&stating(&[&body], &entities));
    let mut of = |low: f64, high: f64| {
        let b = Extent3d::from_bounds(low, low, low, high, high, high).unwrap();
        opened.boxes.insert(0, b);
        stated_outcome(&opened.compare())
    };
    assert!(matches!(of(0.0, 1e160), Outcome::Differs { .. }));
    assert_eq!(of(-1.7e308, 1.7e308), not(Why::TooLarge));

    let ex = scx_p21::parse(&stating(&[&body], "")).unwrap().exchange;
    let (face, rep) = (
        all(&ex, "ADVANCED_FACE")[0],
        all(&ex, "ADVANCED_BREP_SHAPE_REPRESENTATION")[0],
    );
    let aspect = format!(
        "#9030=SHAPE_ASPECT('','',#{shape},.F.);\n#9020={};\n\
         #9031=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#9030,#{rep},#{face});\n",
        area(-1.7e308)
    );
    let entities = property([9030, context, mm], "#9020", &aspect);
    let mut opened = open(&stating(&[&body], &entities));
    opened.sizes.insert(face, 1.7e308);
    let of = |limit: f64| {
        let mut limits = Limits::default();
        limits.area = limit;
        stated_outcome(&compare(&opened.ex, &opened.found().within(limits)))
    };
    assert_eq!(of(10.0), not(Why::TooLarge));
    assert_eq!(of(5e-3), not(Why::TooLarge));

    // A distance that a number just holds, but which rounds past it: with the greatest of limits it
    // is within it, and the length found cannot say so.
    let far = [1.718_772_363_573_539e308, 5.268_037_294_352_897e307, 0.0];
    let centre = property(
        [shape, context, mm],
        "#9020",
        &format!("#9020={};\n", point("centre point", far)),
    );
    let opened = open(&stating(&[&body], &centre));
    let mut limits = Limits::default();
    limits.centre = Near::new(f64::MAX, 0.0);
    let report = compare(&opened.ex, &opened.found().within(limits));
    assert_eq!(stated_outcome(&report), not(Why::TooLarge));
}

/// The values of a part, its body, its faces and its edges are found where each property says what
/// it is of in its name and that it is a check in its description, as NIST `stc_09` states those of
/// its shape aspects: the same bodies are asked for, the same faces and edges measured and the same
/// answers given. A wrong one of a body, a face and an edge differs.
#[test]
fn values_of_aspects_described_as_checks_are_compared() {
    let block = block([10.0, 20.0, 30.0]);
    let text = part(&[&block], ItemValidation::ALL);
    let (other, n) = described(&text, "geometric");
    // Each value has a property: four of the part, three of its body, one of a face or an edge.
    assert_eq!(n, 4 + 3 + 6 + 12);
    let (as_named, as_described) = (open(&text), open(&other));
    assert_eq!(as_described.sizes, as_named.sizes);
    assert_eq!(as_described.sizes.len(), 6 + 12);
    let bodies = |o: &Opened| needed(&o.ex, &o.parts, Some(&o.import.read.products));
    assert_eq!(bodies(&as_described), bodies(&as_named));
    assert_eq!(bodies(&as_described), [0]);
    let report = as_described.compare();
    assert_eq!(report, as_named.compare());
    assert_eq!(report.answers.len(), 4 + 3 + 6 + 12);
    assert_eq!(report.outcome(), Outcome::Matches);

    let anchors = anchors(&[&block]);
    let [shape, _, mm] = anchors;
    let written = stating(&[&block], "");
    let ex = scx_p21::parse(&written).unwrap().exchange;
    let first = |name: &str| all(&ex, name)[0];
    for (item, value, kind) in [
        ("MANIFOLD_SOLID_BREP", volume(7000.0), Kind::Volume),
        ("ADVANCED_FACE", area(1.0), Kind::Area),
        ("EDGE_CURVE", length(1.0, mm), Kind::Length),
    ] {
        let item = first(item);
        let aspect = format!(
            "#9020={value};\n#9030=SHAPE_ASPECT('','',#{shape},.F.);\n\
             #9031=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#9030,{},#{item});\n",
            format_args!("#{}", the(&written, "ADVANCED_BREP_SHAPE_REPRESENTATION")),
        );
        let [_, context, mm] = anchors;
        let entities = property([9030, context, mm], "#9020", &aspect);
        let (entities, n) = described(&entities, "geometric");
        assert_eq!(n, 1);
        let report = open(&stating(&[&block], &entities)).compare();
        let [(On::Aspect(9030), of, Outcome::Differs { .. })] = stated(&report)[..] else {
            panic!("{kind:?}: {report:?}")
        };
        assert_eq!(of, kind);
    }
}
