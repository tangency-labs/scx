// Written for solidcorex. Apache-2.0.
//! Free curves and face based surface models (scx issue 427, step 3): the sets of curves of a
//! part come back as curves and points with their part, name and colour, and a
//! `FACE_BASED_SURFACE_MODEL` as sheets. The files are written by hand, so that every length
//! and place is known, or by the crate and changed.

#![allow(
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::f64::consts::PI;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_curve::Curve;
use scx_mass::{RelAccuracy, area};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_p21::units::Units;
use scx_p21::{Exchange, parse};
use scx_step::curves::{MAX_CURVE_SETS, MAX_CURVES};
use scx_step::write::{Body, WriteOptions, write_bodies};
use scx_step::{
    BuildError, ClosedModels, CurvePiece, CurveSet, CurveSetKind, GeomCause, Import, ImportWarning,
    Imported, ReadOptions, SolidOrSheet, World, import, read,
};

fn run<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// A file with `records` in its DATA section: millimetres and degrees in context #14, inches
/// in #19, no units in #13, one part `p` (definition #7) whose representation is #20, the origin
/// #100 and the placement #101 there.
fn file(records: &str) -> Exchange {
    let text = format!(
        "ISO-10303-21;
HEADER;
FILE_DESCRIPTION((''),'2;1');
FILE_NAME('part','2026-01-01T00:00:00',(''),(''),'','','');
FILE_SCHEMA(('AUTOMOTIVE_DESIGN {{ 1 0 10303 214 1 1 1 1 }}'));
ENDSEC;
DATA;
#1=APPLICATION_CONTEXT('automotive design');
#3=PRODUCT_CONTEXT('',#1,'mechanical');
#4=PRODUCT_DEFINITION_CONTEXT('part definition',#1,'design');
#5=PRODUCT('p','p','',(#3));
#6=PRODUCT_DEFINITION_FORMATION('','',#5);
#7=PRODUCT_DEFINITION('design','',#6,#4);
#8=PRODUCT_DEFINITION_SHAPE('','',#7);
#9=SHAPE_DEFINITION_REPRESENTATION(#8,#20);
#10=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));
#11=(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.));
#12=(CONVERSION_BASED_UNIT('DEGREE',#15)NAMED_UNIT(#21)PLANE_ANGLE_UNIT());
#13=(GEOMETRIC_REPRESENTATION_CONTEXT(3)REPRESENTATION_CONTEXT('',''));
#14=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNIT_ASSIGNED_CONTEXT((#10,#12))\
REPRESENTATION_CONTEXT('',''));
#15=PLANE_ANGLE_MEASURE_WITH_UNIT(PLANE_ANGLE_MEASURE(0.017453292519943295),#11);
#16=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#10);
#17=DIMENSIONAL_EXPONENTS(1.,0.,0.,0.,0.,0.,0.);
#18=(CONVERSION_BASED_UNIT('INCH',#16)LENGTH_UNIT()NAMED_UNIT(#17));
#19=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNIT_ASSIGNED_CONTEXT((#18,#11))\
REPRESENTATION_CONTEXT('',''));
#21=DIMENSIONAL_EXPONENTS(0.,0.,0.,0.,0.,0.,0.);
#100=CARTESIAN_POINT('',(0.,0.,0.));
#101=AXIS2_PLACEMENT_3D('',#100,$,$);
{records}
ENDSEC;
END-ISO-10303-21;
"
    );
    parse(&text).unwrap().exchange
}

fn read_in(ex: &Exchange) -> Imported {
    read(ex, &ReadOptions::default()).unwrap()
}

fn imported(ex: &Exchange) -> Import {
    run(|cx| import(ex, &ReadOptions::default(), cx)).unwrap()
}

/// The one set of the part whose items are `items`, in a wireframe representation in `context`.
fn set_in(context: usize, items: &str, records: &str) -> CurveSet {
    let got = imported(&file(&format!(
        "#20=GEOMETRICALLY_BOUNDED_WIREFRAME_SHAPE_REPRESENTATION('',(#101,#30),#{context});
#30=GEOMETRIC_CURVE_SET('set',({items}));
{records}"
    )));
    let [set] = &got.curves[..] else {
        panic!("{got:?}")
    };
    set.clone()
}

fn xyz(p: Point3) -> [f64; 3] {
    [p.x, p.y, p.z]
}

fn near(p: Point3, q: [f64; 3]) -> bool {
    (0..3).all(|k| (xyz(p)[k] - q[k]).abs() < 1e-9)
}

/// The points a curve starts from, passes in the middle of each piece, and ends at.
fn way(pieces: &[CurvePiece]) -> Vec<[f64; 3]> {
    let mut out = vec![xyz(pieces[0].ends()[0])];
    for p in pieces {
        let [first, last] = p.ends();
        assert!(near(first, *out.last().unwrap()), "{first:?} after {out:?}");
        out.push(xyz(p.curve.point(p.range.mid())));
        out.push(xyz(last));
    }
    out
}

fn assert_way(pieces: &[CurvePiece], want: &[[f64; 3]], what: &str) {
    let got = way(pieces);
    let same = got.len() == want.len()
        && got
            .iter()
            .zip(want)
            .all(|(g, w)| (0..3).all(|k| (g[k] - w[k]).abs() < 1e-9));
    assert!(same, "{what}: {got:?}, not {want:?}");
}

fn surface_area(b: &Brep) -> f64 {
    let accuracy = RelAccuracy::new(1e-9).unwrap();
    let (mut scratch, mut budget) = (Scratch::default(), Budget::unlimited());
    let got = area(b, accuracy, &mut scratch, &mut budget, &Stop::new());
    got.unwrap().value
}

/// Each kind of curve a set may hold comes back as its pieces, bounded and run as ISO 10303-42
/// says: trims by parameter (a conic's in the file's degrees, a line's along its vector) and by
/// point, against the basis, round the start of a closed curve, one in another, and replicas,
/// surface curves and composite curves of such.
#[test]
fn every_curve_comes_back_as_the_piece_it_is() {
    const RECORDS: &str = "#40=CIRCLE('',#101,2.);
#41=DIRECTION('',(1.,0.,0.));
#42=VECTOR('',#41,2.);
#43=LINE('',#100,#42);
#44=CARTESIAN_POINT('',(1.,0.,0.));
#45=CARTESIAN_POINT('',(1.,1.,0.));
#46=CARTESIAN_POINT('',(0.,1.,0.));
#47=POLYLINE('',(#100,#44,#45,#46,#100));
#48=CARTESIAN_POINT('',(0.,2.,0.));
#49=CARTESIAN_POINT('',(2.,0.,0.));
#50=TRIMMED_CURVE('',#40,(PARAMETER_VALUE(0.)),(PARAMETER_VALUE(90.)),.T.,.PARAMETER.);
#51=TRIMMED_CURVE('',#43,(PARAMETER_VALUE(0.)),(PARAMETER_VALUE(1.)),.T.,.PARAMETER.);
#52=CARTESIAN_TRANSFORMATION_OPERATOR_3D('',$,$,#46,2.,$);
#53=PLANE('',#101);
#54=COMPOSITE_CURVE_SEGMENT(.CONTINUOUS.,.T.,#51);
#55=COMPOSITE_CURVE_SEGMENT(.DISCONTINUOUS.,.T.,#50);
#56=COMPOSITE_CURVE_SEGMENT(.CONTINUOUS.,.F.,#50);
#57=COMPOSITE_CURVE_SEGMENT(.DISCONTINUOUS.,.F.,#51);
#58=COMPOSITE_CURVE('',(#54,#55),.F.);
#59=TRIMMED_CURVE('',#40,(PARAMETER_VALUE(0.)),(PARAMETER_VALUE(90.)),.F.,.PARAMETER.);\n";
    let r = 2.0_f64.sqrt();
    let quarter = [[2.0, 0.0, 0.0], [r, r, 0.0], [0.0, 2.0, 0.0]];
    let far = [[2.0, 0.0, 0.0], [-r, -r, 0.0], [0.0, 2.0, 0.0]];
    let along = [[0.0; 3], [1.0, 0.0, 0.0], [2.0, 0.0, 0.0]];
    let (mut back, mut along_back) = (quarter, along);
    back.reverse();
    along_back.reverse();
    let point = |x: f64, y: f64| [x, y, 0.0];
    let trimmed = |of: usize, from: &str, to: &str, sense: &str| {
        format!("TRIMMED_CURVE('',#{of},({from}),({to}),.{sense}.,.CARTESIAN.)")
    };
    let at = |t: f64| format!("PARAMETER_VALUE({t:?})");
    for (curve, want) in [
        (
            "CIRCLE('',#101,2.)".to_owned(),
            vec![point(2.0, 0.0), point(-2.0, 0.0), point(2.0, 0.0)],
        ),
        (
            "ELLIPSE('',#101,3.,1.)".to_owned(),
            vec![point(3.0, 0.0), point(-3.0, 0.0), point(3.0, 0.0)],
        ),
        (trimmed(40, &at(0.0), &at(90.0), "T"), quarter.to_vec()),
        (trimmed(40, "#49", "#48", "T"), quarter.to_vec()),
        (
            trimmed(40, "#49,PARAMETER_VALUE(45.)", "#48", "T"),
            quarter.to_vec(),
        ),
        (trimmed(40, "#49", "#48", "F"), far.to_vec()),
        (
            trimmed(40, &at(270.0), &at(90.0), "T"),
            vec![point(0.0, -2.0), point(2.0, 0.0), point(0.0, 2.0)],
        ),
        (
            trimmed(40, "#49", "#49", "T"),
            vec![point(2.0, 0.0), point(-2.0, 0.0), point(2.0, 0.0)],
        ),
        (
            trimmed(43, &at(1.0), &at(3.0), "T"),
            vec![point(2.0, 0.0), point(4.0, 0.0), point(6.0, 0.0)],
        ),
        (
            trimmed(43, &at(3.0), &at(1.0), "F"),
            vec![point(6.0, 0.0), point(4.0, 0.0), point(2.0, 0.0)],
        ),
        (trimmed(43, "#100", "#49", "T"), along.to_vec()),
        (trimmed(50, "#49", "#48", "T"), quarter.to_vec()),
        // Under a basis that runs the other way, `.T.` is down the circle's angle.
        (trimmed(59, "#49", "#48", "T"), far.to_vec()),
        (
            "POLYLINE('',(#100,#44,#45))".to_owned(),
            vec![point(0.0, 0.0), point(1.0, 0.0), point(1.0, 1.0)],
        ),
        (
            trimmed(47, &at(0.5), &at(1.5), "T"),
            vec![point(0.5, 0.0), point(1.0, 0.0), point(1.0, 0.5)],
        ),
        (
            trimmed(47, &at(3.0), &at(1.0), "T"),
            vec![
                point(0.0, 1.0),
                point(0.0, 0.5),
                point(0.0, 0.0),
                point(0.5, 0.0),
                point(1.0, 0.0),
            ],
        ),
        (
            trimmed(47, &at(1.0), &at(3.0), "F"),
            vec![
                point(1.0, 0.0),
                point(0.5, 0.0),
                point(0.0, 0.0),
                point(0.0, 0.5),
                point(0.0, 1.0),
            ],
        ),
        (
            "B_SPLINE_CURVE_WITH_KNOTS('',2,(#100,#44,#45),.UNSPECIFIED.,.F.,.F.,(3,3),(0.,1.),\
             .UNSPECIFIED.)"
                .to_owned(),
            vec![point(0.0, 0.0), point(0.75, 0.25), point(1.0, 1.0)],
        ),
        // Twice as large, from (0, 1, 0).
        (
            "CURVE_REPLICA('',#50,#52)".to_owned(),
            vec![
                point(4.0, 1.0),
                point(2.0 * r, 1.0 + 2.0 * r),
                point(0.0, 5.0),
            ],
        ),
        (
            "SURFACE_CURVE('',#50,(#53),.CURVE_3D.)".to_owned(),
            quarter.to_vec(),
        ),
        (
            "COMPOSITE_CURVE('',(#54,#55),.F.)".to_owned(),
            [&along[..], &quarter[1..]].concat(),
        ),
        (
            "COMPOSITE_CURVE('',(#56,#57),.F.)".to_owned(),
            [&back[..], &along_back[1..]].concat(),
        ),
        (
            "COMPOSITE_CURVE('',(#60),.F.);\n#60=COMPOSITE_CURVE_SEGMENT(.DISCONTINUOUS.,.F.,#58)"
                .to_owned(),
            [&along[..], &quarter[1..]]
                .concat()
                .into_iter()
                .rev()
                .collect(),
        ),
    ] {
        let set = set_in(14, "#70", &format!("{RECORDS}#70={curve};"));
        assert_eq!(set.left_out, [], "{curve}");
        assert_eq!(set.curves.len(), 1, "{curve}");
        assert_way(&set.curves[0].pieces, &want, &curve);
    }
}

/// A curve is read in its representation's units: a circle of 2 in, trimmed at radians.
#[test]
fn curves_are_in_the_units_of_their_representation() {
    let set = set_in(
        19,
        "#41,#42",
        "#40=CIRCLE('',#101,2.);
#41=TRIMMED_CURVE('',#40,(PARAMETER_VALUE(0.)),(PARAMETER_VALUE(3.141592653589793)),.T.,.PARAMETER.);
#42=CARTESIAN_POINT('p',(1.,0.,0.));",
    );
    let [arc] = &set.curves[0].pieces[..] else {
        panic!("{set:?}")
    };
    let Curve::Circle(c) = &arc.curve else {
        panic!("{arc:?}")
    };
    assert!((c.radius().mm() - 50.8).abs() < 1e-12);
    assert!((arc.range.length() - PI).abs() < 1e-12);
    assert!(near(set.points[0].point, [25.4, 0.0, 0.0]));
}

/// A drawing in the plane lies in z = 0: points of two coordinates and placements of the plane.
#[test]
fn a_wireframe_of_the_plane_is_read() {
    let got = imported(&file(
        "#20=GEOMETRICALLY_BOUNDED_2D_WIREFRAME_REPRESENTATION('',(#30),#22);
#22=(GEOMETRIC_REPRESENTATION_CONTEXT(2)GLOBAL_UNIT_ASSIGNED_CONTEXT((#10,#11))\
REPRESENTATION_CONTEXT('',''));
#30=GEOMETRIC_CURVE_SET('',(#31,#32,#33));
#31=CIRCLE('',#34,2.);
#32=POLYLINE('',(#33,#35));
#33=CARTESIAN_POINT('',(1.,1.));
#34=AXIS2_PLACEMENT_2D('',#33,#36);
#35=CARTESIAN_POINT('',(3.,1.));
#36=DIRECTION('',(0.,1.));",
    ));
    let [set] = &got.curves[..] else {
        panic!("{got:?}")
    };
    assert_eq!(set.left_out, []);
    let turn = [[1.0, 3.0, 0.0], [1.0, -1.0, 0.0], [1.0, 3.0, 0.0]];
    assert_way(&set.curves[0].pieces, &turn, "circle");
    let run = [[1.0, 1.0, 0.0], [2.0, 1.0, 0.0], [3.0, 1.0, 0.0]];
    assert_way(&set.curves[1].pieces, &run, "polyline");
    assert!(near(set.points[0].point, [1.0, 1.0, 0.0]));
}

/// The same from a context written as a simple instance, whose dimension comes after the two texts
/// it inherits; such a one names no units, so the caller gives them.
#[test]
fn a_wireframe_of_the_plane_is_read_from_a_simple_context() {
    let ex = file(
        "#20=GEOMETRICALLY_BOUNDED_2D_WIREFRAME_REPRESENTATION('',(#30),#22);
#22=GEOMETRIC_REPRESENTATION_CONTEXT('','',2);
#30=GEOMETRIC_CURVE_SET('',(#31));
#31=CIRCLE('',#34,2.);
#33=CARTESIAN_POINT('',(1.,1.));
#34=AXIS2_PLACEMENT_2D('',#33,#36);
#36=DIRECTION('',(0.,1.));",
    );
    let opts = ReadOptions::default().assuming_units(Units { len: 1.0, ang: 1.0 });
    let got = run(|cx| import(&ex, &opts, cx)).unwrap();
    let [set] = &got.curves[..] else {
        panic!("{got:?}")
    };
    assert_eq!(set.left_out, []);
    let turn = [[1.0, 3.0, 0.0], [1.0, -1.0, 0.0], [1.0, 3.0, 0.0]];
    assert_way(&set.curves[0].pieces, &turn, "circle");
}

/// The wireframe models: edges between their vertices, each once however many loops use it, a
/// part of an edge, a loop of points, and lone vertices.
#[test]
fn wireframe_models_come_back_as_edges_and_vertices() {
    const RECORDS: &str = "#40=CIRCLE('',#101,2.);
#41=CARTESIAN_POINT('',(2.,0.,0.));
#42=CARTESIAN_POINT('',(0.,2.,0.));
#43=VERTEX_POINT('v',#41);
#44=VERTEX_POINT('w',#42);
#45=EDGE_CURVE('arc',#43,#44,#40,.T.);
#46=EDGE_CURVE('back',#44,#43,#40,.T.);
#47=ORIENTED_EDGE('',*,*,#45,.T.);
#48=ORIENTED_EDGE('',*,*,#45,.F.);
#49=ORIENTED_EDGE('',*,*,#46,.T.);
#50=CARTESIAN_POINT('',(1.4142135623730951,1.4142135623730951,0.));
#51=VERTEX_POINT('m',#50);
#52=SUBEDGE('half',#43,#51,#45);
#53=EDGE('no curve',#43,#44);\n";
    let model = |kind: &str, repr: &str, records: &str| {
        let got = imported(&file(&format!(
            "#20={repr}('',(#101,#30),#14);\n#30={kind};\n{RECORDS}{records}"
        )));
        let [set] = &got.curves[..] else {
            panic!("{got:?}")
        };
        assert_eq!(got.read.report.warnings, [ImportWarning::NoBodies]);
        set.clone()
    };
    let r = 2.0_f64.sqrt();
    let set = model(
        "EDGE_BASED_WIREFRAME_MODEL('',(#60,#61))",
        "EDGE_BASED_WIREFRAME_SHAPE_REPRESENTATION",
        "#60=CONNECTED_EDGE_SET('',(#45,#46));\n#61=CONNECTED_EDGE_SET('',(#48,#52,#53));",
    );
    assert_eq!(set.kind, CurveSetKind::Edges);
    let names: Vec<(u64, &str)> = set.curves.iter().map(|c| (c.entity, &c.name[..])).collect();
    assert_eq!(names, [(45, "arc"), (46, "back"), (52, "half")]);
    let arc = [[2.0, 0.0, 0.0], [r, r, 0.0], [0.0, 2.0, 0.0]];
    assert_way(&set.curves[0].pieces, &arc, "arc");
    let back = [[0.0, 2.0, 0.0], [-r, -r, 0.0], [2.0, 0.0, 0.0]];
    assert_way(&set.curves[1].pieces, &back, "back");
    let [x, y] = [2.0 * fmath::cos(PI / 8.0), 2.0 * fmath::sin(PI / 8.0)];
    let half = [[2.0, 0.0, 0.0], [x, y, 0.0], [r, r, 0.0]];
    assert_way(&set.curves[2].pieces, &half, "half");
    assert_eq!(set.left_out.len(), 1);
    assert_eq!(set.left_out[0].0, 53);

    let set = model(
        "SHELL_BASED_WIREFRAME_MODEL('',(#60,#61))",
        "SHELL_BASED_WIREFRAME_SHAPE_REPRESENTATION",
        "#60=WIRE_SHELL('',(#62,#63));
#61=VERTEX_SHELL('',#64);
#62=EDGE_LOOP('',(#47,#49));
#63=POLY_LOOP('loop',(#100,#41,#42));
#64=VERTEX_LOOP('',#51);",
    );
    assert_eq!(set.kind, CurveSetKind::Shells);
    let entities: Vec<u64> = set.curves.iter().map(|c| c.entity).collect();
    assert_eq!(entities, [45, 46, 63]);
    let [first, last] = set.curves[2].pieces[0].ends();
    assert!(near(first, [0.0; 3]) && near(last, [0.0; 3]));
    assert_eq!(set.points.len(), 1);
    assert_eq!((set.points[0].entity, &set.points[0].name[..]), (51, "m"));
    assert!(near(set.points[0].point, [r, r, 0.0]));
    assert_eq!(set.left_out, []);
}

/// An edge's sense is said of its curve as written, so on a trimmed curve that runs against its
/// basis, also one in another, the edge runs against the basis too: a quarter of a circle, not
/// the other three.
#[test]
fn an_edge_on_a_turned_trimmed_curve_is_the_trimmed_arc() {
    let r = 0.5_f64.sqrt();
    let down = [[1.0, 0.0, 0.0], [r, -r, 0.0], [0.0, -1.0, 0.0]];
    let mut up = down;
    up.reverse();
    // #41 runs down the circle, from #43 to #44.
    for (curve, sense, down_it_goes) in [
        ("#41", "T", true),
        ("#41", "F", false),
        ("#45", "T", true),
        ("#46", "T", false),
        ("#46", "F", true),
        ("#47", "T", true),
        ("#48", "T", true),
    ] {
        let (from, to) = if down_it_goes { (51, 52) } else { (52, 51) };
        let got = imported(&file(&format!(
            "#20=EDGE_BASED_WIREFRAME_SHAPE_REPRESENTATION('',(#30),#14);
#30=EDGE_BASED_WIREFRAME_MODEL('',(#31));
#31=CONNECTED_EDGE_SET('',(#32));
#32=EDGE_CURVE('',#{from},#{to},{curve},.{sense}.);
#40=CIRCLE('',#101,1.);
#41=TRIMMED_CURVE('',#40,(#43),(#44),.F.,.CARTESIAN.);
#43=CARTESIAN_POINT('',(1.,0.,0.));
#44=CARTESIAN_POINT('',(0.,-1.,0.));
#45=TRIMMED_CURVE('',#41,(#43),(#44),.T.,.CARTESIAN.);
#46=TRIMMED_CURVE('',#41,(#44),(#43),.F.,.CARTESIAN.);
#47=CURVE_REPLICA('',#41,#49);
#48=SURFACE_CURVE('',#41,(#50),.CURVE_3D.);
#49=CARTESIAN_TRANSFORMATION_OPERATOR_3D('',$,$,#100,1.,$);
#50=PLANE('',#101);
#51=VERTEX_POINT('',#43);
#52=VERTEX_POINT('',#44);"
        )));
        let set = &got.curves[0];
        assert_eq!(set.left_out, [], "{curve} {sense}");
        let want = if down_it_goes { down } else { up };
        assert_way(&set.curves[0].pieces, &want, &format!("{curve} {sense}"));
    }
}

/// A trimmed curve on a replica runs as the replica does, which runs as its parent: a quarter of a
/// circle where the parent is trimmed against its basis, not the other three. So it is through a
/// second replica, a surface curve and a mirror, which turns the circle over.
#[test]
fn a_trimmed_curve_on_a_replica_of_a_turned_one_is_the_trimmed_arc() {
    let r = 0.5_f64.sqrt();
    let down = [[1.0, 0.0, 0.0], [r, -r, 0.0], [0.0, -1.0, 0.0]];
    let mut up = down;
    up.reverse();
    let over = down.map(|[x, y, z]| [x, -y, z]);
    for (curve, want) in [
        ("TRIMMED_CURVE('',#45,(#43),(#44),.T.,.CARTESIAN.)", down),
        ("TRIMMED_CURVE('',#45,(#44),(#43),.F.,.CARTESIAN.)", up),
        ("TRIMMED_CURVE('',#46,(#43),(#44),.T.,.CARTESIAN.)", down),
        ("TRIMMED_CURVE('',#47,(#43),(#44),.T.,.CARTESIAN.)", down),
        // The replica of one with the sense of its basis, for comparison.
        ("TRIMMED_CURVE('',#48,(#44),(#43),.T.,.CARTESIAN.)", up),
        ("TRIMMED_CURVE('',#53,(#43),(#54),.T.,.CARTESIAN.)", over),
    ] {
        let set = set_in(
            14,
            "#39",
            &format!(
                "#39={curve};
#40=CIRCLE('',#101,1.);
#41=TRIMMED_CURVE('',#40,(#43),(#44),.F.,.CARTESIAN.);
#42=TRIMMED_CURVE('',#40,(#44),(#43),.T.,.CARTESIAN.);
#43=CARTESIAN_POINT('',(1.,0.,0.));
#44=CARTESIAN_POINT('',(0.,-1.,0.));
#45=CURVE_REPLICA('',#41,#49);
#46=CURVE_REPLICA('',#45,#49);
#47=SURFACE_CURVE('',#45,(#50),.CURVE_3D.);
#48=CURVE_REPLICA('',#42,#49);
#49=CARTESIAN_TRANSFORMATION_OPERATOR_3D('',$,$,#100,1.,$);
#50=PLANE('',#101);
#51=DIRECTION('',(1.,0.,0.));
#52=DIRECTION('',(0.,-1.,0.));
#53=CURVE_REPLICA('',#41,#55);
#54=CARTESIAN_POINT('',(0.,1.,0.));
#55=CARTESIAN_TRANSFORMATION_OPERATOR_3D('',#51,#52,#100,1.,#56);
#56=DIRECTION('',(0.,0.,1.));"
            ),
        );
        assert_eq!(set.left_out, [], "{curve}");
        assert_way(&set.curves[0].pieces, &want, curve);
    }
}

/// A parameter on a trimmed curve counts from its first trim on, the way it runs, and on a
/// replica as on its parent (ISO 10303-42): in degrees here, and along a line in lengths of its
/// vector, which is 2 long.
#[test]
fn a_trim_by_parameters_counts_as_the_curve_it_is_on() {
    let arc = |degrees: [f64; 3]| {
        degrees.map(|d| {
            let a = d.to_radians();
            [fmath::cos(a), fmath::sin(a), 0.0]
        })
    };
    let up = |[x, y, z]: [f64; 3]| [2.0 * x, 2.0 * y + 1.0, z];
    let on = |x: [f64; 3]| x.map(|x| [x, 0.0, 0.0]);
    let bent = [[1.5, 0.0, 0.0], [2.0, 0.0, 0.0], [2.0, 0.5, 0.0]];
    for (of, from, to, sense, want) in [
        // On an arc of the circle's own sense, by parameters and by points.
        (41, 0., 45., "T", arc([90., 112.5, 135.])),
        (42, 0., 45., "T", arc([90., 112.5, 135.])),
        (41, 45., 0., "F", arc([135., 112.5, 90.])),
        // On one against it.
        (43, 0., 90., "T", arc([0., -45., -90.])),
        (44, 0., 90., "T", arc([0., -45., -90.])),
        (43, 90., 0., "F", arc([-90., -45., 0.])),
        // On one of these, and through a surface curve.
        (45, 10., 20., "T", arc([-20., -25., -30.])),
        (46, 10., 20., "T", arc([-10., -15., -20.])),
        // On replicas of the circle and of the turned arc: twice as large, 1 up.
        (47, 0., 90., "T", arc([0., 45., 90.]).map(up)),
        (48, 0., 90., "T", arc([0., -45., -90.]).map(up)),
        (47, 0., 360., "T", arc([0., 180., 360.]).map(up)),
        // On a line's piece, and a polyline's.
        (51, 0.5, 1.0, "T", on([3., 3.5, 4.])),
        (52, 0.5, 1.0, "T", on([5., 4.5, 4.])),
        (54, 0.5, 1.5, "T", bent),
    ] {
        let set = set_in(
            14,
            "#39",
            &format!(
                "#39=TRIMMED_CURVE('',#{of},(PARAMETER_VALUE({from:?})),(PARAMETER_VALUE({to:?})),.{sense}.,.PARAMETER.);
#40=CIRCLE('',#101,1.);
#41=TRIMMED_CURVE('',#40,(PARAMETER_VALUE(90.)),(PARAMETER_VALUE(180.)),.T.,.PARAMETER.);
#42=TRIMMED_CURVE('',#40,(#61),(#62),.T.,.CARTESIAN.);
#43=TRIMMED_CURVE('',#40,(PARAMETER_VALUE(0.)),(PARAMETER_VALUE(-90.)),.F.,.PARAMETER.);
#44=TRIMMED_CURVE('',#40,(#60),(#63),.F.,.CARTESIAN.);
#45=TRIMMED_CURVE('',#43,(PARAMETER_VALUE(10.)),(PARAMETER_VALUE(80.)),.T.,.PARAMETER.);
#46=SURFACE_CURVE('',#43,(#64),.CURVE_3D.);
#47=CURVE_REPLICA('',#40,#49);
#48=CURVE_REPLICA('',#43,#49);
#49=CARTESIAN_TRANSFORMATION_OPERATOR_3D('',$,$,#61,2.,$);
#50=LINE('',#100,#65);
#51=TRIMMED_CURVE('',#50,(PARAMETER_VALUE(1.)),(PARAMETER_VALUE(3.)),.T.,.PARAMETER.);
#52=TRIMMED_CURVE('',#50,(#67),(#60),.F.,.CARTESIAN.);
#53=POLYLINE('',(#100,#60,#68,#69));
#54=TRIMMED_CURVE('',#53,(PARAMETER_VALUE(1.)),(PARAMETER_VALUE(3.)),.T.,.PARAMETER.);
#60=CARTESIAN_POINT('',(1.,0.,0.));
#61=CARTESIAN_POINT('',(0.,1.,0.));
#62=CARTESIAN_POINT('',(-1.,0.,0.));
#63=CARTESIAN_POINT('',(0.,-1.,0.));
#64=PLANE('',#101);
#65=VECTOR('',#66,2.);
#66=DIRECTION('',(1.,0.,0.));
#67=CARTESIAN_POINT('',(6.,0.,0.));
#68=CARTESIAN_POINT('',(2.,0.,0.));
#69=CARTESIAN_POINT('',(2.,1.,0.));"
            ),
        );
        let what = format!("#{of} {from} {to} {sense}");
        assert_eq!(set.left_out, [], "{what}");
        assert_way(&set.curves[0].pieces, &want, &what);
    }
}

/// Two parameters that are a whole turn apart are a whole turn, on a replica and on a trimmed
/// curve as on the circle itself, and on more than one of them; so is a turn the other way.
#[test]
fn a_trim_by_parameters_keeps_its_turns() {
    use core::f64::consts::TAU;
    for of in 40..=46 {
        for (from, to, sense) in [(30., 390., "T"), (390., 30., "F"), (0., 360., "T")] {
            let set = set_in(
                14,
                "#39",
                &format!(
                    "#39=TRIMMED_CURVE('',#{of},(PARAMETER_VALUE({from:?})),(PARAMETER_VALUE({to:?})),.{sense}.,.PARAMETER.);
#40=CIRCLE('',#101,1.);
#41=CURVE_REPLICA('',#40,#49);
#42=CURVE_REPLICA('',#41,#48);
#43=TRIMMED_CURVE('',#40,(PARAMETER_VALUE(20.)),(PARAMETER_VALUE(500.)),.T.,.PARAMETER.);
#44=TRIMMED_CURVE('',#41,(PARAMETER_VALUE(500.)),(PARAMETER_VALUE(20.)),.F.,.PARAMETER.);
#45=CURVE_REPLICA('',#44,#48);
#46=SURFACE_CURVE('',#41,(#50),.CURVE_3D.);
#48=CARTESIAN_TRANSFORMATION_OPERATOR_3D('',#51,#52,#100,1.,#53);
#49=CARTESIAN_TRANSFORMATION_OPERATOR_3D('',$,$,#100,1.,$);
#50=PLANE('',#101);
#51=DIRECTION('',(1.,0.,0.));
#52=DIRECTION('',(0.,-1.,0.));
#53=DIRECTION('',(0.,0.,1.));"
                ),
            );
            let what = format!("#{of} {from} {to} {sense}");
            assert_eq!(set.left_out, [], "{what}");
            let [piece] = &*set.curves[0].pieces else {
                panic!("{what}: {set:?}")
            };
            assert!(
                (piece.range.length() - TAU).abs() < 1e-12,
                "{what}: {piece:?}"
            );
        }
    }
}

/// A parameter on a trimmed curve that passes the start of a closed polyline is taken round it,
/// either way, as the points there are. Outside the domain of the polyline itself, or of one that
/// is open, it is no place on it.
#[test]
fn a_trim_by_parameters_passes_the_seam_of_a_closed_curve() {
    let records = |curve: &str| {
        format!(
            "#39={curve};
#40=POLYLINE('',(#100,#60,#61,#62,#100));
#41=TRIMMED_CURVE('',#40,(PARAMETER_VALUE(3.)),(PARAMETER_VALUE(1.)),.T.,.PARAMETER.);
#42=TRIMMED_CURVE('',#40,(PARAMETER_VALUE(1.)),(PARAMETER_VALUE(3.)),.F.,.PARAMETER.);
#43=POLYLINE('',(#100,#60,#61,#62));
#44=TRIMMED_CURVE('',#43,(PARAMETER_VALUE(2.)),(PARAMETER_VALUE(3.)),.T.,.PARAMETER.);
#45=CURVE_REPLICA('',#41,#49);
#49=CARTESIAN_TRANSFORMATION_OPERATOR_3D('',$,$,#100,1.,$);
#60=CARTESIAN_POINT('',(1.,0.,0.));
#61=CARTESIAN_POINT('',(1.,1.,0.));
#62=CARTESIAN_POINT('',(0.,1.,0.));
#63=CARTESIAN_POINT('',(0.,0.5,0.));
#64=CARTESIAN_POINT('',(0.5,0.,0.));"
        )
    };
    let by = |of: usize, a: f64, b: f64, sense: &str| {
        format!(
            "TRIMMED_CURVE('',#{of},(PARAMETER_VALUE({a:?})),(PARAMETER_VALUE({b:?})),.{sense}.,.PARAMETER.)"
        )
    };
    let x = |x: f64| [x, 0.0, 0.0];
    let y = |y: f64| [0.0, y, 0.0];
    let round = vec![y(0.5), y(0.25), y(0.0), x(0.25), x(0.5)];
    let back: Vec<_> = round.iter().rev().copied().collect();
    let past = vec![x(0.25), x(0.5), x(0.75)];
    for (curve, want) in [
        (by(41, 0.5, 1.5, "T"), &round),
        (by(45, 0.5, 1.5, "T"), &round),
        (
            "TRIMMED_CURVE('',#41,(#63),(#64),.T.,.CARTESIAN.)".into(),
            &round,
        ),
        (
            "TRIMMED_CURVE('',#41,(PARAMETER_VALUE(0.5)),(#64),.T.,.CARTESIAN.)".into(),
            &round,
        ),
        (by(41, 1.5, 0.5, "F"), &back),
        (by(42, 0.5, 1.5, "T"), &back),
        (by(41, 1.25, 1.75, "T"), &past),
    ] {
        let set = set_in(14, "#39", &records(&curve));
        assert_eq!(set.left_out, [], "{curve}");
        assert_way(&set.curves[0].pieces, want, &curve);
    }
    for curve in [by(40, 3.0, 4.5, "T"), by(44, 0.5, 1.5, "T")] {
        let set = set_in(14, "#39", &records(&curve));
        let cause = GeomCause::OffCurve;
        assert_eq!(
            set.left_out,
            [(39, BuildError::Geometry { entity: 39, cause })],
            "{curve}"
        );
    }
}

/// A composite curve too deep in one curve of a set is made where the set lists it too. Curves
/// that are too deep count each time they are tried, so many of them end at the bound.
#[test]
fn a_curve_too_deep_in_one_is_made_by_itself() {
    // #1000 is a composite of #1001, and so on; the last is of a polyline. Each lists that
    // polyline ten times first.
    let chain: String = (0..20)
        .map(|k| {
            let (id, next) = (1000 + k, if k == 19 { 42 } else { 1001 + k });
            format!(
                "#{id}=COMPOSITE_CURVE('',(#40,#40,#40,#40,#40,#40,#40,#40,#40,#40,#{}),.F.);
#{}=COMPOSITE_CURVE_SEGMENT(.CONTINUOUS.,.T.,#{next});\n",
                id + 100,
                id + 100
            )
        })
        .collect();
    let records = format!(
        "{chain}#40=COMPOSITE_CURVE_SEGMENT(.CONTINUOUS.,.T.,#42);
#42=POLYLINE('',(#100,#43));
#43=CARTESIAN_POINT('',(1.,0.,0.));\n"
    );
    let set = set_in(14, "#1000,#1016,#1010", &records);
    let made: Vec<u64> = set.curves.iter().map(|c| c.entity).collect();
    assert_eq!(made, [1016, 1010]);
    assert_eq!(set.left_out.len(), 1);
    assert_eq!(set.left_out[0].0, 1000);

    let many: Vec<usize> = (10_000..16_000).collect();
    let each: String = many
        .iter()
        .map(|id| {
            format!(
                "#{id}=COMPOSITE_CURVE('',(#{}),.F.);
#{}=COMPOSITE_CURVE_SEGMENT(.CONTINUOUS.,.T.,#1000);\n",
                id + 10_000,
                id + 10_000
            )
        })
        .collect();
    let list: Vec<String> = many.iter().map(|id| format!("#{id}")).collect();
    let got = imported(&file(&format!(
        "#20=SHAPE_REPRESENTATION('',(#30),#14);
#30=GEOMETRIC_CURVE_SET('',({}));
{records}{each}",
        list.join(",")
    )));
    let limit = MAX_CURVES;
    let said = ImportWarning::CurvesLeftOut { limit };
    assert!(got.read.report.warnings.contains(&said));
    // Each takes itself and fifteen of the chain, of eleven segments and ten pieces: 316.
    assert!((3_100..3_200).contains(&got.curves[0].left_out.len()));
}

/// A curve's colour is its own, else its set's; a surface's colour is not one.
#[test]
fn curves_and_points_have_their_names_and_colours() {
    let set = set_in(
        14,
        "#40,#41,#42",
        "#40=POLYLINE('red one',(#100,#42));
#41=CIRCLE('blue one',#101,1.);
#42=CARTESIAN_POINT('green point',(1.,0.,0.));
#50=STYLED_ITEM('',(#51),#40);
#51=PRESENTATION_STYLE_ASSIGNMENT((#52));
#52=CURVE_STYLE('',$,POSITIVE_LENGTH_MEASURE(0.1),#53);
#53=COLOUR_RGB('mine',1.,0.,0.);
#54=STYLED_ITEM('',(#55),#30);
#55=PRESENTATION_STYLE_ASSIGNMENT((#60,#56));
#56=CURVE_STYLE('',$,POSITIVE_LENGTH_MEASURE(0.1),#57);
#57=DRAUGHTING_PRE_DEFINED_COLOUR('blue');
#58=STYLED_ITEM('',(#59),#42);
#59=PRESENTATION_STYLE_ASSIGNMENT((#62));
#60=SURFACE_STYLE_USAGE(.BOTH.,#61);
#61=SURFACE_SIDE_STYLE('',(#53));
#62=POINT_STYLE('',$,$,#63);
#63=DRAUGHTING_PRE_DEFINED_COLOUR('green');",
    );
    let look = |s: &Option<scx_step::presentation::Style>| s.as_ref().unwrap().colour;
    assert_eq!((&set.name[..], look(&set.style)), ("set", [0.0, 0.0, 1.0]));
    let curves: Vec<_> = set
        .curves
        .iter()
        .map(|c| (&c.name[..], look(&c.style)))
        .collect();
    assert_eq!(
        curves,
        [("red one", [1.0, 0.0, 0.0]), ("blue one", [0.0, 0.0, 1.0])]
    );
    assert_eq!(
        set.curves[0].style.as_ref().unwrap().name.as_deref(),
        Some("mine")
    );
    let [point] = &set.points[..] else {
        panic!("{set:?}")
    };
    assert_eq!(
        (&point.name[..], look(&point.style)),
        ("green point", [0.0, 1.0, 0.0])
    );
}

/// What of a set cannot be made is left out with its reason, and the rest is made.
#[test]
fn what_is_not_a_bounded_curve_is_left_out_with_its_reason() {
    let set = set_in(
        14,
        "#40,#41,#42,#43,#44,#45,#46,#47,#999",
        "#40=LINE('',#100,#50);
#41=TRIMMED_CURVE('',#40,(#51),(#52),.T.,.CARTESIAN.);
#42=TRIMMED_CURVE('',#40,(#51),(#51),.T.,.CARTESIAN.);
#43=PLANE('',#101);
#44=OFFSET_CURVE_3D('',#49,1.,.F.,#53);
#45=COMPOSITE_CURVE('',(#54),.F.);
#46=TRIMMED_CURVE('',#48,(PARAMETER_VALUE(0.)),(PARAMETER_VALUE(7.)),.T.,.PARAMETER.);
#47=POLYLINE('good',(#100,#51));
#48=POLYLINE('',(#100,#51));
#49=CIRCLE('',#101,1.);
#50=VECTOR('',#55,1.);
#51=CARTESIAN_POINT('',(1.,0.,0.));
#52=CARTESIAN_POINT('',(5.,3.,0.));
#53=DIRECTION('',(0.,0.,1.));
#54=COMPOSITE_CURVE_SEGMENT(.CONTINUOUS.,.T.,#45);
#55=DIRECTION('',(1.,0.,0.));",
    );
    let made: Vec<u64> = set.curves.iter().map(|c| c.entity).collect();
    assert_eq!(made, [47]);
    let why = |id: u64| &set.left_out.iter().find(|l| l.0 == id).unwrap().1;
    let geometry = |entity, cause| BuildError::Geometry { entity, cause };
    assert_eq!(*why(40), geometry(40, GeomCause::Unbounded));
    assert_eq!(*why(41), geometry(41, GeomCause::OffCurve));
    assert_eq!(*why(42), geometry(42, GeomCause::Unbounded));
    assert_eq!(*why(46), geometry(46, GeomCause::OffCurve));
    assert!(matches!(why(44), BuildError::Pending { .. }));
    for id in [43, 45, 999] {
        assert!(matches!(why(id), BuildError::Malformed(_)), "#{id}");
    }
    assert_eq!(set.left_out.len(), 8);
}

/// A curve a part's shape lists by itself is a set of that curve; an edge is not one, and is
/// still named by the report.
#[test]
fn a_curve_listed_by_itself_is_a_set_of_its_own() {
    let got = imported(&file(
        "#20=SHAPE_REPRESENTATION('',(#101,#40,#41,#46),#14);
#40=COMPOSITE_CURVE('sketch',(#42),.F.);
#41=(BEZIER_CURVE()BOUNDED_CURVE()B_SPLINE_CURVE(2,(#100,#44,#45),.UNSPECIFIED.,.F.,.F.)CURVE()\
GEOMETRIC_REPRESENTATION_ITEM()RATIONAL_B_SPLINE_CURVE((1.,1.,1.))REPRESENTATION_ITEM('named'));
#42=COMPOSITE_CURVE_SEGMENT(.DISCONTINUOUS.,.T.,#43);
#43=POLYLINE('',(#100,#44));
#44=CARTESIAN_POINT('',(1.,0.,0.));
#45=CARTESIAN_POINT('',(1.,1.,0.));
#46=EDGE_CURVE('',#47,#48,#49,.T.);
#47=VERTEX_POINT('',#100);
#48=VERTEX_POINT('',#44);
#49=POLYLINE('',(#100,#44));",
    ));
    let [sketch, spline] = &got.curves[..] else {
        panic!("{got:?}")
    };
    for (set, entity, name) in [(sketch, 40, "sketch"), (spline, 41, "named")] {
        assert_eq!((set.entity, &set.name[..]), (entity, name));
        assert_eq!(
            (set.kind, &set.left_out[..]),
            (CurveSetKind::Curve, &[][..])
        );
        assert_eq!(set.curves.len(), 1);
        assert_eq!(
            (set.curves[0].entity, &set.curves[0].name[..]),
            (entity, name)
        );
    }
    let way = [[0.0; 3], [0.75, 0.25, 0.0], [1.0, 1.0, 0.0]];
    assert_way(&spline.curves[0].pieces, &way, "spline");
    assert_eq!(got.read.products.curves.len(), 2);
    let said = got.read.report.warnings.last().unwrap().to_string();
    assert_eq!(said, "not used: curves, 1 record(s), first #46");
}

/// A `GEOMETRIC_SET` gives its curves and points; one that holds a surface too is still named
/// by the report, as that is not read.
#[test]
fn a_geometric_set_with_a_surface_is_still_reported() {
    let warned = |items: &str| {
        let got = imported(&file(&format!(
            "#20=SHAPE_REPRESENTATION('',(#30),#14);
#30=GEOMETRIC_SET('',({items}));
#40=CIRCLE('',#101,1.);
#41=CARTESIAN_POINT('',(1.,0.,0.));
#42=PLANE('',#101);"
        )));
        let [set] = &got.curves[..] else {
            panic!("{got:?}")
        };
        assert_eq!(
            (set.kind, set.curves.len(), set.points.len()),
            (CurveSetKind::Set, 1, 1)
        );
        let unused = |w: &&ImportWarning| matches!(w, ImportWarning::Unused { .. });
        let warnings = got.read.report.warnings.iter().filter(unused);
        warnings.map(ToString::to_string).collect::<Vec<_>>()
    };
    assert_eq!(warned("#40,#41"), [""; 0]);
    assert_eq!(
        warned("#40,#41,#42"),
        ["not used: geometric sets, 1 record(s), first #30"]
    );
}

/// Sets are placed with their part: by a mapped item, by a plain relationship, and by each use
/// in an assembly. A set is made once.
#[test]
fn sets_are_placed_with_their_part() {
    // `p` holds `q` moved by (100, 0, 0); `q`'s shape #61 is the same as #62, which lists the set
    // and maps #63, moved by (0, 0, 5), which lists it too.
    let got = imported(&file(
        "#20=SHAPE_REPRESENTATION('',(#101,#50),#14);
#30=GEOMETRIC_CURVE_SET('',(#31));
#31=CIRCLE('',#101,1.);
#40=PRODUCT('q','q','',(#3));
#41=PRODUCT_DEFINITION_FORMATION('','',#40);
#42=PRODUCT_DEFINITION('design','',#41,#4);
#43=PRODUCT_DEFINITION_SHAPE('','',#42);
#44=SHAPE_DEFINITION_REPRESENTATION(#43,#61);
#45=NEXT_ASSEMBLY_USAGE_OCCURRENCE('1','','',#7,#42,$);
#46=PRODUCT_DEFINITION_SHAPE('','',#45);
#47=CONTEXT_DEPENDENT_SHAPE_REPRESENTATION(#48,#46);
#48=(REPRESENTATION_RELATIONSHIP('','',#61,#20)REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION(#49)\
SHAPE_REPRESENTATION_RELATIONSHIP());
#49=ITEM_DEFINED_TRANSFORMATION('','',#101,#50);
#50=AXIS2_PLACEMENT_3D('',#51,$,$);
#51=CARTESIAN_POINT('',(100.,0.,0.));
#61=SHAPE_REPRESENTATION('',(#101),#14);
#62=GEOMETRICALLY_BOUNDED_WIREFRAME_SHAPE_REPRESENTATION('',(#30,#65),#14);
#63=SHAPE_REPRESENTATION('',(#30),#14);
#64=SHAPE_REPRESENTATION_RELATIONSHIP('','',#61,#62);
#65=MAPPED_ITEM('',#66,#67);
#66=REPRESENTATION_MAP(#101,#63);
#67=AXIS2_PLACEMENT_3D('',#68,$,$);
#68=CARTESIAN_POINT('',(0.,0.,5.));",
    ));
    assert_eq!(got.curves.len(), 1);
    let products = &got.read.products;
    let q = products.parts.iter().position(|p| p.name == "q").unwrap();
    let uses: Vec<_> = products
        .curves
        .iter()
        .map(|c| (c.entity, c.part, c.mapped_by.clone()))
        .collect();
    assert_eq!(uses, [(30, Some(q), vec![]), (30, Some(q), vec![65])]);
    let instance = products.instances.iter().position(|i| i.part == q).unwrap();
    let at: Vec<[f64; 3]> = products
        .curves_of(instance)
        .map(|(_, world): (_, World)| xyz(world.placed().unwrap().apply(Point3::ORIGIN)))
        .collect();
    assert_eq!(at, [[100.0, 0.0, 0.0], [100.0, 0.0, 5.0]]);
    assert_eq!(products.curves_of(1 - instance).count(), 0);
}

/// Missing units skip the set with its reason; the file is read. A second representation with
/// units reads it.
#[test]
fn a_set_without_units_is_skipped() {
    let text = |more: &str| {
        format!(
            "#20=SHAPE_REPRESENTATION('',(#101),#14);
#22=SHAPE_REPRESENTATION('',(#30),#13);
#23=SHAPE_REPRESENTATION_RELATIONSHIP('','',#20,#22);
#30=GEOMETRIC_CURVE_SET('',(#31));
#31=CARTESIAN_POINT('',(1.,0.,0.));
{more}"
        )
    };
    let got = read_in(&file(&text("")));
    assert_eq!(got.curves, []);
    assert_eq!(got.skipped.len(), 1);
    assert_eq!(got.skipped[0].entity, 30);
    assert_eq!(got.report.warnings, [ImportWarning::NoBodies]);
    let got = read_in(&file(&text(
        "#24=SHAPE_REPRESENTATION('',(#30),#19);
#25=SHAPE_REPRESENTATION_RELATIONSHIP('','',#20,#24);",
    )));
    assert_eq!(got.skipped, []);
    assert_eq!(got.curves[0].representation, 24);
}

/// Sets that share many curves are followed up to a bound, and so are the sets that shared
/// representations list.
#[test]
fn shared_sets_are_bounded() {
    const EACH: usize = 1_100;
    let ids = |from: usize| -> String {
        let ids: Vec<String> = (from..from + EACH).map(|k| format!("#{k}")).collect();
        ids.join(",")
    };
    let points: String = (0..EACH)
        .map(|k| format!("#{}=CARTESIAN_POINT('',({k}.,0.,0.));\n", 10_000 + k))
        .collect();
    let sets: String = (0..EACH)
        .map(|k| {
            format!(
                "#{}=GEOMETRIC_CURVE_SET('',({}));\n",
                20_000 + k,
                ids(10_000)
            )
        })
        .collect();
    let got = imported(&file(&format!(
        "#20=SHAPE_REPRESENTATION('',({}),#14);\n{points}{sets}",
        ids(20_000)
    )));
    let made: usize = got.curves.iter().map(|s| s.points.len()).sum();
    assert_eq!(made, MAX_CURVES / EACH * EACH);
    let limit = MAX_CURVES;
    let warnings = &got.read.report.warnings;
    assert_eq!(
        warnings.last(),
        Some(&ImportWarning::CurvesLeftOut { limit })
    );

    let mut text = format!("#22=SHAPE_REPRESENTATION('',({}),#14);\n", ids(20_000));
    for k in 0..100 {
        text += &format!("#{}=MAPPED_ITEM('',#23,#101);\n", 30_000 + k);
    }
    let maps: Vec<String> = (0..100).map(|k| format!("#{}", 30_000 + k)).collect();
    text += &format!(
        "#20=SHAPE_REPRESENTATION('',({}),#14);\n#23=REPRESENTATION_MAP(#101,#22);\n",
        maps.join(",")
    );
    for k in 0..EACH {
        text += &format!("#{}=GEOMETRIC_CURVE_SET('',(#100));\n", 20_000 + k);
    }
    let got = read_in(&file(&text));
    assert_eq!(got.products.curves.len(), MAX_CURVE_SETS);
    let limit = MAX_CURVE_SETS;
    let said = ImportWarning::CurveSetsLeftOut { limit };
    assert_eq!(
        got.report.warnings.iter().filter(|w| **w == said).count(),
        1
    );
}

/// Curves a shape lists by themselves count against the bound as those in a set do: here sets
/// of points leave room for two, and the third circle is not made.
#[test]
fn curves_listed_by_themselves_are_bounded() {
    const EACH: usize = 1_000;
    let ids = |from: usize, n: usize| -> String {
        let ids: Vec<String> = (from..from + n).map(|k| format!("#{k}")).collect();
        ids.join(",")
    };
    let sets = MAX_CURVES / EACH;
    let mut text = format!(
        "#20=SHAPE_REPRESENTATION('',({},#40,#41,#42,#43),#14);\n",
        ids(20_000, sets)
    );
    for k in 0..EACH {
        text += &format!("#{}=CARTESIAN_POINT('',({k}.,0.,0.));\n", 10_000 + k);
    }
    for k in 0..sets {
        let n = if k == 0 { EACH - 2 } else { EACH };
        text += &format!(
            "#{}=GEOMETRIC_CURVE_SET('',({}));\n",
            20_000 + k,
            ids(10_000, n)
        );
    }
    for k in 40..44 {
        text += &format!("#{k}=CIRCLE('',#101,{k}.);\n");
    }
    let got = imported(&file(&text));
    let points: usize = got.curves.iter().map(|s| s.points.len()).sum();
    let curves: Vec<u64> = got
        .curves
        .iter()
        .flat_map(|s| s.curves.iter().map(|c| c.entity))
        .collect();
    assert_eq!((points, curves), (MAX_CURVES - 2, vec![40, 41]));
    let limit = MAX_CURVES;
    assert_eq!(
        got.read.report.warnings.last(),
        Some(&ImportWarning::CurvesLeftOut { limit })
    );
}

/// A block of 20 x 10 x 30 as the crate writes it.
fn block() -> String {
    let at = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    run(|cx| {
        let block = scx_make::block(&at, [20.0, 10.0, 30.0].map(Length::from_mm), cx);
        let block = block.unwrap().body;
        let bodies = [Body::new("part", &block)];
        write_bodies("part", &bodies, &WriteOptions::default(), cx)
    })
    .unwrap()
    .into_parts()
    .0
    .text
}

/// A box written as a `FACE_BASED_SURFACE_MODEL` of its six faces is a sheet of them, of
/// 2200 mm2, and no solid, though its edges close; so is one of a set for each face, one
/// whose set is a shell, and two of its faces.
#[test]
fn a_face_based_surface_model_is_read_as_sheets() {
    let plain = block();
    let ex = parse(&plain).unwrap().exchange;
    let the = |name: &str| ex.instances().find(|(_, e)| e.name() == name).unwrap();
    let (solid, _) = the("MANIFOLD_SOLID_BREP");
    let (shell, e) = the("CLOSED_SHELL");
    let faces: Vec<u64> = e.params()[1]
        .as_list()
        .unwrap()
        .iter()
        .map(|f| f.as_ref_id().unwrap())
        .collect();
    let line = |id: u64| {
        let start = format!("#{id}=");
        let line = plain
            .lines()
            .map(str::trim_start)
            .find(|l| l.replace(' ', "").starts_with(&start));
        line.unwrap().to_owned()
    };
    let (solid_line, shell_line) = (line(solid), line(shell));
    let model = |sets: &str| {
        plain.replace(
            &solid_line,
            &format!("#{solid}=FACE_BASED_SURFACE_MODEL('box',({sets}));"),
        )
    };
    let list = |ids: &[u64]| {
        let ids: Vec<String> = ids.iter().map(|f| format!("#{f}")).collect();
        ids.join(",")
    };
    let one = model("#9000").replace(
        &shell_line,
        &format!("#9000=CONNECTED_FACE_SET('',({}));", list(&faces)),
    );
    let sets: String = faces
        .iter()
        .enumerate()
        .map(|(k, f)| format!("#{}=CONNECTED_FACE_SET('',(#{f}));\n", 9000 + k))
        .collect();
    let many = model(&list(&[9000, 9001, 9002, 9003, 9004, 9005])).replace(&shell_line, &sets);
    // Two of the faces that share an edge, and, for one of the five, two that do not.
    for other in 9001..9006 {
        let two = model(&list(&[9000, other])).replace(&shell_line, &sets);
        let got = imported(&parse(&two).unwrap().exchange);
        assert!(got.unbuilt.is_empty(), "#{other} {:?}", got.unbuilt);
        assert_eq!(got.built[0].kind, SolidOrSheet::Sheet);
        assert_eq!(got.built[0].body.faces().len(), 2);
    }
    for text in [one, many, model(&format!("#{shell}"))] {
        let got = imported(&parse(&text).unwrap().exchange);
        assert!(got.unbuilt.is_empty(), "{:?}", got.unbuilt);
        assert_eq!(got.read.report.warnings, []);
        assert_eq!(got.read.bodies.len(), 1);
        let [sheet] = &got.built[..] else {
            panic!("{}", got.built.len())
        };
        assert_eq!(sheet.kind, SolidOrSheet::Sheet);
        assert_eq!(sheet.body.faces().len(), 6);
        assert!((surface_area(&sheet.body) - 2200.0).abs() < 1e-6);
        assert_eq!(got.read.products.placed.len(), 1);
    }
}

/// By the rule of 0.8.0 a surface model that was not read once does not move the numbers of the
/// bodies that were, though its representation lists it first; by the file's lists it has its place
/// there. Its placement is numbered last by either.
#[test]
fn a_face_based_surface_model_is_numbered_last() {
    let plain = block();
    let ex = parse(&plain).unwrap().exchange;
    let (rep, e) = ex
        .instances()
        .find(|(_, e)| e.name() == "ADVANCED_BREP_SHAPE_REPRESENTATION")
        .unwrap();
    let context = e.params()[2].as_ref_id().unwrap();
    let (face, _) = ex
        .instances()
        .find(|(_, e)| e.name() == "ADVANCED_FACE")
        .unwrap();
    let (solid, _) = ex
        .instances()
        .find(|(_, e)| e.name() == "MANIFOLD_SOLID_BREP")
        .unwrap();
    let (data, end) = plain.rsplit_once("ENDSEC;").unwrap();
    let text = format!(
        "{data}#9000=CONNECTED_FACE_SET('',(#{face}));
#9001=FACE_BASED_SURFACE_MODEL('',(#9000));
#9002=MANIFOLD_SOLID_BREP('',#{});
#9003=SHAPE_REPRESENTATION('',(#9001,#9002),#{context});
#9004=SHAPE_REPRESENTATION_RELATIONSHIP('','',#{rep},#9003);
ENDSEC;{end}",
        ex.get(solid).unwrap().params()[1].as_ref_id().unwrap()
    );
    let ex = parse(&text).unwrap().exchange;
    let numbers = |b: &[scx_step::ImportedBody]| -> Vec<(u64, usize)> {
        b.iter().map(|b| (b.entity, b.number)).collect()
    };
    let placed = |got: &Import| -> Vec<(u64, usize)> {
        let all = got.read.products.placed.iter();
        all.map(|p| (p.body, p.number)).collect()
    };
    let got = imported(&ex);
    assert_eq!(
        numbers(&got.read.bodies),
        [(solid, 0), (9001, 1), (9002, 2)]
    );
    assert_eq!(placed(&got), [(solid, 0), (9002, 1), (9001, 2)]);
    let old = ReadOptions::default().numbering_by(scx_step::Numbering::V0_8);
    let got = run(|cx| import(&ex, &old, cx)).unwrap();
    assert_eq!(
        numbers(&got.read.bodies),
        [(solid, 0), (9002, 1), (9001, 2)]
    );
    assert_eq!(placed(&got), [(solid, 0), (9002, 1), (9001, 2)]);
    let built: Vec<(u64, SolidOrSheet)> = got.built.iter().map(|b| (b.entity, b.kind)).collect();
    assert_eq!(built[2], (9001, SolidOrSheet::Sheet));
    assert_eq!(got.read.numbered(2).unwrap().entity, 9001);
}

/// NIST files (US Government work, fetched by `cargo xtask corpus fetch nist-pmi`, never
/// committed) give every curve and point of their sets, none left out. Without
/// `SCX_CORPUS_CACHE` (or a file) the test says so and passes.
#[test]
fn the_nist_files_give_their_curves() {
    let Some(dir) = std::env::var_os("SCX_CORPUS_CACHE").map(std::path::PathBuf::from) else {
        eprintln!("SCX_CORPUS_CACHE not set: the NIST files are not read");
        return;
    };
    for (name, sets, curves, points) in [
        ("nist_ctc_01_asme1_ap242-e1.stp", 1, 0, 1),
        ("nist_ctc_02_asme1_ap242-e2.stp", 1, 115, 84),
        ("nist_ctc_04_asme1_ap242-e1.stp", 13, 17, 43),
        ("nist_stc_09_asme1_ap242-e3.stp", 118, 109, 9),
    ] {
        let file = dir.join("nist-pmi/NIST-PMI-STEP-Files").join(name);
        let Ok(bytes) = std::fs::read(&file) else {
            eprintln!("no {}: not read", file.display());
            continue;
        };
        let ex = parse(&String::from_utf8_lossy(&bytes)).unwrap().exchange;
        let got = imported(&ex);
        let count = |of: &dyn Fn(&CurveSet) -> usize| got.curves.iter().map(of).sum::<usize>();
        assert_eq!(got.curves.len(), sets, "{name}");
        assert_eq!(count(&|s| s.curves.len()), curves, "{name}");
        assert_eq!(count(&|s| s.points.len()), points, "{name}");
        assert_eq!(count(&|s| s.left_out.len()), 0, "{name}");
        assert!(got.read.products.curves.iter().all(|c| c.part.is_some()));
    }
}

/// Trims by ISO 10303-42, each point worked out from the standard's own parametrisation: an
/// angle in the file's unit on a circle and an ellipse, a bare number on a parabola
/// `C + F(u² x + 2u y)` and a hyperbola `C + a cosh u x + b sinh u y`, multiples of its vector
/// on a line. `.F.` runs down the parameter, round the start of a closed curve where it must.
#[test]
fn trims_are_those_of_the_standard() {
    type At = fn(f64) -> [f64; 3];
    let ellipse: At = |d| {
        let (s, c) = fmath::sin_cos(d * PI / 180.0);
        [3.0 * c, s, 0.0]
    };
    let ellipse_in_radians: At = |u| {
        let (s, c) = fmath::sin_cos(u);
        [25.4 * 3.0 * c, 25.4 * s, 0.0]
    };
    let parabola: At = |u| [2.0 * u * u, 4.0 * u, 0.0];
    let hyperbola: At = |u| {
        let (up, down) = (fmath::exp(u), fmath::exp(-u));
        [1.5 * (up + down), up - down, 0.0]
    };
    // Twice the unit vector (0.6, 0.8, 0) from the origin.
    let line: At = |t| [1.2 * t, 1.6 * t, 0.0];
    const RECORDS: &str = "#40=ELLIPSE('',#101,3.,1.);
#41=PARABOLA('',#101,2.);
#42=HYPERBOLA('',#101,3.,2.);
#43=DIRECTION('',(3.,4.,0.));
#44=VECTOR('',#43,2.);
#45=LINE('',#100,#44);\n";
    for (context, basis, at, [from, to], sense, passes) in [
        (14, 40, ellipse, [30.0, 60.0], "T", 45.0),
        (14, 40, ellipse, [60.0, 30.0], "F", 45.0),
        (14, 40, ellipse, [30.0, 60.0], "F", -135.0),
        (14, 40, ellipse, [60.0, 30.0], "T", 225.0),
        (14, 40, ellipse, [350.0, 10.0], "T", 0.0),
        (19, 40, ellipse_in_radians, [0.5, 1.5], "T", 1.0),
        (14, 41, parabola, [-1.0, 2.0], "T", 0.5),
        (14, 41, parabola, [2.0, -1.0], "F", 0.5),
        (14, 42, hyperbola, [-0.5, 1.0], "T", 0.25),
        (14, 45, line, [-1.0, 2.0], "T", 0.5),
        (14, 45, line, [2.0, -1.0], "F", 0.5),
    ] {
        let curve = format!(
            "TRIMMED_CURVE('',#{basis},(PARAMETER_VALUE({from:?})),(PARAMETER_VALUE({to:?})),\
             .{sense}.,.PARAMETER.)"
        );
        let set = set_in(context, "#70", &format!("{RECORDS}#70={curve};"));
        assert_eq!(set.left_out, [], "{curve}");
        assert_way(
            &set.curves[0].pieces,
            &[at(from), at(passes), at(to)],
            &curve,
        );
    }
}

/// An end more than the file's uncertainty off its curve, and a composite curve that comes back
/// to itself, are left out by name, and the curves beside them are not.
#[test]
fn a_curve_that_cannot_be_made_is_named() {
    let set = set_in(
        14,
        "#70,#71,#72,#73",
        "#40=CIRCLE('',#101,2.);
#41=CARTESIAN_POINT('',(2.,0.,0.));
#42=CARTESIAN_POINT('',(0.,2.01,0.));
#70=TRIMMED_CURVE('',#40,(#41),(#42),.T.,.CARTESIAN.);
#71=COMPOSITE_CURVE('',(#74),.F.);
#74=COMPOSITE_CURVE_SEGMENT(.DISCONTINUOUS.,.T.,#71);
#72=CURVE_REPLICA('',#72,#75);
#75=CARTESIAN_TRANSFORMATION_OPERATOR_3D('',$,$,#100,1.,$);
#73=CIRCLE('',#101,1.);",
    );
    let left_out: Vec<u64> = set.left_out.iter().map(|(id, _)| *id).collect();
    assert_eq!(left_out, [70, 71, 72]);
    assert!(
        matches!(
            &set.left_out[0].1,
            BuildError::Geometry {
                cause: GeomCause::OffCurve,
                ..
            }
        ),
        "{:?}",
        set.left_out[0]
    );
    assert_eq!(set.curves.len(), 1);
}

/// Chains as deep as a file likes end by name and not by the stack: composite curves in one
/// another and replicas of replicas, 50,000 each. A set of 100,000 points is read whole.
#[test]
fn deep_chains_and_large_sets_are_read() {
    use std::fmt::Write;
    let mut records = String::from(
        "#40=CIRCLE('',#101,2.);
#41=CARTESIAN_TRANSFORMATION_OPERATOR_3D('',$,$,#100,1.,$);\n",
    );
    for k in 0..50_000 {
        let (replica, curve, segment) = (100_000 + k, 200_000 + k, 300_000 + k);
        let (parent, inner) = if k == 0 {
            (40, 40)
        } else {
            (replica - 1, curve - 1)
        };
        writeln!(
            records,
            "#{replica}=CURVE_REPLICA('',#{parent},#41);
#{curve}=COMPOSITE_CURVE('',(#{segment}),.F.);
#{segment}=COMPOSITE_CURVE_SEGMENT(.DISCONTINUOUS.,.T.,#{inner});"
        )
        .unwrap();
    }
    let mut items = String::from("#149999,#249999");
    for id in 400_000..500_000 {
        writeln!(records, "#{id}=CARTESIAN_POINT('',({id}.,0.,0.));").unwrap();
        write!(items, ",#{id}").unwrap();
    }
    let set = set_in(14, &items, &records);
    let left_out: Vec<u64> = set.left_out.iter().map(|(id, _)| *id).collect();
    assert_eq!(left_out, [149_999, 249_999]);
    assert_eq!(set.points.len(), 100_000);
}

/// Many short curves on one long polyline count by its size too, each time it is made anew.
#[test]
fn curves_on_one_long_polyline_are_bounded() {
    use std::fmt::Write;
    const POINTS: usize = 20_000;
    const TRIMS: usize = 300;
    let mut records = String::new();
    let mut points = Vec::new();
    for k in 0..POINTS {
        writeln!(records, "#{}=CARTESIAN_POINT('',({k}.,0.,0.));", 1000 + k).unwrap();
        points.push(format!("#{}", 1000 + k));
    }
    writeln!(records, "#40=POLYLINE('',({}));", points.join(",")).unwrap();
    let mut items = Vec::new();
    for k in 0..TRIMS {
        let id = 50_000 + k;
        writeln!(
            records,
            "#{id}=TRIMMED_CURVE('',#40,(PARAMETER_VALUE({k}.)),(PARAMETER_VALUE({}.)),.T.,\
             .PARAMETER.);",
            k + 1
        )
        .unwrap();
        items.push(format!("#{id}"));
    }
    let got = imported(&file(&format!(
        "#20=SHAPE_REPRESENTATION('',(#101,#30),#14);
#30=GEOMETRIC_CURVE_SET('',({}));
{records}",
        items.join(",")
    )));
    assert_eq!(
        got.curves[0].curves.len(),
        4 * (MAX_CURVES - TRIMS) / POINTS
    );
    let limit = ImportWarning::CurvesLeftOut { limit: MAX_CURVES };
    assert!(got.read.report.warnings.contains(&limit));
}

/// A stop leaves a set out whole, by name: no part of it passes for all of it.
#[test]
fn a_stopped_import_leaves_the_set_out_whole() {
    let ex = file(
        "#20=SHAPE_REPRESENTATION('',(#30),#14);
#30=GEOMETRIC_CURVE_SET('',(#40,#100));
#40=CIRCLE('',#101,2.);",
    );
    let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
    stop.set();
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let got = import(&ex, &ReadOptions::default(), &mut cx).unwrap();
    let [set] = &got.curves[..] else {
        panic!("{:?}", got.curves)
    };
    assert_eq!(set.left_out, [(30, BuildError::Cancelled)]);
    assert!(set.curves.is_empty() && set.points.is_empty());
}

/// [`block`] with `records` before its end and `item` beside its solid, where that is not empty.
/// Gives the solid too.
fn beside(item: &str, records: &str) -> (Exchange, u64) {
    let plain = block();
    let ex = parse(&plain).unwrap().exchange;
    let the = |name: &str| ex.instances().find(|(_, e)| e.name() == name).unwrap().0;
    let solid = the("MANIFOLD_SOLID_BREP");
    let rep = the("ADVANCED_BREP_SHAPE_REPRESENTATION");
    let face = the("ADVANCED_FACE");
    let context = ex.get(rep).unwrap().params()[2].as_ref_id();
    let (data, end) = plain.rsplit_once("ENDSEC;").unwrap();
    let records = records
        .replace("{face}", &face.to_string())
        .replace("{solid}", &solid.to_string())
        .replace("{shape}", &the("PRODUCT_DEFINITION_SHAPE").to_string())
        .replace("{rep}", &rep.to_string())
        .replace(
            "{marked}",
            &the("SHAPE_DEFINITION_REPRESENTATION").to_string(),
        )
        .replace("{context}", &context.unwrap().to_string());
    let mut text = format!("{data}{records}\nENDSEC;{end}");
    if !item.is_empty() {
        let line = plain
            .lines()
            .find(|l| l.contains("ADVANCED_BREP_SHAPE_REPRESENTATION"))
            .unwrap();
        let with = line.replacen(&format!("#{solid}"), &format!("{item},#{solid}"), 1);
        assert_ne!(line, with);
        text = text.replace(line, &with);
    }
    (parse(&text).unwrap().exchange, solid)
}

/// A face-based model in a context without units is skipped with that cause: the solid beside
/// it is read as it was before such models were.
#[test]
fn a_face_based_model_without_units_refuses_no_file() {
    let (ex, solid) = beside(
        "",
        "#9000=CONNECTED_FACE_SET('',(#{face}));
#9001=FACE_BASED_SURFACE_MODEL('',(#9000));
#9002=(GEOMETRIC_REPRESENTATION_CONTEXT(3)REPRESENTATION_CONTEXT('',''));
#9003=SHAPE_REPRESENTATION('',(#9001),#9002);
#9004=SHAPE_REPRESENTATION_RELATIONSHIP('','',#{rep},#9003);",
    );
    let got = imported(&ex);
    let bodies: Vec<_> = got
        .read
        .bodies
        .iter()
        .map(|b| (b.entity, b.number))
        .collect();
    assert_eq!(bodies, [(solid, 0)]);
    let skipped: Vec<u64> = got.read.skipped.iter().map(|s| s.entity).collect();
    assert_eq!(skipped, [9001]);
}

/// A part whose own shape holds a face-based model alone and whose solid is in one marked an
/// alternative: the solid stays the body of the main shape, as before. Curves say which of the
/// two shapes lists them.
#[test]
fn a_face_based_model_does_not_make_the_solid_an_alternative() {
    let (ex, solid) = beside(
        "#9006",
        "#9000=CONNECTED_FACE_SET('',(#{face}));
#9001=FACE_BASED_SURFACE_MODEL('',(#9000));
#9002=SHAPE_REPRESENTATION('',(#9001),#{context});
#9003=SHAPE_DEFINITION_REPRESENTATION(#{shape},#9002);
#9005=CARTESIAN_POINT('',(1.,2.,3.));
#9006=GEOMETRIC_CURVE_SET('',(#9005));
#9007=GEOMETRIC_CURVE_SET('',(#9005));
#9008=SHAPE_REPRESENTATION('',(#9006,#9007),#{context});
#9009=SHAPE_DEFINITION_REPRESENTATION(#{shape},#9008);
#9010=NAME_ATTRIBUTE('alternative shape representation',#{marked});
#9011=NAME_ATTRIBUTE('alternative shape representation',#9009);",
    );
    let products = read_in(&ex).products;
    let placed: Vec<_> = products.placed.iter().map(|p| (p.body, p.number)).collect();
    assert_eq!(placed, [(solid, 0), (9001, 1)]);
    assert_eq!(products.alternatives, []);
    let curves = products.curves.iter().map(|c| (c.entity, c.alternative));
    let curves: Vec<_> = curves.collect();
    assert_eq!(curves, [(9006, false), (9006, true), (9007, true)]);
}

/// A face-based model that closes is a sheet however closed models are read. Written, it is a
/// `SHELL_BASED_SURFACE_MODEL` of a closed shell, as any closed surface: a sheet again for a
/// caller that knows the file for its own ([`ClosedModels::Surfaces`]), and the solid it
/// encloses by default. The solid beside it stays a solid.
#[test]
fn a_closed_face_based_model_is_a_sheet_after_a_round_trip() {
    let faces = {
        let ex = parse(&block()).unwrap().exchange;
        let shell = ex.instances().find(|(_, e)| e.name() == "CLOSED_SHELL");
        let faces = shell.unwrap().1.params()[1].as_list().unwrap().to_vec();
        let faces = faces.iter().map(|f| format!("#{}", f.as_ref_id().unwrap()));
        faces.collect::<Vec<_>>().join(",")
    };
    let (ex, _) = beside(
        "#9001",
        &format!(
            "#9000=CONNECTED_FACE_SET('',({faces}));
#9001=FACE_BASED_SURFACE_MODEL('',(#9000));"
        ),
    );
    // The solids first: the file lists the model before the solid, and its order is not asked here.
    let kinds = |got: &Import| -> Vec<(SolidOrSheet, usize)> {
        assert!(got.unbuilt.is_empty(), "{:?}", got.unbuilt);
        let kinds = got.built.iter().map(|b| (b.kind, b.body.faces().len()));
        let mut kinds: Vec<_> = kinds.collect();
        kinds.sort_by_key(|k| k.0 != SolidOrSheet::Solid);
        kinds
    };
    let read_as = |ex: &Exchange, closed_models: ClosedModels| {
        let mut opts = ReadOptions::default();
        opts.closed_models = closed_models;
        run(|cx| import(ex, &opts, cx)).unwrap()
    };
    let got = read_as(&ex, ClosedModels::Solids);
    let both = [(SolidOrSheet::Solid, 6), (SolidOrSheet::Sheet, 6)];
    assert_eq!(kinds(&got), both);
    assert_eq!(kinds(&read_as(&ex, ClosedModels::Surfaces)), both);
    let text = run(|cx| {
        let bodies: Vec<_> = got
            .built
            .iter()
            .map(|b| Body::new("part", &b.body))
            .collect();
        write_bodies("part", &bodies, &WriteOptions::default(), cx)
    });
    let text = text.unwrap().into_parts().0.text;
    let written = parse(&text).unwrap().exchange;
    assert_eq!(kinds(&read_as(&written, ClosedModels::Surfaces)), both);
    let by_default = kinds(&read_as(&written, ClosedModels::Solids));
    assert_eq!(by_default, [(SolidOrSheet::Solid, 6); 2]);
}

/// Face-based models take nothing from the walk of the other bodies: mapped once, eleven times
/// (past the limit of such models) and 10,000 times (10,000,000 of them to look at), before the
/// solid or after it, the solid keeps its number and its place.
#[test]
fn many_face_based_models_cost_no_solid_its_place() {
    use std::fmt::Write;
    for (maps, sheets) in [(1, 1_000), (11, 10_000), (10_000, 10_000)] {
        let mut records = String::from(
            "#9000=CONNECTED_FACE_SET('',(#{face}));
#9001=CARTESIAN_POINT('',(0.,0.,0.));
#9002=AXIS2_PLACEMENT_3D('',#9001,$,$);
#9003=REPRESENTATION_MAP(#9002,#9004);\n",
        );
        let models: Vec<String> = (10_000..11_000).map(|id| format!("#{id}")).collect();
        for model in &models {
            writeln!(records, "{model}=FACE_BASED_SURFACE_MODEL('',(#9000));").unwrap();
        }
        let of = models.join(",");
        writeln!(
            records,
            "#9004=SHAPE_REPRESENTATION('',({of}),#{{context}});"
        )
        .unwrap();
        let items: Vec<String> = (20_000..20_000 + maps).map(|id| format!("#{id}")).collect();
        for item in &items {
            writeln!(records, "{item}=MAPPED_ITEM('',#9003,#9002);").unwrap();
        }
        let items = items.join(",");
        // The other order: a representation of its own, which comes after the solid's.
        let after = format!(
            "{records}#9005=SHAPE_REPRESENTATION('',({items}),#{{context}});
#9006=SHAPE_REPRESENTATION_RELATIONSHIP('','',#{{rep}},#9005);"
        );
        for (item, records) in [(&items[..], &records), ("", &after)] {
            let (ex, solid) = beside(item, records);
            let got = read_in(&ex);
            let (what, placed) = (format!("{maps} maps"), &got.products.placed);
            let first: Vec<_> = placed.iter().filter(|p| p.body == solid).collect();
            assert_eq!(first.len(), 1, "{what}");
            assert_eq!((first[0].number, placed.len()), (0, 1 + sheets), "{what}");
            let limit = ImportWarning::BodiesLeftOut { limit: 10_000 };
            let expected = if maps == 1 { vec![] } else { vec![limit] };
            assert_eq!(got.report.warnings, expected, "{what}");
        }
    }
}

/// A second part lists the solid of the first in a representation without a length unit. It takes
/// that of a related one only where that lists what always lent it: a surface model of shells
/// does, curves and a face-based model do not, whichever of the two comes first in the file.
#[test]
fn curves_and_face_based_models_lend_no_length() {
    for (listed, lends) in [("#9020", false), ("#9021", false), ("#9022", true)] {
        for (bare, inch) in [(9_100, 9_200), (9_200, 9_100)] {
            let records = format!(
                "#9000=CONNECTED_FACE_SET('',(#{{face}}));
#9001=CARTESIAN_POINT('',(0.,0.,0.));
#9002=PRODUCT_DEFINITION('second','',$,$);
#9003=PRODUCT_DEFINITION_SHAPE('','',#9002);
#9004=SHAPE_DEFINITION_REPRESENTATION(#9003,#{bare});
#9010=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));
#9011=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#9010);
#9012=DIMENSIONAL_EXPONENTS(1.,0.,0.,0.,0.,0.,0.);
#9013=(CONVERSION_BASED_UNIT('INCH',#9011)LENGTH_UNIT()NAMED_UNIT(#9012));
#9014=(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.));
#9015=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNIT_ASSIGNED_CONTEXT((#9013,#9014))\
REPRESENTATION_CONTEXT('',''));
#9016=(GEOMETRIC_REPRESENTATION_CONTEXT(3)REPRESENTATION_CONTEXT('',''));
#9020=GEOMETRIC_CURVE_SET('',(#9001));
#9021=FACE_BASED_SURFACE_MODEL('',(#9000));
#9022=SHELL_BASED_SURFACE_MODEL('',(#9023));
#9023=OPEN_SHELL('',(#{{face}}));
#{bare}=SHAPE_REPRESENTATION('',(#{{solid}}),#9016);
#{inch}=SHAPE_REPRESENTATION('',({listed}),#9015);
#9300=SHAPE_REPRESENTATION_RELATIONSHIP('','',#{bare},#{inch});"
            );
            let (ex, solid) = beside("", &records);
            let products = read_in(&ex).products;
            let second = products.parts.iter().position(|p| p.definition == 9_002);
            let of_second = |i: usize| Some(products.instances[i].part) == second;
            let mut placed = products.placed.iter();
            let copy = placed.find(|p| p.body == solid && of_second(p.instance));
            let copy = copy.unwrap();
            let size = match &copy.world {
                World::Placed(at) => Some(at.x_axis().length()),
                World::Unplaced(_) => None,
            };
            let what = format!("{listed} in #{inch}: {:?}", copy.world);
            assert_eq!(size.is_some(), lends, "{what}");
            assert!(size.is_none_or(|s| (s - 25.4).abs() < 1e-9), "{what}");
        }
    }
}

/// Sets of curves take nothing from the list of construction geometry either: one set listed
/// more often than a read walks leaves the plane of the sketch beside it listed.
#[test]
fn many_curves_cost_no_construction_geometry() {
    let sets = vec!["#30"; 100_002].join(",");
    let ex = file(&format!(
        "#20=SHAPE_REPRESENTATION('',({sets}),#14);
#30=GEOMETRIC_CURVE_SET('',(#100));
#40=PLANE('',#101);
#41=CONSTRUCTIVE_GEOMETRY_REPRESENTATION('',(#40),#14);
#42=CONSTRUCTIVE_GEOMETRY_REPRESENTATION_RELATIONSHIP('','',#20,#41);"
    ));
    let products = read_in(&ex).products;
    let items: Vec<_> = products
        .construction
        .iter()
        .map(|i| (i.entity, i.part))
        .collect();
    assert_eq!(items, [(40, Some(0))]);
    assert_eq!(products.curves.len(), 1);
}
