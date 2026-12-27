// Written for solidcorex. Apache-2.0.
//! What a solid by construction is refused for: each with its name, and nothing else of the file
//! lost for it.

use scx_p21::P21Error;
use scx_p21::error::{Counted, Limit};
use scx_step::{BuildError, SkipReason};

use super::*;

/// The placements a fault is written against, and a good block #100.
pub(super) fn beside(record: &str) -> String {
    beside_at(PLAIN, record)
}

/// [`beside`], against the placements of `place`.
fn beside_at(place: Place, record: &str) -> String {
    let good = "#100=BLOCK('good',#30,1.,2.,3.);";
    let records = format!("{}{good}\n#40={record};", place.records());
    part(Unit::Mm, "#40,#100", &records)
}

/// The fault of the one body skipped of `text`, the good one built all the same.
pub(super) fn fault(text: &str) -> P21Error {
    let got = read(text);
    assert_eq!(got.built.len(), 1, "{:?}", got.unbuilt);
    assert_eq!(got.built[0].entity, 100);
    near(measure(&got.built[0].body).volume, 6.0, 6.0, "volume");
    assert!(got.unbuilt.is_empty(), "{:?}", got.unbuilt);
    // Skipped, so not unused as well.
    assert_eq!(unused(&got.read.report), []);
    let [skipped] = &got.read.skipped[..] else {
        panic!("{:?}", got.read.skipped);
    };
    assert_eq!(skipped.entity, 40);
    match &skipped.why {
        SkipReason::Malformed(e) => (**e).clone(),
        why => panic!("{why:?}"),
    }
}

/// Sizes that are zero, negative, not finite or against one another, by the name of the fault.
#[test]
fn a_size_that_is_none() {
    for (record, name) in [
        ("BLOCK('',#30,0.,20.,30.)", "solid_size"),
        ("BLOCK('',#30,10.,-20.,30.)", "solid_size"),
        ("BLOCK('',#30,10.,20.,1.E400)", "bad_param"),
        ("BLOCK('',#30,10.,20.,$)", "bad_param"),
        ("BLOCK('',#30,10.,20.)", "bad_param"),
        ("RIGHT_CIRCULAR_CYLINDER('',#31,0.,5.)", "solid_size"),
        ("RIGHT_CIRCULAR_CYLINDER('',#31,20.,-5.)", "solid_size"),
        ("RIGHT_CIRCULAR_CONE('',#31,0.,5.,0.5)", "solid_size"),
        ("RIGHT_CIRCULAR_CONE('',#31,20.,-5.,0.5)", "solid_cone"),
        ("RIGHT_CIRCULAR_CONE('',#31,20.,5.,-0.5)", "solid_cone"),
        ("RIGHT_CIRCULAR_CONE('',#31,20.,5.,1.6)", "solid_cone"),
        ("RIGHT_CIRCULAR_CONE('',#31,20.,0.,0.)", "solid_cone"),
        ("SPHERE('',0.,#32)", "solid_size"),
        ("SPHERE('',-1.E400,#32)", "bad_param"),
        ("TORUS('',#31,2.,10.)", "solid_torus"),
        ("TORUS('',#31,2.,2.)", "solid_torus"),
        ("TORUS('',#31,-10.,2.)", "solid_size"),
        ("RIGHT_ANGULAR_WEDGE('',#30,10.,20.,30.,10.)", "solid_wedge"),
        ("RIGHT_ANGULAR_WEDGE('',#30,10.,20.,30.,-1.)", "solid_wedge"),
        ("RIGHT_ANGULAR_WEDGE('',#30,10.,20.,0.,4.)", "solid_size"),
    ] {
        assert_eq!(fault(&beside(record)).name(), name, "{record}");
    }
}

/// Placements that are none: left out, not in the file, of another kind, the solid itself, one of
/// no direction, and one whose two directions are one.
#[test]
fn a_placement_that_is_none() {
    for (record, name) in [
        ("BLOCK('',$,10.,20.,30.)", "bad_param"),
        ("BLOCK('',#999,10.,20.,30.)", "missing"),
        ("BLOCK('',#31,10.,20.,30.)", "wrong_type"),
        ("BLOCK('',#40,10.,20.,30.)", "wrong_type"),
        ("SPHERE('',5.,#40)", "wrong_type"),
        ("TORUS('',#30,10.,2.)", "wrong_type"),
        (
            "TORUS('',#41,10.,2.);\n#41=AXIS1_PLACEMENT('',#32,#42);\n#42=DIRECTION('',(0.,0.,0.))",
            "zero_direction",
        ),
        (
            "BLOCK('',#41,1.,1.,1.);\n#41=AXIS2_PLACEMENT_3D('',#32,#33,#33)",
            "solid_placement",
        ),
        (
            "TORUS('',#41,10.,2.);\n#41=AXIS1_PLACEMENT('',#41,#33)",
            "wrong_type",
        ),
    ] {
        assert_eq!(fault(&beside(record)).name(), name, "{record}");
    }
}

/// A size within the document's resolution is a number like any other, and no body: the build
/// says so of it alone.
#[test]
fn a_size_too_small_for_a_body() {
    let got = read(&beside("BLOCK('',#30,10.,20.,1.E-7)"));
    assert_eq!(got.built.len(), 1);
    assert!(got.read.skipped.is_empty());
    let [unbuilt] = &got.unbuilt[..] else {
        panic!("{:?}", got.unbuilt);
    };
    assert_eq!(unbuilt.entity, 40);
    assert!(matches!(unbuilt.why, BuildError::Solid { entity: 40, .. }));
    assert_eq!(unbuilt.why.name(), "size");
}

/// A ring whose hole the document does not tell from none is refused with how wide it is, however
/// the file gives it, and no other body with it. One a little wider is a ring.
#[test]
fn a_ring_that_closes() {
    let turned = |x: f64, radius: f64| {
        let record = format!(
            "REVOLVED_AREA_SOLID('',#50,#61,6.283185307179586);
#50=CURVE_BOUNDED_SURFACE('',#51,(#52),.F.);
#51=PLANE('',#30);
#52=OUTER_BOUNDARY_CURVE('',(#53),.F.);
#53=COMPOSITE_CURVE_SEGMENT(.CONTINUOUS.,.T.,#54);
#54=CIRCLE('',#55,{radius:?});
#55=AXIS2_PLACEMENT_3D('',#56,$,$);
#56=CARTESIAN_POINT('',({x:?},7.,0.));
#60=DIRECTION('',(0.,1.,0.));
#61=AXIS1_PLACEMENT('',#32,#60)"
        );
        beside(&record)
    };
    let torus = |major: f64, minor: f64| beside(&format!("TORUS('',#31,{major:?},{minor:?})"));
    for (major, minor) in [(10.0, 9.9999999), (10.0, 9.999995), (0.1, 0.0999999)] {
        for text in [torus(major, minor), turned(major, minor)] {
            assert_eq!(unbuilt(&text), "step_ring_closes", "{major}, {minor}");
            let why = &read(&text).unbuilt[0].why;
            let BuildError::RingCloses { entity, hole, zone } = *why else {
                panic!("{why:?}");
            };
            assert_eq!((entity, zone), (40, 1e-5));
            // As closely as numbers of the radii's size are kept.
            near(hole.unwrap(), major - minor, 1e-4, "hole");
            assert!(why.to_string().contains("solid #40"), "{why}");
        }
    }
    for text in [torus(10.0, 9.9999), turned(10.0, 9.9999)] {
        let got = read(&text);
        assert_eq!(got.built.len(), 2, "{:?}", got.unbuilt);
        for b in &got.built {
            assert!(b.findings.list.is_empty(), "{:?}", b.findings.list);
            assert!(b.notes.is_empty(), "{:?}", b.notes);
        }
    }
}

/// Where the part stands is no part of its hole: far along the ring's own axis, far across it, and
/// turned, a ring that closes is refused and one a little wider is built, by its `TORUS` and by its
/// circle.
#[test]
fn a_ring_that_closes_anywhere() {
    let mut places = vec![PLAIN, TURNED];
    for far in [1e3, 131_072.0, 16_777_216.0] {
        places.push(Place {
            at: [0.0, 0.0, far],
            ..PLAIN
        });
        places.push(Place {
            at: [0.0, far, 0.0],
            ..PLAIN
        });
        places.push(Place {
            at: [far, 0.0, 0.0],
            ..PLAIN
        });
    }
    places.push(Place {
        at: [131_072.0, 1e3, 7.0],
        ..TURNED
    });
    for place in places {
        // The turned circle stands in the plane of the placement, round its y axis.
        let centre = list(place.point([10.0, 7.0, 0.0]));
        let up = list(place.direction([0.0, 1.0, 0.0]));
        let turned = |radius: f64| {
            format!(
                "REVOLVED_AREA_SOLID('',#50,#61,6.283185307179586);
#50=CURVE_BOUNDED_SURFACE('',#51,(#52),.F.);
#51=PLANE('',#30);
#52=OUTER_BOUNDARY_CURVE('',(#53),.F.);
#53=COMPOSITE_CURVE_SEGMENT(.CONTINUOUS.,.T.,#54);
#54=CIRCLE('',#55,{radius:?});
#55=AXIS2_PLACEMENT_3D('',#56,#33,#34);
#56=CARTESIAN_POINT('',{centre});
#60=DIRECTION('',{up});
#61=AXIS1_PLACEMENT('',#32,#60)"
            )
        };
        let torus = |radius: f64| format!("TORUS('',#31,10.,{radius:?})");
        // The least of these is two to the power of -27.
        let holes = [5e-6, 1e-7, 7.450580596923828e-9].map(|by| 10.0 - by);
        for record in holes.iter().flat_map(|r| [torus(*r), turned(*r)]) {
            let name = unbuilt(&beside_at(place, &record));
            assert_eq!(name, "step_ring_closes", "{place:?}: {record}");
        }
        for record in [torus(9.9999), turned(9.9999)] {
            let got = read(&beside_at(place, &record));
            assert_eq!(got.built.len(), 2, "{place:?}: {:?}", got.unbuilt);
            let notes: Vec<_> = got.built.iter().flat_map(|b| &b.notes).collect();
            assert!(notes.is_empty(), "{place:?}: {notes:?}");
        }
    }
}

/// Every way to build a file's bodies gives the same solid, and the same refusal.
#[test]
fn no_option_makes_another_of_it() {
    let ex = exchange(&beside("BLOCK('',#30,10.,20.,1.E-7)"));
    let options = [
        ReadOptions::default().closing_gaps(),
        ReadOptions::default().healing(),
        ReadOptions::default().keeping_refused_as_surfaces(),
    ];
    for opts in options {
        let got = run(|cx| import(&ex, &opts, cx)).unwrap();
        assert_eq!(got.built.len(), 1);
        assert_eq!(got.built[0].body.faces().count(), 6);
        assert_eq!(got.unbuilt.len(), 1);
        assert_eq!(got.unbuilt[0].why.name(), "size");
    }
}

/// Without units such a solid is skipped, and the file is read all the same, as it was when the
/// solid was read by nobody.
#[test]
fn a_solid_without_units_refuses_no_file() {
    let text = beside("BLOCK('',#30,10.,20.,30.)");
    let text = text.replace("GLOBAL_UNIT_ASSIGNED_CONTEXT((#10,#11,#12))", "");
    let got = read(&text);
    assert!(got.built.is_empty());
    let skipped: Vec<u64> = got.read.skipped.iter().map(|s| s.entity).collect();
    assert_eq!(skipped, [40, 100]);
}

/// The rectangle 10 x 20 as #50, on the plane #51, in the boundary #52 of one segment #53 of the
/// polyline #54; #55 is z.
const RECTANGLE: &str = "#50=CURVE_BOUNDED_SURFACE('',#51,(#52),.F.);
#51=PLANE('',#30);
#52=OUTER_BOUNDARY_CURVE('',(#53),.F.);
#53=COMPOSITE_CURVE_SEGMENT(.CONTINUOUS.,.T.,#54);
#54=POLYLINE('',(#56,#57,#58,#59,#56));
#55=DIRECTION('',(0.,0.,1.));
#56=CARTESIAN_POINT('',(5.,0.,0.));
#57=CARTESIAN_POINT('',(15.,0.,0.));
#58=CARTESIAN_POINT('',(15.,20.,0.));
#59=CARTESIAN_POINT('',(5.,20.,0.));
#60=DIRECTION('',(0.,1.,0.));
#61=AXIS1_PLACEMENT('',#32,#60);";

/// [`beside`], with the records of [`RECTANGLE`], `from` in them written as `to`.
fn swept(record: &str, (from, to): (&str, &str)) -> String {
    assert!(RECTANGLE.contains(from), "{from}");
    let text = beside(record);
    text.replace("#40=", &format!("{}\n#40=", RECTANGLE.replace(from, to)))
}

const AS_IT_IS: (&str, &str) = ("", "");
const EXTRUDED: &str = "EXTRUDED_AREA_SOLID('',#50,#55,30.)";
const REVOLVED: &str = "REVOLVED_AREA_SOLID('',#50,#61,1.)";

/// Depths, angles, directions and axes that are none.
#[test]
fn a_sweep_that_is_none() {
    // What the others are written against is a body.
    for record in [EXTRUDED, REVOLVED] {
        let got = read(&swept(record, AS_IT_IS));
        assert_eq!(got.built.len(), 2, "{record}: {:?}", got.unbuilt);
    }
    for (record, name) in [
        ("EXTRUDED_AREA_SOLID('',#50,#55,0.)", "solid_size"),
        ("EXTRUDED_AREA_SOLID('',#50,#55,-30.)", "solid_size"),
        ("EXTRUDED_AREA_SOLID('',#50,#55,1.E400)", "bad_param"),
        ("EXTRUDED_AREA_SOLID('',#50,#55,$)", "bad_param"),
        ("EXTRUDED_AREA_SOLID('',#50,$,30.)", "bad_param"),
        ("EXTRUDED_AREA_SOLID('',#50,#32,30.)", "wrong_type"),
        ("EXTRUDED_AREA_SOLID('',#50,#60,30.)", "solid_direction"),
        ("EXTRUDED_AREA_SOLID('',$,#55,30.)", "bad_param"),
        ("EXTRUDED_AREA_SOLID('',#40,#55,30.)", "wrong_type"),
        ("EXTRUDED_AREA_SOLID('',#999,#55,30.)", "missing"),
        ("EXTRUDED_FACE_SOLID('',#50,#55,30.)", "wrong_type"),
        ("EXTRUDED_FACE_SOLID('',#40,#55,30.)", "wrong_type"),
        ("REVOLVED_AREA_SOLID('',#50,#61,0.)", "solid_turn"),
        ("REVOLVED_AREA_SOLID('',#50,#61,-1.)", "solid_turn"),
        ("REVOLVED_AREA_SOLID('',#50,#61,6.3)", "solid_turn"),
        ("REVOLVED_AREA_SOLID('',#50,#61,1.E400)", "bad_param"),
        ("REVOLVED_AREA_SOLID('',#50,$,1.)", "bad_param"),
        ("REVOLVED_AREA_SOLID('',#50,#30,1.)", "wrong_type"),
        // Square to the plane, and beside it.
        ("REVOLVED_AREA_SOLID('',#50,#31,1.)", "solid_axis"),
        (
            "REVOLVED_AREA_SOLID('',#50,#41,1.);
#41=AXIS1_PLACEMENT('',#42,#60);\n#42=CARTESIAN_POINT('',(0.,0.,0.1))",
            "solid_axis",
        ),
        // The axis left out is z, here the normal of the plane.
        (
            "REVOLVED_AREA_SOLID('',#50,#41,1.);\n#41=AXIS1_PLACEMENT('',#32,$)",
            "solid_axis",
        ),
    ] {
        assert_eq!(fault(&swept(record, AS_IT_IS)).name(), name, "{record}");
    }
}

/// Areas that are none by what they say: no plane, no boundary or too much of one, and curves
/// that are made of themselves.
#[test]
fn an_area_that_is_none() {
    for (from, to, name) in [
        (
            "PLANE('',#30)",
            "CYLINDRICAL_SURFACE('',#30,5.)",
            "wrong_type",
        ),
        ("PLANE('',#30)", "PLANE('',#51)", "wrong_type"),
        ("#51,(#52),.F.", "#50,(#52),.F.", "wrong_type"),
        ("(#52),.F.", "(#52),.T.", "solid_boundary"),
        ("(#52),.F.", "(#52,#52),.F.", "solid_boundary"),
        ("(#52),.F.", "(),.F.", "solid_boundary"),
        ("(#52),.F.", "$,.F.", "bad_param"),
        ("(#52),.F.", "(#999),.F.", "missing"),
        (".T.,#54", ".T.,#52", "cycle"),
        (
            ".T.,#54);",
            ".T.,#62);\n#62=COMPOSITE_CURVE('',(#53),.F.);",
            "cycle",
        ),
        (".T.,#54", ".T.,#999", "missing"),
        ("(#53)", "(#54)", "wrong_type"),
    ] {
        for record in [EXTRUDED, REVOLVED] {
            let why = fault(&swept(record, (from, to)));
            assert_eq!(why.name(), name, "{record}: {to}");
        }
    }
    // A face of no edges, one of a face, and one on itself.
    for (face, name) in [
        ("FACE_SURFACE('',(),#51,.T.)", "solid_boundary"),
        ("FACE_SURFACE('',(#41),#51,.T.)", "wrong_type"),
        (
            "FACE_SURFACE('',(#42),#41,.T.);\n#42=FACE_BOUND('',#43,.T.);\n#43=POLY_LOOP('',(#56))",
            "wrong_type",
        ),
        (
            "FACE_SURFACE('',(#42),#51,.T.);\n#42=FACE_BOUND('',#42,.T.)",
            "wrong_type",
        ),
    ] {
        let record = format!("EXTRUDED_FACE_SOLID('',#41,#55,30.);\n#41={face}");
        assert_eq!(fault(&swept(&record, AS_IT_IS)).name(), name, "{face}");
    }
}

/// The name of the fault of the one body of `text` that is not built, the good one built.
fn unbuilt(text: &str) -> &'static str {
    let got = read(text);
    assert!(got.read.skipped.is_empty(), "{:?}", got.read.skipped);
    assert_eq!(got.built.len(), 1);
    let [unbuilt] = &got.unbuilt[..] else {
        panic!("{:?}", got.unbuilt);
    };
    assert_eq!(unbuilt.entity, 40);
    unbuilt.why.name()
}

/// Areas whose curves bound none, as drawn: the build says so.
#[test]
fn curves_that_bound_no_area() {
    let two = "(#52,#62),.F.);\n#62=BOUNDARY_CURVE('',(#63),.F.);
#63=COMPOSITE_CURVE_SEGMENT(.CONTINUOUS.,.T.,#64);\n#64=CIRCLE('',#65,1.);
#65=AXIS2_PLACEMENT_3D('',#66,$,$);\n#66=CARTESIAN_POINT('',";
    let circle = |at: &str| format!("{two}{at});");
    for (from, to, name) in [
        // One side missing.
        ("#58,#59,#56)", "#58,#59)", "curve_regions_open"),
        // Two corners changed over: the sides cross.
        ("#57,#58,#59,#56)", "#58,#57,#59,#56)", "curve_regions_loop"),
        ("(15.,20.,0.)", "(15.,20.,1.)", "curve_regions_off_plane"),
        ("(#52),.F.);", &circle("(30.,5.,0.)"), "step_area_parts"),
        (
            "(#52),.F.);",
            &circle("(15.,5.,0.)"),
            "curve_regions_crossing",
        ),
        (
            "(#52),.F.);",
            &circle("(14.,5.,0.)"),
            "curve_regions_touching",
        ),
        // A line has no ends; a curve trimmed out of itself is none.
        (
            "POLYLINE('',(#56,#57,#58,#59,#56));",
            "LINE('',#56,#62);\n#62=VECTOR('',#60,1.);",
            "step_bad_geometry",
        ),
        (
            "POLYLINE('',(#56,#57,#58,#59,#56));",
            "TRIMMED_CURVE('',#54,(#56),(#57),.T.,.CARTESIAN.);",
            "too_deep",
        ),
    ] {
        for record in [EXTRUDED, REVOLVED] {
            assert_eq!(unbuilt(&swept(record, (from, to))), name, "{record}: {to}");
        }
    }
    // The axis through the area.
    let through = ("#61=AXIS1_PLACEMENT('',#32", "#61=AXIS1_PLACEMENT('',#62");
    let record = format!("{REVOLVED};\n#62=CARTESIAN_POINT('',(10.,0.,0.))");
    assert_eq!(unbuilt(&swept(&record, through)), "crosses_axis");
}

/// An area of more loops than are read is refused before they are nested.
#[test]
fn an_area_of_very_many_loops() {
    let count = 2_001;
    let (mut ids, mut more) = (String::from("#52"), String::new());
    for k in 0..count {
        let at = 1_000 + 5 * k;
        ids += &format!(",#{at}");
        more += &format!(
            "#{at}=BOUNDARY_CURVE('',(#{}),.F.);
#{}=COMPOSITE_CURVE_SEGMENT(.CONTINUOUS.,.T.,#{});
#{}=CIRCLE('',#{},0.01);
#{}=AXIS2_PLACEMENT_3D('',#{},$,$);
#{}=CARTESIAN_POINT('',({:?},{:?},0.));\n",
            at + 1,
            at + 1,
            at + 2,
            at + 2,
            at + 3,
            at + 3,
            at + 4,
            at + 4,
            5.5 + 0.1 * f64::from(k % 90),
            0.5 + 0.1 * f64::from(k / 90),
        );
    }
    let text = swept(EXTRUDED, ("(#52)", &format!("({ids})")));
    let text = text.replace("#40=", &format!("{more}#40="));
    assert_eq!(unbuilt(&text), "too_many_items");
}

/// So is one of a single polyline that comes back to its first point more often: 2,001 triangles of
/// one corner, each a loop of three of its lines.
#[test]
fn a_polyline_of_very_many_loops() {
    let count = 2_001;
    let (mut ids, mut more) = (String::from("#56"), String::new());
    for k in 0..count {
        let at = 1_000 + 2 * k;
        ids += &format!(",#{at},#{},#56", at + 1);
        for (id, off) in [(at, 0.0), (at + 1, 2e-3)] {
            let to = list([25.0, 4e-3 * f64::from(k) + off, 0.0]);
            more += &format!("#{id}=CARTESIAN_POINT('',{to});\n");
        }
    }
    let text = swept(EXTRUDED, ("(#56,#57,#58,#59,#56)", &format!("({ids})")));
    let text = text.replace("#40=", &format!("{more}#40="));
    assert_eq!(unbuilt(&text), "too_many_items");
}

/// An area whose boundary is `segments` times a polyline of 1,000 lines, there and back between two
/// points.
fn many_times(segments: usize) -> String {
    let points = vec!["#56,#57"; 500].join(",") + ",#56";
    let all = vec!["#53"; segments].join(",");
    let text = swept(EXTRUDED, ("(#53)", &format!("({all})")));
    text.replace("(#56,#57,#58,#59,#56)", &format!("({points})"))
}

/// A curve that lists one long polyline many times is refused before all of its lines are listed: here
/// 1,001 times 1,000 of them.
#[test]
fn an_area_of_very_many_lines() {
    let why = operations::unbuilt(&many_times(1_001));
    let BuildError::Malformed(why) = why else {
        panic!("{why:?}");
    };
    let (id, what, limit) = (50, Counted::Curves, 1_000_000);
    let count = limit + 1;
    let many = Limit::TooManyItems {
        id,
        what,
        count,
        limit,
    };
    assert_eq!(*why, P21Error::Exhausted(many));
}

/// The lines round an area are counted on the budget of the build: 4,000 of them, more than there may
/// be loops, on 3,000.
#[test]
fn lines_on_the_budget() {
    let ex = exchange(&many_times(4));
    let read = scx_step::read(&ex, &ReadOptions::default()).unwrap();
    let body = read.bodies.iter().find(|b| b.entity == 40).unwrap();
    let build = |budget: u64| {
        let (doc, stop) = (Document::default(), Stop::new());
        let settings = Settings::new().with_budget(budget);
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        scx_step::build(&ex, body, &mut cx).unwrap_err()
    };
    let why = build(3_000);
    assert!(matches!(why, BuildError::Exhausted(_)), "{why:?}");
    // Of which all but the first close a loop.
    assert_eq!(build(100_000).name(), "too_many_items");
}

/// A face whose bounds share one long loop would be read with many more edges than the file has:
/// it is refused before they are listed.
#[test]
fn an_area_of_very_many_edges() {
    let refs = |ids: std::ops::Range<u64>| ids.map(|i| format!("#{i}")).collect::<Vec<_>>();
    let mut records =
        String::from("#70=VERTEX_POINT('',#56);\n#71=EDGE_CURVE('',#70,#70,#54,.T.);\n");
    for id in 1_000..2_001 {
        records += &format!("#{id}=ORIENTED_EDGE('',*,*,#71,.T.);\n");
        records += &format!("#{}=FACE_BOUND('',#72,.T.);\n", id + 2_000);
    }
    records += &format!("#72=EDGE_LOOP('',({}));\n", refs(1_000..2_001).join(","));
    let bounds = refs(3_000..4_001).join(",");
    let record = format!(
        "EXTRUDED_FACE_SOLID('',#41,#55,30.);\n{records}#41=FACE_SURFACE('',({bounds}),#51,.T.)"
    );
    let mut why = fault(&swept(&record, AS_IT_IS));
    while let P21Error::Within { source, .. } = why {
        why = *source;
    }
    let P21Error::Exhausted(Limit::TooManyItems { what, count, .. }) = why else {
        panic!("{why:?}");
    };
    assert_eq!((what, count), (Counted::Uses, 1_000 * 1_001));
}

/// A long spline that many edges of a face run against counts for each of them: turning it makes
/// all its points anew.
#[test]
fn a_long_spline_turned_very_often() {
    const POINTS: u64 = 20_000;
    const TIMES: u64 = 210;
    let refs =
        |ids: std::ops::Range<u64>| ids.map(|i| format!("#{i}")).collect::<Vec<_>>().join(",");
    let mut records = String::new();
    for k in 0..POINTS {
        let at = [k as f64 * 1e-3, (k % 2) as f64, 0.0];
        records += &format!("#{}=CARTESIAN_POINT('',{});\n", 10_000 + k, list(at));
    }
    for k in 0..TIMES {
        records += &format!("#{}=ORIENTED_EDGE('',*,*,#73,.F.);\n", 1_000 + k);
    }
    let last = 10_000 + POINTS - 1;
    let inner = refs(10_000..10_000 + POINTS);
    let (ones, knots) = (
        vec!["1"; POINTS as usize - 2].join(","),
        (1..POINTS - 1)
            .map(|k| format!("{k}."))
            .collect::<Vec<_>>()
            .join(","),
    );
    records += &format!(
        "#70=VERTEX_POINT('',#10000);\n#71=VERTEX_POINT('',#{last});
#72=B_SPLINE_CURVE_WITH_KNOTS('',1,({inner}),.UNSPECIFIED.,.F.,.F.,(2,{ones},2),(0.,{knots},{}.),.UNSPECIFIED.);
#73=EDGE_CURVE('',#70,#71,#72,.T.);
#74=EDGE_LOOP('',({}));
#75=FACE_OUTER_BOUND('',#74,.T.);
",
        POINTS - 1,
        refs(1_000..1_000 + TIMES)
    );
    let record = format!(
        "EXTRUDED_FACE_SOLID('',#41,#55,30.);\n{records}#41=FACE_SURFACE('',(#75),#51,.T.)"
    );
    assert_eq!(unbuilt(&swept(&record, AS_IT_IS)), "too_many_items");
}

/// An axis that leans out of the plane by a rounded direction is one of it for a small area, and
/// for one so large that its far end would be off by more than an end of a curve may be, none.
#[test]
fn an_axis_that_leans_too_far_for_its_area() {
    let axis = "#61=AXIS1_PLACEMENT('',#32,#62);\n#62=DIRECTION('',(0.,1.,5.E-7))";
    let leaning = ("#61=AXIS1_PLACEMENT('',#32,#60);", "");
    let long = |to: &str| {
        let text = swept(&format!("{REVOLVED};\n{axis}"), leaning);
        text.replace("(15.,20.,0.)", &format!("(15.,{to},0.)"))
            .replace("(5.,20.,0.)", &format!("(5.,{to},0.)"))
    };
    let got = read(&long("1500."));
    assert_eq!(got.built.len(), 2, "{:?}", got.unbuilt);
    assert_eq!(unbuilt(&long("2500.")), "solid_axis");
    // A file that states a greater uncertainty allows as much.
    let rough = long("2500.").replace("LENGTH_MEASURE(1.E-6)", "LENGTH_MEASURE(0.01)");
    assert_eq!(read(&rough).built.len(), 2);
}
