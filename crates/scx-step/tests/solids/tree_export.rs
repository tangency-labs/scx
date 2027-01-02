// Written for solidcorex. Apache-2.0.
//! Trees of operations and copies on output (issue 705). Start from what the import hands the
//! caller, as for the sweeps.

use std::f64::consts::PI;
use std::sync::Arc;

use scx_num::fmath::{cos, sin};
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_p21::part42::geom::SolidOperator;
use scx_step::write::{
    Child, FileNames, Omitted, Part, Sweep, Tree, TreeCause, WriteError, plan, plan_files, write,
    write_files,
};
use scx_step::{Built, MAX_TREE_DEPTH, MAX_TREE_NODES};

use super::operations::{block, moved, rooted, tree};
use super::*;

/// The one body of `text` and what asks for it as a tree.
fn supplied(text: &str) -> (Brep, Tree) {
    let ex = exchange(text);
    let mut got = run(|cx| import(&ex, &ReadOptions::default(), cx)).unwrap();
    assert_eq!(got.built.len(), 1, "{:?}", got.unbuilt);
    let built = got.built.remove(0);
    let tree = Tree {
        source: *built.source_solid.unwrap(),
        exchange: ex.into(),
        context: got.read.bodies[0].context,
    };
    (built.body, tree)
}

/// The body #40 of `records` in `unit` and the frame `place`.
fn of(unit: Unit, place: Place, records: &str) -> (Brep, Tree) {
    supplied(&part(unit, "#40", &(place.records() + records)))
}

fn left(body: usize, cause: TreeCause) -> Omitted {
    Omitted::Tree { body, cause }
}

/// `body` asked for as `tree`: written as that alone, with so many records of each of `kinds`, and
/// read as the same body to the bit, sound and with its name.
fn written(body: &Brep, tree: Tree, kinds: &[(&str, usize)], what: &str) -> Built {
    let opts = WriteOptions::default().with_tree(0, 0, tree);
    let out = run(|cx| write_bodies("part", &[Body::new(NAME, body)], &opts, cx)).unwrap();
    assert_eq!(out.omitted, [], "{what}");
    assert!(out.faces[0][0].is_empty(), "{what}");
    let text = out.into_parts().0.text;
    let ex = exchange(&text);
    let count = |k: &str| ex.instances().filter(|(_, e)| e.name() == k).count();
    for (kind, n) in [
        ("CSG_SHAPE_REPRESENTATION", 1),
        ("MANIFOLD_SOLID_BREP", 0),
        ("SHELL_BASED_SURFACE_MODEL", 0),
    ] {
        assert_eq!(count(kind), n, "{what}: {kind}");
    }
    for (kind, n) in kinds {
        assert_eq!(count(kind), *n, "{what}: {kind}\n{text}");
    }
    let mut got = read(&text);
    assert!(got.unbuilt.is_empty(), "{what}: {:?}", got.unbuilt);
    assert!(got.read.skipped.is_empty(), "{what}: {:?}", got.read);
    assert_eq!(got.read.report.warnings, [], "{what}");
    assert_eq!(got.built.len(), 1, "{what}");
    let built = got.built.remove(0);
    assert_eq!(&*built.name, NAME, "{what}");
    assert!(built.body.same_content(body), "{what}");
    assert!(built.notes.is_empty() && built.findings.list.is_empty());
    let full = run(|cx| check(&built.body, cx, Scope::Full)).unwrap();
    assert!(
        full.list.is_empty() && full.undecided.is_empty(),
        "{what}: {full:?}"
    );
    built
}

/// The body #40 of what `records` gives, in both units, plain and turned, written as a tree of
/// `kinds` and held against its formulas.
fn round_trip(
    records: &dyn Fn(Place) -> String,
    kinds: &[(&str, usize)],
    faces: usize,
    [volume, area]: [f64; 2],
    centroid: [f64; 3],
) {
    for (unit, place) in [
        (Unit::Mm, PLAIN),
        (Unit::Mm, TURNED),
        (Unit::Inch, PLAIN),
        (Unit::Inch, TURNED),
    ] {
        let what = format!("{} in {unit:?} {place:?}", records(PLAIN));
        let (body, tree) = of(unit, place, &records(place));
        let built = written(&body, tree, kinds, &what);
        assert_eq!(built.body.faces().count(), faces, "{what}");
        let (m, mm) = (measure(&built.body), unit.mm());
        let (volume, area) = (volume * mm * mm * mm, area * mm * mm);
        near(m.volume, volume, volume, &what);
        near(m.area, area, area, &what);
        let centre = Point3::from_array(place.point(centroid).map(|c| c * mm));
        let off = m.centroid().unwrap().distance(centre);
        near(off, 0.0, 100.0 * mm, &what);
    }
}

/// A cylinder #`id` of the radius `r` and the height `h` from `at` up.
fn rod(id: u64, place: Place, at: [f64; 3], h: f64, r: f64) -> String {
    let solid = format!("#{id}=RIGHT_CIRCULAR_CYLINDER('',#{},{h:?},{r:?});", id + 2);
    format!("{solid}\n{}\n", moved(id + 1, place, at))
}

/// The block 10 x 20 x 30 less a hole of radius 3 through it, up from `at`.
fn drilled(place: Place, [x, y]: [f64; 2]) -> String {
    let more = format!(
        "#42=BLOCK('',#30,10.,20.,30.);\n{}",
        rod(200, place, [x, y, -1.0], 32.0, 3.0).replace("#200=", "#43=")
    );
    tree("DIFFERENCE", &more)
}

/// The block 10 x 20 x 30 from the origin, of two that are one on the other.
fn stacked(place: Place) -> String {
    let size = [10.0, 20.0, 15.0];
    let (low, high) = (
        block(200, place, [0.0; 3], size).replace("#200=", "#42="),
        block(210, place, [0.0, 0.0, 15.0], size).replace("#210=", "#43="),
    );
    tree("UNION", &format!("{low}\n{high}"))
}

#[test]
fn a_block_with_a_hole_is_one_operation() {
    round_trip(
        &|place| drilled(place, [5.0, 10.0]),
        &[
            ("CSG_SOLID", 1),
            ("BOOLEAN_RESULT", 1),
            ("BLOCK", 1),
            ("RIGHT_CIRCULAR_CYLINDER", 1),
        ],
        7,
        [6000.0 - 270.0 * PI, 2200.0 + 162.0 * PI],
        [5.0, 10.0, 15.0],
    );
}

#[test]
fn the_union_and_the_intersection_of_two_cubes() {
    let two = |operator: &'static str| {
        move |place: Place| {
            let cube = |id, x| block(id, place, [x; 3], [10.0; 3]);
            let more = format!(
                "{}\n{}",
                cube(200, 0.0).replace("#200=", "#42="),
                cube(210, 5.0).replace("#210=", "#43=")
            );
            tree(operator, &more)
        }
    };
    let kinds = [("CSG_SOLID", 1), ("BOOLEAN_RESULT", 1), ("BLOCK", 2)];
    round_trip(&two("UNION"), &kinds, 12, [1875.0, 1050.0], [7.5; 3]);
    round_trip(&two("INTERSECTION"), &kinds, 6, [125.0, 150.0], [7.5; 3]);
    let centre = (1000.0 * 5.0 - 125.0 * 7.5) / 875.0;
    round_trip(&two("DIFFERENCE"), &kinds, 9, [875.0, 600.0], [centre; 3]);
}

/// Three solids: two operations of one kind, which the build does at once; and two that differ,
/// the one before in the first or in the second operand, by itself or in a `CSG_SOLID`. Its own
/// `CSG_SOLID` and its name are no node, and are not written.
#[test]
fn trees_of_three() {
    let plate = |x: &str| format!("#{x}=BLOCK('',#30,30.,20.,10.);\n");
    let hole = |id: u64, place, x| rod(id, place, [x, 10.0, -1.0], 12.0, 3.0);
    let (volume, area) = (6000.0 - 180.0 * PI, 2200.0 + 84.0 * PI);
    let kinds = [
        ("CSG_SOLID", 1),
        ("BOOLEAN_RESULT", 2),
        ("BLOCK", 1),
        ("RIGHT_CIRCULAR_CYLINDER", 2),
    ];
    let twice = |place| {
        let more = "#42=BOOLEAN_RESULT('',.DIFFERENCE.,#44,#200);\n".to_owned()
            + &plate("44")
            + &hole(200, place, 7.0)
            + &hole(210, place, 23.0).replace("#210=", "#43=");
        tree("DIFFERENCE", &more)
    };
    round_trip(&twice, &kinds, 8, [volume, area], [15.0, 10.0, 5.0]);
    for wrapped in [false, true] {
        let both = move |place| {
            let holes = if wrapped {
                "#43=CSG_SOLID('holes',#45);\n#45="
            } else {
                "#43="
            };
            let more = format!("{holes}BOOLEAN_RESULT('',.UNION.,#200,#210);\n")
                + &plate("42")
                + &hole(200, place, 7.0)
                + &hole(210, place, 23.0);
            tree("DIFFERENCE", &more)
        };
        round_trip(&both, &kinds, 8, [volume, area], [15.0, 10.0, 5.0]);
    }
}

/// A half space by its surface and its side, also in a box, whose record nothing else has.
#[test]
fn half_spaces_keep_their_side() {
    let plane = |place: Place| {
        let normal = list(place.direction([1.0, 0.0, 0.0]));
        let up = list(place.direction([0.0, 0.0, 1.0]));
        let at = list(place.point([4.0, 0.0, 0.0]));
        format!(
            "#60=PLANE('',#61);\n#61=AXIS2_PLACEMENT_3D('',#62,#63,#64);
#62=CARTESIAN_POINT('',{at});\n#63=DIRECTION('',{normal});\n#64=DIRECTION('',{up});\n"
        )
    };
    for (operator, flag, wide, x) in [
        ("INTERSECTION", "T", 4.0, 2.0),
        ("INTERSECTION", "F", 6.0, 7.0),
        ("DIFFERENCE", "T", 6.0, 7.0),
        ("DIFFERENCE", "F", 4.0, 2.0),
    ] {
        let cut = move |place| {
            let more = format!(
                "#42=BLOCK('',#30,10.,20.,30.);\n#43=HALF_SPACE_SOLID('',#60,.{flag}.);\n{}",
                plane(place)
            );
            tree(operator, &more)
        };
        let kinds = [
            ("CSG_SOLID", 1),
            ("BOOLEAN_RESULT", 1),
            ("HALF_SPACE_SOLID", 1),
            ("PLANE", 1),
        ];
        let measures = [600.0 * wide, 1200.0 + 100.0 * wide];
        round_trip(&cut, &kinds, 6, measures, [x, 10.0, 15.0]);
    }
    // The box is along the axes of the part, so there is no turned one.
    for unit in [Unit::Mm, Unit::Inch] {
        let more = format!(
            "#42=BLOCK('',#45,3.,20.,30.);\n#43=BOXED_HALF_SPACE('',#60,.T.,#44);
#44=BOX_DOMAIN(#32,10.,20.,30.);\n{}\n{}",
            moved(45, PLAIN, [4.0, 0.0, 0.0]),
            plane(PLAIN)
        );
        let (body, asked) = of(unit, PLAIN, &tree("UNION", &more));
        let kinds = [
            ("BOXED_HALF_SPACE", 1),
            ("BOX_DOMAIN", 1),
            ("HALF_SPACE_SOLID", 0),
        ];
        let built = written(&body, asked, &kinds, "a box");
        let volume = 4200.0 * unit.mm() * unit.mm() * unit.mm();
        near(measure(&built.body).volume, volume, volume, "a box");
    }
}

/// A plate cut by a curved surface: the ball about the middle of its top.
#[test]
fn a_half_space_of_a_curved_surface() {
    let cut = |place| {
        let more = format!(
            "#42=BLOCK('',#30,30.,20.,10.);\n#43=HALF_SPACE_SOLID('',#60,.T.);
#60=SPHERICAL_SURFACE('',#61,4.);\n{}",
            moved(61, place, [15.0, 10.0, 10.0])
        );
        tree("DIFFERENCE", &more)
    };
    let dent = 2.0 / 3.0 * PI * 64.0;
    let volume = 6000.0 - dent;
    // The half ball's centre is 3/8 of its radius below the top.
    let z = (6000.0 * 5.0 - dent * (10.0 - 1.5)) / volume;
    round_trip(
        &cut,
        &[("HALF_SPACE_SOLID", 1), ("SPHERICAL_SURFACE", 1)],
        7,
        [volume, 2200.0 + 16.0 * PI],
        [15.0, 10.0, z],
    );
}

/// Areas moved and turned as operands, which are written as faces.
#[test]
fn sweeps_are_operands_by_their_faces() {
    let text = |place: Place| {
        let mut points = String::new();
        for (id, x, y) in [
            (101, 0., 0.),
            (102, 30., 0.),
            (103, 30., 20.),
            (104, 0., 20.),
        ] {
            let p = list(place.point([x, y, 0.0]));
            points += &format!("#{id}=CARTESIAN_POINT('',{p});\n");
        }
        let more = format!(
            "#42=EXTRUDED_AREA_SOLID('',#50,#33,10.);\n#50=CURVE_BOUNDED_SURFACE('',#51,(#52),.F.);
#51=PLANE('',#30);\n#52=OUTER_BOUNDARY_CURVE('',(#53),.F.);
#53=COMPOSITE_CURVE_SEGMENT(.CONTINUOUS.,.T.,#54);\n#54=POLYLINE('',(#101,#102,#103,#104,#101));
{points}{}",
            rod(200, place, [15.0, 10.0, -1.0], 12.0, 3.0).replace("#200=", "#43=")
        );
        tree("DIFFERENCE", &more)
    };
    for unit in [Unit::Mm, Unit::Inch] {
        let (body, asked) = of(unit, PLAIN, &text(PLAIN));
        let kinds = [
            ("CSG_SOLID", 1),
            ("BOOLEAN_RESULT", 1),
            ("EXTRUDED_FACE_SOLID", 1),
            ("ADVANCED_FACE", 1),
            ("EXTRUDED_AREA_SOLID", 0),
        ];
        let built = written(&body, asked, &kinds, "extruded");
        let volume = (6000.0 - 90.0 * PI) * unit.mm() * unit.mm() * unit.mm();
        near(measure(&built.body).volume, volume, volume, "extruded");
    }
}

/// Turned every way and far from the origin, in both units: the numbers of a node are its own, so the
/// tree is the body to the bit there too, and it is where its formulas say.
#[test]
fn a_tree_far_out_and_turned_is_the_same_body() {
    for unit in [Unit::Mm, Unit::Inch] {
        for turn in 1..=8 {
            let (a, b) = (0.6131 * f64::from(turn), 0.4 * f64::from(turn));
            let z = [sin(b) * cos(a), sin(b) * sin(a), cos(b)];
            let x = [cos(b) * cos(a), cos(b) * sin(a), -sin(b)];
            for out in [3., 700., 2e5] {
                let at = [out, -0.3 * out, 0.1 * out];
                let place = Place { at, z, x };
                let what = format!("turned {turn}, {out} out, in {unit:?}");
                let (body, asked) = of(unit, place, &drilled(place, [5.0, 10.0]));
                let built = written(&body, asked, &[("BOOLEAN_RESULT", 1)], &what);
                let (m, mm) = (measure(&built.body), unit.mm());
                let volume = (6000.0 - 270.0 * PI) * mm * mm * mm;
                assert!((m.volume - volume).abs() < 1e-7 * volume, "{what}: {m:?}");
                let centre = Point3::from_array(place.point([5., 10., 15.]).map(|c| c * mm));
                let off = m.centroid().unwrap().distance(centre);
                assert!(off < 1e-6 * mm, "{what}: {off:e}");
            }
        }
    }
}

/// The operator #900 that moves by `by` in the frame `place`, with its x axis turned round where
/// `mirrored`, and scales by `scale`.
fn operator(place: Place, by: [f64; 3], mirrored: bool, scale: f64) -> String {
    let x = if mirrored { -1.0 } else { 1.0 };
    let axes = [[x, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    let [a, b, c] = axes.map(|d| list(place.direction(d)));
    format!(
        "#900=CARTESIAN_TRANSFORMATION_OPERATOR_3D('','',#902,#903,#901,{scale:?},#904);
#901=CARTESIAN_POINT('',{});\n#902=DIRECTION('',{a});\n#903=DIRECTION('',{b});
#904=DIRECTION('',{c});\n",
        list(place.point(by))
    )
}

/// A mirrored copy of a wedge, which is no mirror image of itself moved, listed by itself: what is
/// copied goes into a `CSG_SOLID`, as the schema has it, whether the source had one or not. The
/// wedge is 10 wide at y = 0 and 4 at y = 20, so its middle is where the test of the copies has it.
#[test]
fn a_mirrored_copy_is_a_copy_of_a_solid() {
    let area = 140.0 * 2.0 + 30.0 * (10.0 + 4.0 + 20.0 + (400.0_f64 + 36.0).sqrt());
    // The half of the width squared, and y times the width, over the section.
    let x = (0..2000)
        .map(|k| {
            let w = 10.0 - 6.0 * (f64::from(k) + 0.5) / 2000.0;
            w * w / 2.0
        })
        .sum::<f64>()
        * 20.0
        / 2000.0
        / 140.0;
    let y = (10.0 * 200.0 - 6.0 * 8000.0 / 60.0) / 140.0;
    for (scale, wrapped) in [(1.0, false), (1.0, true), (0.5, false)] {
        let records = move |place| {
            let of = if wrapped {
                "#41=CSG_SOLID('was',#42);\n#42="
            } else {
                "#41="
            };
            format!(
                "#40=SOLID_REPLICA('{NAME}',#41,#900);\n{of}RIGHT_ANGULAR_WEDGE('',#45,10.,20.,30.,4.);
{}\n{}",
                moved(45, PLAIN, [0.0; 3]),
                operator(place, [3.0, -4.0, 5.0], true, scale)
            )
        };
        for (unit, place) in [(Unit::Mm, PLAIN), (Unit::Inch, TURNED)] {
            let what = format!("scaled by {scale}, in {unit:?}");
            let (body, asked) = of(unit, place, &records(place));
            let kinds = [
                ("SOLID_REPLICA", 1),
                ("CSG_SOLID", 1),
                ("RIGHT_ANGULAR_WEDGE", 1),
                ("BOOLEAN_RESULT", 0),
            ];
            let built = written(&body, asked, &kinds, &what);
            let (m, mm) = (measure(&built.body), unit.mm() * scale);
            let volume = 4200.0 * mm * mm * mm;
            near(m.volume, volume, volume, &what);
            near(m.area, area * mm * mm, area * mm * mm, &what);
            let c = m.centroid().unwrap();
            let want = [3.0 - scale * x, -4.0 + scale * y, 5.0 + scale * 15.0];
            let want = Point3::from_array(place.point(want).map(|c| c * unit.mm()));
            assert!(
                c.distance(want) < 1e-5 * unit.mm(),
                "{what}: {c:?}, {want:?}"
            );
        }
    }
}

/// The copy of a tree is one of a `CSG_SOLID` of its own; and in a tree a copy is an operand, of
/// another copy too. What several nodes are made of is written once, and two that are alike twice.
#[test]
fn copies_of_trees_and_in_trees() {
    let of_tree = |place| {
        let cut = drilled(place, [5.0, 10.0]).replace("#40=", "#49=");
        let by = operator(PLAIN, [1.0, 2.0, 3.0], false, 1.0);
        format!("#40=SOLID_REPLICA('{NAME}',#49,#900);\n{cut}{by}")
    };
    let (body, asked) = of(Unit::Mm, PLAIN, &of_tree(PLAIN));
    let kinds = [
        ("SOLID_REPLICA", 1),
        ("CSG_SOLID", 1),
        ("BOOLEAN_RESULT", 1),
    ];
    let built = written(&body, asked, &kinds, "of a tree");
    let centre = measure(&built.body).centroid().unwrap();
    near(
        centre.distance(Point3::new(6.0, 12.0, 18.0)),
        0.0,
        100.0,
        "of a tree",
    );

    // Three holes: one, its copy, and the copy of that.
    let holes = "#42=BOOLEAN_RESULT('',.DIFFERENCE.,#46,#44);
#46=BOOLEAN_RESULT('',.DIFFERENCE.,#45,#300);\n#45=BLOCK('',#30,30.,20.,10.);
#43=SOLID_REPLICA('',#44,#900);\n#44=SOLID_REPLICA('',#300,#900);\n";
    let more = format!(
        "{holes}{}{}",
        rod(300, PLAIN, [5.0, 10.0, -1.0], 12.0, 2.0),
        operator(PLAIN, [10.0, 0.0, 0.0], false, 1.0)
    );
    let (body, asked) = of(Unit::Mm, PLAIN, &tree("DIFFERENCE", &more));
    let kinds = [
        ("SOLID_REPLICA", 2),
        ("CSG_SOLID", 2),
        ("BOOLEAN_RESULT", 3),
        ("RIGHT_CIRCULAR_CYLINDER", 1),
    ];
    let built = written(&body, asked, &kinds, "holes");
    let volume = 6000.0 - 120.0 * PI;
    near(measure(&built.body).volume, volume, volume, "holes");

    let equal = format!(
        "#42=BLOCK('',#30,10.,20.,30.);\n#43=BLOCK('',#45,10.,20.,30.);\n{}",
        moved(45, PLAIN, [0.0; 3])
    );
    let (body, asked) = of(Unit::Mm, PLAIN, &tree("UNION", &equal));
    let built = written(&body, asked, &[("BLOCK", 2)], "equal");
    near(measure(&built.body).volume, 6000.0, 6000.0, "equal");
}

/// The body of `text` asked for as `asked`: its faces go out to the byte as without that, which is
/// said with `cause`, by the plan too.
fn kept(body: &Brep, asked: Tree, cause: TreeCause, what: &str) {
    let parts = [Part {
        bodies: vec![Body::new(NAME, body)],
        ..Part::default()
    }];
    let plain = WriteOptions::default();
    let without = run(|cx| write(&parts, 0, &plain, cx)).unwrap();
    let said = [vec![(0, left(0, cause))], without.omitted.clone()].concat();
    let opts = plain.with_tree(0, 0, asked);
    let preview = run(|cx| plan(&parts, 0, &opts, cx)).unwrap();
    assert_eq!(preview.omitted, said, "{what}");
    let out = run(|cx| write(&parts, 0, &opts, cx)).unwrap();
    assert_eq!(out.omitted, said, "{what}");
    let ordinary = without.into_parts().0.text;
    assert!(ordinary.contains("MANIFOLD_SOLID_BREP"), "{what}");
    assert_eq!(out.into_parts().0.text, ordinary, "{what}");
}

/// What a tree has no record for, and a copy that may not stand in the representation, by the
/// entity of the source.
#[test]
fn what_is_not_written_is_named() {
    let hole = rod(200, PLAIN, [15.0, 10.0, -1.0], 12.0, 3.0).replace("#200=", "#43=");
    let faces = faceted("MANIFOLD_SOLID_BREP", 300, PLAIN, [0.0; 3], [30., 20., 10.]);
    let by_faces = tree("DIFFERENCE", &(faces.replace("#300=", "#42=") + &hole));
    let disc = "#42=BLOCK('',#30,30.,20.,10.);\n#43=SWEPT_DISK_SOLID('',#44,3.,$,0.,20.);
#44=LINE('',#45,#46);\n#45=CARTESIAN_POINT('',(15.,10.,-5.));\n#46=VECTOR('',#33,1.);\n";
    let twice = format!(
        "#40=SOLID_REPLICA('{NAME}',#41,#900);\n#41=SOLID_REPLICA('',#42,#900);
#42=BLOCK('',#30,10.,20.,30.);\n{}",
        operator(PLAIN, [1.0, 2.0, 3.0], false, 1.0)
    );
    for (what, records, cause) in [
        ("by faces", by_faces, TreeCause::Operand(42)),
        ("a disc", tree("DIFFERENCE", disc), TreeCause::Operand(43)),
        ("a copy of one", twice, TreeCause::CopyOfCopy(41)),
    ] {
        let (body, asked) = of(Unit::Mm, PLAIN, &records);
        kept(&body, asked, cause, what);
    }
}

/// A body that was changed since, by an operation, a move of no size or in what is recorded of it,
/// keeps its faces.
#[test]
fn a_changed_body_keeps_its_faces() {
    let (body, asked) = of(Unit::Mm, PLAIN, &stacked(PLAIN));
    let ask = |o: WriteOptions| o.with_tree(0, 0, asked.clone());
    export::changed_bodies(&body, &ask, &left(0, TreeCause::Mismatch));

    let (body, asked) = of(Unit::Mm, PLAIN, &drilled(PLAIN, [5.0, 10.0]));
    let doc = Document::default();
    let mut edit = body.edit();
    edit.transform(&Affine::translation(Vec3::new(50., 0., 0.)), &doc)
        .unwrap();
    let moved = edit.finish(&doc).map_err(|u| u.cause).unwrap().0;
    kept(&moved, asked, TreeCause::Mismatch, "moved");
}

/// The construction of another body with the same entity numbers and the same volume, area and
/// centre in two of three axes; one that says something else than its file; one whose file is lost;
/// one whose file was added to and never looked up; and one that is no tree.
#[test]
fn the_tree_of_another_body_is_not_written_for_this_one() {
    let (body, asked) = of(Unit::Mm, PLAIN, &drilled(PLAIN, [5.0, 10.0]));
    let (_, other) = of(Unit::Mm, PLAIN, &drilled(PLAIN, [5.0, 9.0]));
    kept(&body, other, TreeCause::Mismatch, "another hole");
    let mut stale = asked.clone();
    stale.source.solid = Solid::Boolean {
        operator: SolidOperator::Difference,
        first: 43,
        second: 42,
    };
    kept(&body, stale, TreeCause::Unverified, "stale");
    let mut lost = asked.clone();
    lost.exchange = Exchange::default().into();
    kept(&body, lost, TreeCause::Unverified, "lost");
    let mut more = (*asked.exchange).clone();
    let text = part(Unit::Mm, "#30", &PLAIN.records()).replace('#', "#9000");
    more.sections.push(exchange(&text).sections[0].clone());
    let mut added = asked.clone();
    added.exchange = more.into();
    assert!(!added.exchange.sections.is_indexed());
    kept(&body, added.clone(), TreeCause::Unverified, "added to");
    assert!(!added.exchange.sections.is_indexed());

    let (block, primitive) = supplied(&part(
        Unit::Mm,
        "#40",
        &(PLAIN.records() + "#40=BLOCK('',#30,10.,20.,30.);"),
    ));
    kept(&block, primitive, TreeCause::NotTree, "a primitive");
}

/// A tree past the limits of the read is not gone through further than they let it, and is not
/// written: one too deep, of too many nodes, and one that is made of itself.
#[test]
fn a_tree_past_the_limits_is_not_written() {
    let (body, asked) = of(Unit::Mm, PLAIN, &drilled(PLAIN, [5.0, 10.0]));
    let mixed = ["UNION", "DIFFERENCE"].repeat(MAX_TREE_DEPTH);
    let wide = vec!["UNION"; MAX_TREE_NODES + 1];
    for (what, operators) in [("deep", mixed), ("wide", wide), ("round", vec!["UNION"])] {
        let more = operations::chain(operators.iter().copied(), true);
        let last = 999 + operators.len();
        let mut text = rooted(&format!("BOOLEAN_RESULT('',.UNION.,#{last},#53)"), &more);
        if what == "round" {
            text = text.replace(
                "#1000=BOOLEAN_RESULT('',.UNION.,#52",
                "#1000=BOOLEAN_RESULT('',.UNION.,#41",
            );
        }
        let ex = exchange(&text);
        assert!(ex.get(41).is_some());
        let mut past = asked.clone();
        past.source.solid = Solid::Boolean {
            operator: SolidOperator::Union,
            first: last as u64,
            second: 53,
        };
        past.exchange = Arc::new(ex);
        kept(&body, past, TreeCause::Unverified, what);
    }
}

/// Everything that stands on a face, an edge or a vertex keeps the body's faces.
#[test]
fn what_stands_on_the_boundary_of_a_tree_keeps_it() {
    let (body, asked) = of(Unit::Mm, PLAIN, &stacked(PLAIN));
    let ask = |o: WriteOptions| o.with_tree(0, 0, asked.clone());
    export::boundary_kept(&body, &ask, &left(0, TreeCause::BoundaryNeeded));
}

#[test]
fn the_looks_the_material_and_the_measures_of_a_tree_come_back() {
    let (body, asked) = of(Unit::Mm, PLAIN, &stacked(PLAIN));
    let ask = |o: WriteOptions| o.with_tree(0, 0, asked.clone());
    export::looks_and_measures(&body, &ask, "CSG_SOLID");
}

/// One part with a hole, placed twice: one tree, in the file of the whole and in the part's own.
#[test]
fn two_occurrences_share_one_tree_in_the_part_and_in_its_own_file() {
    let (body, asked) = of(Unit::Mm, PLAIN, &drilled(PLAIN, [5.0, 10.0]));
    let turned = Frame::new(Point3::new(50., 0., 0.), Vec3::Z, Vec3::Y).unwrap();
    let parts = [
        Part {
            name: "assembly",
            children: vec![Child::new(1, Frame::WORLD), Child::new(1, turned)],
            ..Part::default()
        },
        Part {
            name: "plate",
            bodies: vec![Body::new(NAME, &body)],
            ..Part::default()
        },
    ];
    let opts = WriteOptions::default().with_tree(1, 0, asked.clone());
    let out = run(|cx| write(&parts, 0, &opts, cx)).unwrap();
    assert_eq!(out.omitted, []);
    let text = out.into_parts().0.text;
    assert_eq!(text.matches("BOOLEAN_RESULT(").count(), 1);
    let got = read(&text);
    let [built] = &got.built[..] else {
        panic!("one body for both placements")
    };
    assert!(built.body.same_content(&body));
    let centre = measure(&built.body).centroid().unwrap();
    let mut placed: Vec<_> = got
        .read
        .products
        .placements_of(built.entity)
        .map(|p| p.world.placed().unwrap().apply(centre))
        .collect();
    placed.sort_by(|a, b| a.x.total_cmp(&b.x));
    assert_eq!(placed.len(), 2);
    assert!(placed[0].distance(Point3::new(5., 10., 15.)) < 1e-9);
    assert!(placed[1].distance(Point3::new(40., 5., 15.)) < 1e-9);

    // The part has index zero in its own file. A request for no body is said in the file it is of.
    let opts = opts.with_tree(1, 1, asked.clone()).with_tree(7, 0, asked);
    let names = FileNames::of_parts("assembly.stp", &parts);
    let planned = run(|cx| plan_files(&parts, 0, &names, &opts, cx)).unwrap();
    let files = run(|cx| write_files(&parts, 0, &names, &opts, cx)).unwrap();
    let whole = [(7, left(0, TreeCause::NotABody))];
    let own = [(0, left(1, TreeCause::NotABody))];
    assert_eq!(planned.structure.omitted, whole);
    assert_eq!(files.structure.omitted, whole);
    assert_eq!(planned.parts[0].plan.omitted, own);
    let file = files.parts.into_iter().next().unwrap().written;
    assert_eq!(file.omitted, own);
    let got = read(&file.into_parts().0.text);
    assert_eq!(got.built.len(), 1);
    assert!(got.built[0].body.same_content(&body));
}

/// Two bodies of one tree stay two beside one that is not asked for. The last request for a body
/// stands, and where the maps of the options name one twice the tree is the one that is said.
#[test]
fn equal_trees_stay_two_bodies_and_one_request_stands() {
    let (body, asked) = of(Unit::Mm, PLAIN, &stacked(PLAIN));
    let bodies = ["one", "two", "three"].map(|name| Body::new(name, &body));
    let opts = WriteOptions::default()
        .with_tree(0, 0, asked.clone())
        .with_tree(0, 1, asked.clone());
    let to = |o: &WriteOptions| run(|cx| write_bodies("part", &bodies, o, cx)).unwrap();
    let out = to(&opts);
    assert_eq!(out.omitted, []);
    let text = out.into_parts().0.text;
    let (ex, got) = (exchange(&text), read(&text));
    let mut kinds: Vec<_> = got
        .built
        .iter()
        .map(|b| (&*b.name, ex.get(b.entity).unwrap().name()))
        .collect();
    kinds.sort_unstable();
    let want = [
        ("one", "CSG_SOLID"),
        ("three", "MANIFOLD_SOLID_BREP"),
        ("two", "CSG_SOLID"),
    ];
    assert_eq!(kinds, want);

    let block = Solid::Sphere {
        radius: 1.0,
        centre: [0.0; 3],
    };
    let sweep = Sweep {
        source: asked.source,
        exchange: asked.exchange.clone(),
        context: asked.context,
    };
    let plain = WriteOptions::default;
    let last = plain().with_primitive(0, 0, block);
    let last = last.with_tree(0, 0, asked.clone());
    assert!(last.primitives.is_empty() && last.trees.len() == 1);
    let last = last.with_sweep(0, 0, sweep.clone());
    assert!(last.trees.is_empty() && last.sweeps.len() == 1);
    let last = last.with_tree(0, 0, asked.clone());
    assert!(last.sweeps.is_empty() && last.trees.len() == 1);
    assert!(last.with_primitive(0, 0, block).trees.is_empty());

    let ordinary = to(&plain()).into_parts().0.text;
    let mut both = plain().with_primitive(0, 0, block);
    both.trees.insert((0, 0), asked.clone());
    let mut other = plain().with_sweep(0, 0, sweep);
    other.trees.insert((0, 0), asked);
    for opts in [both, other] {
        let out = to(&opts);
        let [(0, first), (0, second)] = &out.omitted[..] else {
            panic!("{:?}", out.omitted)
        };
        assert_eq!(*first, left(0, TreeCause::AnotherRequested));
        assert!(!matches!(second, Omitted::Tree { .. }), "{second:?}");
        assert_eq!(out.into_parts().0.text, ordinary);
    }
}

/// A trial on too little ends where that is spent, on whichever of its steps: the ordinary file, to
/// the byte, and why. No less than what was enough once is enough.
#[test]
fn a_spent_trial_of_a_tree_keeps_the_ordinary_file() {
    let (body, asked) = of(Unit::Mm, PLAIN, &stacked(PLAIN));
    let doc = Document::default();
    let out = |limit: u64, opts: &WriteOptions| {
        let (stop, mut scratch) = (Stop::new(), Scratch::default());
        let settings = Settings::new().with_budget(limit);
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        write_bodies("part", &[Body::new(NAME, &body)], opts, &mut cx).unwrap()
    };
    let plain = WriteOptions::default().without_validation();
    let opts = plain.clone().with_tree(0, 0, asked);
    let enough = |limit: u64| {
        let got = out(limit, &opts);
        if got.omitted.is_empty() {
            return true;
        }
        assert_eq!(got.omitted, [(0, left(0, TreeCause::Unverified))]);
        let ordinary = out(limit, &plain).into_parts().0.text;
        assert_eq!(got.into_parts().0.text, ordinary, "{limit}");
        false
    };
    // The least that is enough, between a power of two and the next.
    let mut high = 1;
    while !enough(high) {
        high *= 2;
        assert!(high < 1 << 30);
    }
    let mut low = high / 2;
    while high - low > 1 {
        let middle = low + (high - low) / 2;
        if enough(middle) {
            high = middle;
        } else {
            low = middle;
        }
    }
    for limit in [0, 1, low / 4, low / 2, low - 1, low] {
        assert!(!enough(limit), "{limit} of {high}");
    }
    assert!(enough(high) && enough(2 * high));
}

#[test]
fn a_stop_ends_the_trial_of_a_tree() {
    let (body, asked) = of(Unit::Mm, PLAIN, &stacked(PLAIN));
    let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
    stop.set();
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    for body_at in [0, 1] {
        // The second is there not: the requests are gone through first.
        let opts =
            WriteOptions::default()
                .without_validation()
                .with_tree(0, body_at, asked.clone());
        let got = write_bodies("part", &[Body::new(NAME, &body)], &opts, &mut cx);
        assert!(matches!(got, Err(WriteError::Cancelled)), "{got:?}");
    }
}

/// Asked for as a tree, the one body of `got`, the import of `ex`, is written as one and read the
/// same to the bit; or its faces go out as without the request, and why is said.
pub(super) fn never_another_body(ex: &Exchange, got: &Import, what: &str) {
    let b = &got.built[0];
    let asked = Tree {
        source: *b.source_solid.as_deref().unwrap(),
        exchange: ex.clone().into(),
        context: got.read.bodies[0].context,
    };
    let bodies = [Body::new(NAME, &b.body)];
    let to = |o: &WriteOptions| run(|cx| write_bodies("part", &bodies, o, cx)).unwrap();
    let out = to(&WriteOptions::default().with_tree(0, 0, asked));
    let left = out.omitted.clone();
    let text = out.into_parts().0.text;
    if left.is_empty() {
        let back = read(&text);
        let [is] = &back.built[..] else {
            panic!("{what}: {} bodies", back.built.len());
        };
        assert!(is.body.same_content(&b.body), "{what}");
        assert!(is.notes.is_empty() && is.raised.is_empty(), "{what}");
    } else {
        let [(0, Omitted::Tree { body: 0, cause })] = left[..] else {
            panic!("{what}: {left:?}");
        };
        // A profile written as a face can be rounded anew; all else is written as it was.
        let sweep = ex
            .instances()
            .any(|(_, e)| e.name().contains("_AREA_SOLID"));
        let known = match cause {
            TreeCause::Operand(_) | TreeCause::CopyOfCopy(_) => true,
            TreeCause::Mismatch | TreeCause::Unverified => sweep,
            _ => false,
        };
        assert!(known, "{what}: {cause:?}");
        let ordinary = to(&WriteOptions::default()).into_parts().0.text;
        assert_eq!(text, ordinary, "{what}");
    }
}

/// A tree's operands are in the file's unit, as is the box of a half space: a block with a hole of
/// radius 3, and one from 4 to 7 with all of a box of 10 by 20 by 30 up to 4.
#[test]
fn a_tree_follows_the_unit_of_the_file() {
    for place in [PLAIN, TURNED] {
        let (body, tree) = of(Unit::Mm, place, &drilled(place, [5.0, 10.0]));
        let volume = 6000.0 - 270.0 * PI;
        export::in_each_unit(&body, volume, "drilled", |o| {
            o.with_tree(0, 0, tree.clone())
        });
    }
    let more = format!(
        "#42=BLOCK('',#45,3.,20.,30.);\n#43=BOXED_HALF_SPACE('',#60,.T.,#44);
#44=BOX_DOMAIN(#32,10.,20.,30.);\n{}
#60=PLANE('',#61);\n#61=AXIS2_PLACEMENT_3D('',#62,#63,#64);
#62=CARTESIAN_POINT('',(4.,0.,0.));\n#63=DIRECTION('',(1.,0.,0.));\n#64=DIRECTION('',(0.,0.,1.));",
        moved(45, PLAIN, [4.0, 0.0, 0.0]),
    );
    let (body, asked) = of(Unit::Mm, PLAIN, &tree("UNION", &more));
    export::in_each_unit(&body, 4200.0, "a box", |o| o.with_tree(0, 0, asked.clone()));
}
