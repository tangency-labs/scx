// Written for solidcorex. Apache-2.0.
//! The solids of trees with operations (`BOOLEAN_RESULT`), each against its formulas; what an
//! operation is done on; and the trees that give no body, by the node that has the fault.

use std::f64::consts::PI;
use std::fmt::Write;

use scx_boolean::BooleanError;
use scx_brep::op::Removal;
use scx_num::budget::Exhausted;
use scx_num::error::ErrorKind;
use scx_p21::P21Error;
use scx_p21::error::Limit;
use scx_step::{BuildError, MAX_TREE_DEPTH, MAX_TREE_NODES, Note, TreeFault};

use super::faults::{beside, fault};
use super::*;

/// The solid #40, a tree whose root #41 is `operator` of #42 and #43, with `records` of these.
pub(super) fn tree(operator: &str, records: &str) -> String {
    format!(
        "#40=CSG_SOLID('{NAME}',#41);\n#41=BOOLEAN_RESULT('',.{operator}.,#42,#43);\n{records}\n"
    )
}

/// A tree as [`tree`] gives it, held against its measures in each of the ways of [`holds_in`].
pub(super) fn holds(
    (operator, records): (&str, impl Fn(Place) -> String + 'static),
    faces: usize,
    volume: f64,
    area: f64,
    centroid: [f64; 3],
) {
    let operator = operator.to_owned();
    let of = move |place| tree(&operator, &records(place));
    let row = Row {
        what: of(PLAIN),
        records: Box::new(of),
        faces,
        volume,
        area,
        centroid,
    };
    holds_in("CSG_SHAPE_REPRESENTATION", &row);
}

/// The placements #`id` and those after it that a primitive's `(at, z, x)` in the frame `place`
/// are: a placement #`id` of two axes, one #`id + 1` of the first alone.
pub(super) fn placement(id: u64, place: Place, at: [f64; 3], z: [f64; 3], x: [f64; 3]) -> String {
    let (at, z, x) = (place.point(at), place.direction(z), place.direction(x));
    format!(
        "#{id}=AXIS2_PLACEMENT_3D('',#{p},#{q},#{r});
#{}=AXIS1_PLACEMENT('',#{p},#{q});
#{p}=CARTESIAN_POINT('',{});
#{q}=DIRECTION('',{});
#{r}=DIRECTION('',{});",
        id + 1,
        list(at),
        list(z),
        list(x),
        p = id + 2,
        q = id + 3,
        r = id + 4,
    )
}

/// The placement #`id` at `at` of the frame `place`, along its axes.
pub(super) fn moved(id: u64, place: Place, at: [f64; 3]) -> String {
    placement(id, place, at, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0])
}

/// A cylinder inside a block, which is then hollow.
#[test]
fn a_block_less_a_cylinder_inside() {
    let records = |place| {
        format!(
            "#42=BLOCK('',#30,12.,20.,25.);\n#43=RIGHT_CIRCULAR_CYLINDER('',#46,20.,5.);\n{}",
            moved(45, place, [6.0, 10.0, 2.5])
        )
    };
    let (volume, area) = (6000.0 - 500.0 * PI, 2080.0 + 250.0 * PI);
    holds(("DIFFERENCE", records), 9, volume, area, [6.0, 10.0, 12.5]);
}

/// A cylinder as wide as the block it is in, which it touches along a line on either side: the wall
/// is thinner than the resolution there, and is left out so far.
#[test]
fn a_block_less_a_cylinder_that_touches_its_sides() {
    for (unit, place) in [(Unit::Mm, PLAIN), (Unit::Inch, TURNED)] {
        let records = format!(
            "#42=BLOCK('',#30,10.,20.,30.);\n#43=RIGHT_CIRCULAR_CYLINDER('',#46,20.,5.);\n{}",
            moved(45, place, [5.0, 10.0, 5.0])
        );
        let records = place.records() + &tree("DIFFERENCE", &records);
        let got = read(&part(unit, "#40", &records));
        let [b] = &got.built[..] else {
            panic!("{:?}", got.unbuilt);
        };
        let full = run(|cx| check(&b.body, cx, Scope::Full)).unwrap();
        assert!(
            b.findings.list.is_empty() && full.list.is_empty(),
            "{full:?}"
        );
        // The body says what was left out: a wall along each line, opened.
        let removed = b.body.removed();
        assert!(
            !removed.is_empty() && removed.iter().all(|r| r.how == Removal::Opened),
            "{removed:?}"
        );
        let mm = unit.mm();
        let volume = (6000.0 - 500.0 * PI) * mm * mm * mm;
        near(measure(&b.body).volume, volume, 100.0 * volume, "volume");
    }
}

/// A hole through a plate, of a cylinder that ends on its faces and of one that goes past them.
#[test]
fn a_plate_with_a_hole() {
    for (from, height) in [(0.0, 10.0), (-5.0, 20.0)] {
        let records = move |place| {
            format!(
                "#42=BLOCK('',#30,30.,20.,10.);\n#43=RIGHT_CIRCULAR_CYLINDER('',#46,{height:?},3.);\n{}",
                moved(45, place, [15.0, 10.0, from])
            )
        };
        let (volume, area) = (6000.0 - 90.0 * PI, 2200.0 + 42.0 * PI);
        holds(("DIFFERENCE", records), 7, volume, area, [15.0, 10.0, 5.0]);
    }
}

/// A block whose lower corner is `at` in the frame `place`, `size` along its axes: the solid #`id`,
/// on the placement that is the next.
pub(super) fn block(id: u64, place: Place, at: [f64; 3], size: [f64; 3]) -> String {
    let [x, y, z] = size;
    let solid = format!("#{id}=BLOCK('',#{},{x:?},{y:?},{z:?});", id + 1);
    format!("{solid}\n{}", moved(id + 1, place, at))
}

/// Two blocks as the operands #42 and #43 of [`tree`].
fn blocks(a: [[f64; 3]; 2], b: [[f64; 3]; 2]) -> impl Fn(Place) -> String + 'static {
    move |place| {
        let second = block(300, place, b[0], b[1]).replace("#300=", "#43=");
        let first = block(200, place, a[0], a[1]).replace("#200=", "#42=");
        format!("{first}\n{second}")
    }
}

/// The three operations of two cubes that overlap in a corner.
#[test]
fn two_blocks_that_overlap() {
    let cube = [10.0; 3];
    let two = || blocks([[0.0; 3], cube], [[5.0; 3], cube]);
    holds(("UNION", two()), 12, 1875.0, 1050.0, [7.5; 3]);
    holds(("INTERSECTION", two()), 6, 125.0, 150.0, [7.5; 3]);
    let centre = (1000.0 * 5.0 - 125.0 * 7.5) / 875.0;
    holds(("DIFFERENCE", two()), 9, 875.0, 600.0, [centre; 3]);
}

/// Two blocks that share a face are one, with no wall and no edge left where they met.
#[test]
fn two_blocks_that_share_a_face() {
    let two = blocks(
        [[0.0; 3], [10.0, 20.0, 30.0]],
        [[10.0, 0.0, 0.0], [5.0, 20.0, 30.0]],
    );
    holds(("UNION", two), 6, 9000.0, 2700.0, [7.5, 10.0, 15.0]);
}

/// What an operation leaves in several pieces is one body of all of them, whether they were apart
/// or are cut apart.
#[test]
fn several_pieces_are_one_body() {
    let cube = [10.0; 3];
    let apart = || blocks([[0.0; 3], cube], [[20.0, 0.0, 0.0], cube]);
    let long = [30.0, 10.0, 10.0];
    let cut = || blocks([[0.0; 3], long], [[10.0, -1.0, -1.0], [10.0, 12.0, 12.0]]);
    let middle = [15.0, 5.0, 5.0];
    holds(("UNION", apart()), 12, 2000.0, 1200.0, middle);
    holds(("DIFFERENCE", cut()), 12, 2000.0, 1200.0, middle);
    for records in [
        tree("UNION", &apart()(PLAIN)),
        tree("DIFFERENCE", &cut()(PLAIN)),
    ] {
        let text = part(Unit::Mm, "#40", &format!("{}{records}", PLAIN.records()));
        let got = read(&text);
        assert_eq!(got.built.len(), 1);
        assert_eq!(got.built[0].body.lumps().count(), 2);
    }
}

/// A ball in the corner of a block: an eighth of it.
#[test]
fn a_ball_in_a_corner() {
    let records = |place| {
        let ball = "#42=SPHERE('',5.,#32);\n";
        ball.to_owned() + &block(200, place, [0.0; 3], [10.0; 3]).replace("#200=", "#43=")
    };
    let (volume, area) = (500.0 / 24.0 * PI, (18.75 + 12.5) * PI);
    holds(("INTERSECTION", records), 4, volume, area, [1.875; 3]);
}

/// Operands that are trees themselves, by an operation and by a `CSG_SOLID`, and a swept area.
#[test]
fn trees_and_sweeps_in_a_tree() {
    let records = |place: Place| {
        let hole = |id: u64, x: f64| {
            format!(
                "#{id}=RIGHT_CIRCULAR_CYLINDER('',#{},12.,3.);\n{}\n",
                id + 2,
                moved(id + 1, place, [x, 10.0, -1.0])
            )
        };
        let mut plate = String::from(
            "#42=BOOLEAN_RESULT('',.DIFFERENCE.,#44,#200);
#43=CSG_SOLID('a hole',#210);
#44=EXTRUDED_AREA_SOLID('',#45,#33,10.);
#45=CURVE_BOUNDED_SURFACE('',#46,(#47),.F.);
#46=PLANE('',#30);
#47=OUTER_BOUNDARY_CURVE('',(#48),.F.);
#48=COMPOSITE_CURVE_SEGMENT(.CONTINUOUS.,.T.,#49);
#49=POLYLINE('',(#101,#102,#103,#104,#101));\n",
        );
        for (id, x, y) in [
            (101, 0., 0.),
            (102, 30., 0.),
            (103, 30., 20.),
            (104, 0., 20.),
        ] {
            let p = list(place.point([x, y, 0.0]));
            writeln!(plate, "#{id}=CARTESIAN_POINT('',{p});").unwrap();
        }
        plate + &hole(200, 7.0) + &hole(210, 23.0)
    };
    let (volume, area) = (6000.0 - 180.0 * PI, 2200.0 + 84.0 * PI);
    holds(("DIFFERENCE", records), 8, volume, area, [15.0, 10.0, 5.0]);
}

/// Operations of one kind, each on the one before: a plate less a hole, less another and less a
/// third, two cubes and a third that joins them, and three that overlap in one place.
#[test]
fn operations_of_one_kind() {
    let hole = |id: u64, place, x| {
        let solid = format!("#{id}=RIGHT_CIRCULAR_CYLINDER('',#{},12.,2.);", id + 2);
        format!("{solid}\n{}\n", moved(id + 1, place, [x, 10.0, -1.0]))
    };
    let plate = move |place| {
        "#42=BOOLEAN_RESULT('',.DIFFERENCE.,#44,#200);
#44=BOOLEAN_RESULT('',.DIFFERENCE.,#45,#210);
#45=BLOCK('',#30,30.,20.,10.);\n"
            .to_owned()
            + &hole(200, place, 5.0)
            + &hole(210, place, 15.0)
            + &hole(220, place, 25.0).replace("#220=", "#43=")
    };
    let (volume, area) = (6000.0 - 120.0 * PI, 2200.0 + 96.0 * PI);
    holds(("DIFFERENCE", plate), 9, volume, area, [15.0, 10.0, 5.0]);
    let three = |operator: &'static str, at: [f64; 3]| {
        move |place| {
            let cube = |id, x| block(id, place, [x, 0.0, 0.0], [10.0; 3]);
            let [a, b, c] = at;
            format!(
                "#42=BOOLEAN_RESULT('',.{operator}.,#200,#210);\n{}\n{}\n{}",
                cube(200, a),
                cube(210, b),
                cube(220, c).replace("#220=", "#43=")
            )
        }
    };
    let row = three("UNION", [0.0, 14.0, 7.0]);
    holds(("UNION", row), 6, 2400.0, 1160.0, [12.0, 5.0, 5.0]);
    let common = three("INTERSECTION", [0.0, 3.0, 6.0]);
    holds(("INTERSECTION", common), 6, 400.0, 360.0, [8.0, 5.0, 5.0]);
}

/// Operands that are given by their faces, of either kind.
#[test]
fn solids_by_faces_in_a_tree() {
    for kind in ["MANIFOLD_SOLID_BREP", "FACETED_BREP"] {
        let records = move |place| {
            format!(
                "{}#43=RIGHT_CIRCULAR_CYLINDER('',#46,20.,3.);\n{}",
                faceted(kind, 200, place, [0.0; 3], [30.0, 20.0, 10.0]).replace("#200=", "#42="),
                moved(45, place, [15.0, 10.0, -5.0])
            )
        };
        let (volume, area) = (6000.0 - 90.0 * PI, 2200.0 + 42.0 * PI);
        holds(("DIFFERENCE", records), 7, volume, area, [15.0, 10.0, 5.0]);
    }
}

/// The one body that is not built of `text`, its fault, and the good one built all the same.
pub(super) fn unbuilt(text: &str) -> BuildError {
    let got = read(text);
    let built: Vec<_> = got.built.iter().map(|b| b.entity).collect();
    assert_eq!(built, [100], "{:?}", got.unbuilt);
    near(measure(&got.built[0].body).volume, 6.0, 6.0, "volume");
    assert!(got.read.skipped.is_empty(), "{:?}", got.read.skipped);
    assert_eq!(unused(&got.read.report), []);
    let [unbuilt] = &got.unbuilt[..] else {
        panic!("{:?}", got.unbuilt);
    };
    assert_eq!(unbuilt.entity, 40);
    unbuilt.why.clone()
}

/// Beside a good block, the solid #40 of the tree whose root #41 is `root`, with `more` records and
/// those of the blocks #51, #52 and #53 it has: 10 wide, in a row along x from 0, 20 and 40.
pub(super) fn rooted(root: &str, more: &str) -> String {
    let mut text = format!("CSG_SOLID('',#41);\n#41={root};\n{more}");
    for (id, x) in [(51, 0.0), (52, 20.0), (53, 40.0)] {
        let used = |end| text.contains(&format!("#{id}{end}"));
        if used(',') || used(')') {
            let row = block(id * 10, PLAIN, [x, 0.0, 0.0], [10.0; 3]);
            text += &row.replace(&format!("#{id}0="), &format!("#{id}="));
            text += "\n";
        }
    }
    beside(&(text + "#99=DIRECTION('',(1.,0.,0.))"))
}

/// A tree that leaves nothing is no body: the fault is named, at the operation that is the root.
#[test]
fn nothing_is_left() {
    for (root, more) in [
        // A solid less itself: the same entity, and another as large in the same place.
        ("BOOLEAN_RESULT('',.DIFFERENCE.,#51,#51)", ""),
        (
            "BOOLEAN_RESULT('',.DIFFERENCE.,#51,#42)",
            "#42=BLOCK('',#511,10.,10.,10.);\n",
        ),
        // One less a larger, and two that do not meet.
        (
            "BOOLEAN_RESULT('',.DIFFERENCE.,#51,#42)",
            "#42=SPHERE('',50.,#513);\n",
        ),
        ("BOOLEAN_RESULT('',.INTERSECTION.,#51,#52)", ""),
        // Two that share a face alone.
        (
            "BOOLEAN_RESULT('',.INTERSECTION.,#51,#42)",
            "#42=BLOCK('',#43,10.,10.,10.);\n#43=AXIS2_PLACEMENT_3D('',#44,$,$);
#44=CARTESIAN_POINT('',(10.,0.,0.));\n",
        ),
        // What is less nothing, and what is of nothing.
        (
            "BOOLEAN_RESULT('',.DIFFERENCE.,#42,#51)",
            "#42=BOOLEAN_RESULT('',.INTERSECTION.,#52,#53);\n",
        ),
        (
            "BOOLEAN_RESULT('',.INTERSECTION.,#51,#42)",
            "#42=BOOLEAN_RESULT('',.INTERSECTION.,#52,#53);\n",
        ),
        (
            "BOOLEAN_RESULT('',.UNION.,#42,#42)",
            "#42=BOOLEAN_RESULT('',.INTERSECTION.,#52,#53);\n",
        ),
    ] {
        let why = unbuilt(&rooted(root, more));
        let empty = TreeFault::Empty;
        assert_eq!(
            why,
            BuildError::Tree {
                entity: 41,
                cause: empty
            },
            "{root} {more}"
        );
        assert_eq!(why.name(), "step_tree_empty");
    }
}

/// An operation that leaves nothing is not the end of the tree it stands in.
#[test]
fn nothing_in_a_tree() {
    let nothing = "#42=BOOLEAN_RESULT('',.INTERSECTION.,#52,#53);\n";
    for root in [
        "BOOLEAN_RESULT('',.UNION.,#51,#42)",
        "BOOLEAN_RESULT('',.UNION.,#42,#51)",
        "BOOLEAN_RESULT('',.DIFFERENCE.,#51,#42)",
    ] {
        let got = read(&rooted(root, nothing));
        assert!(got.unbuilt.is_empty(), "{root}: {:?}", got.unbuilt);
        let b = got.built.iter().find(|b| b.entity == 40).unwrap();
        assert!(b.findings.list.is_empty(), "{root}: {:?}", b.findings);
        assert_eq!(b.body.faces().count(), 6, "{root}");
        near(measure(&b.body).volume, 1000.0, 1000.0, root);
    }
}

/// A tree with a node that does not read is skipped with it.
#[test]
fn a_node_that_does_not_read() {
    for (root, more, node, name) in [
        ("BOOLEAN_RESULT('',.UNION.,#51)", "", 41, "bad_param"),
        ("BOOLEAN_RESULT('',.UNION.,#51,$)", "", 41, "bad_param"),
        ("BOOLEAN_RESULT('',.XOR.,#51,#52)", "", 41, "bad_param"),
        ("BOOLEAN_RESULT('',$,#51,#52)", "", 41, "bad_param"),
        ("BOOLEAN_RESULT('',.UNION.,#51,#999)", "", 999, "missing"),
        (
            "BOOLEAN_RESULT('',.UNION.,#51,#511)",
            "",
            511,
            "unsupported_entity",
        ),
        (
            "BOOLEAN_RESULT('',.UNION.,#51,#42)",
            "#42=ELLIPSOID('',#511,1.,2.,3.);\n",
            42,
            "unsupported_entity",
        ),
        (
            "BOOLEAN_RESULT('',.UNION.,#42,#51)",
            "#42=BLOCK('',#511,1.,0.,3.);\n",
            42,
            "solid_size",
        ),
        (
            "BOOLEAN_RESULT('',.UNION.,#42,#51)",
            "#42=SHELL_BASED_SURFACE_MODEL('',(#43));\n#43=OPEN_SHELL('',());\n",
            42,
            "wrong_type",
        ),
        (
            "BOOLEAN_RESULT('',.UNION.,#42,#51)",
            "#42=MANIFOLD_SOLID_BREP('',#999);\n",
            999,
            "missing",
        ),
        // A node made of itself: at once, by one operand further on, and by a solid.
        ("BOOLEAN_RESULT('',.UNION.,#51,#41)", "", 41, "cycle"),
        (
            "BOOLEAN_RESULT('',.UNION.,#51,#42)",
            "#42=BOOLEAN_RESULT('',.UNION.,#41,#52);\n",
            41,
            "cycle",
        ),
        ("BOOLEAN_RESULT('',.UNION.,#51,#40)", "", 40, "cycle"),
    ] {
        let mut why = &fault(&rooted(root, more));
        while let P21Error::Within { source, .. } = why {
            why = source;
        }
        assert_eq!(
            (why.id(), why.name()),
            (Some(node), name),
            "{root} {more}: {why:?}"
        );
    }
}

/// A tree with a node that is not built has no body, and the fault is that of the node.
#[test]
fn a_node_that_is_not_built() {
    // The box without its last face.
    let open = faceted("MANIFOLD_SOLID_BREP", 300, PLAIN, [0.0; 3], [5.0; 3]);
    let open = open.replace(",#340));", "));");
    let (open, _) = open.split_once("#340=").unwrap();
    // No size the document can hold; a shell that is not closed.
    let small = "#42=BLOCK('',#511,10.,1.E-7,10.);\n";
    for (more, entity, name) in [(small, 42, "size"), (open, 300, "")] {
        let root = format!("BOOLEAN_RESULT('',.UNION.,#51,#{entity})");
        let why = unbuilt(&rooted(&root, more));
        let (at, what) = match &why {
            BuildError::Solid { entity, .. } => (*entity, why.name()),
            BuildError::Tree { entity, cause } => {
                assert!(
                    matches!(cause, TreeFault::Operand(_) | TreeFault::Unsound(_)),
                    "{why}"
                );
                (*entity, "")
            }
            why => panic!("{why:?}"),
        };
        assert_eq!((at, what), (entity, name), "{why}");
    }
}

/// Several operations of one kind are done as one. Where that is refused, the last of them is named
/// with how many there are, once, and an operation that is done by itself is named itself: here the
/// second of three leaves less of a cube than a body can be.
#[test]
fn the_operation_that_is_refused() {
    let hole = "=RIGHT_CIRCULAR_CYLINDER('',#48,12.,1.);\n";
    let more = format!(
        "#42=BOOLEAN_RESULT('',.DIFFERENCE.,#43,#45);
#43=BOOLEAN_RESULT('',.DIFFERENCE.,#51,#44);
#44{hole}#46{hole}#48=AXIS1_PLACEMENT('',#49,#99);
#49=CARTESIAN_POINT('',(-1.,5.,5.));
{}\n",
        block(450, PLAIN, [1e-5, 0.0, 0.0], [10.0; 3]).replace("#450=", "#45=")
    );
    let why = unbuilt(&rooted("BOOLEAN_RESULT('',.DIFFERENCE.,#42,#46)", &more));
    let BuildError::Tree { entity: 41, cause } = &why else {
        panic!("{why:?}");
    };
    let TreeFault::Joined { operations: 3, .. } = cause else {
        panic!("{why:?}");
    };
    assert_eq!(why.name(), "thinner_than_resolution");
    assert!(why.to_string().contains("3 operations"), "{why}");
    let more = format!(
        "#47=BOOLEAN_RESULT('',.DIFFERENCE.,#51,#45);\n{}\n",
        block(450, PLAIN, [1e-5, 0.0, 0.0], [10.0; 3]).replace("#450=", "#45=")
    );
    let why = unbuilt(&rooted("BOOLEAN_RESULT('',.UNION.,#47,#52)", &more));
    let BuildError::Tree { entity: 47, cause } = &why else {
        panic!("{why:?}");
    };
    assert!(matches!(cause, TreeFault::Boolean(_)), "{why:?}");
    assert_eq!(why.name(), "thinner_than_resolution");
}

/// A ring in a tree whose hole its constructor would close is named itself, and so is one that an
/// area turned about an axis makes. What is noted of such an area names it, not the whole solid.
#[test]
fn a_ring_in_a_tree_that_closes() {
    let turned = |x: f64, radius: f64, angle: f64| {
        format!(
            "#42=REVOLVED_AREA_SOLID('',#70,#81,{angle:?});
#70=CURVE_BOUNDED_SURFACE('',#71,(#72),.F.);\n#71=PLANE('',#30);
#72=OUTER_BOUNDARY_CURVE('',(#73),.F.);
#73=COMPOSITE_CURVE_SEGMENT(.CONTINUOUS.,.T.,#74);\n#74=CIRCLE('',#75,{radius:?});
#75=AXIS2_PLACEMENT_3D('',#76,$,$);\n#76=CARTESIAN_POINT('',({x:?},7.,0.));
#80=DIRECTION('',(0.,1.,0.));\n#81=AXIS1_PLACEMENT('',#32,#80);\n"
        )
    };
    let root = "BOOLEAN_RESULT('',.UNION.,#53,#42)";
    let torus = "#42=TORUS('',#31,10.,9.9999999);\n".to_owned();
    for ring in [torus, turned(10.0, 9.9999999, 2.0 * PI)] {
        let why = unbuilt(&rooted(root, &ring));
        assert!(
            matches!(why, BuildError::RingCloses { entity: 42, .. }),
            "{why:?}"
        );
    }
    // Near enough a whole turn to be one, and noted.
    let written = 2.0 * PI - 9e-6;
    let got = read(&rooted(root, &turned(10.0, 2.0, written)));
    let b = got.built.iter().find(|b| b.entity == 40).unwrap();
    let [Note::TurnClosed { solid: 42, .. }] = b.notes[..] else {
        panic!("{:?}", b.notes);
    };
    let volume = 1000.0 + 80.0 * PI * PI;
    near(measure(&b.body).volume, volume, volume, "volume");
}

/// A build that is stopped or runs out of its budget says so and gives no body, whatever it had
/// made; what is left of the budget is what the operations before left.
#[test]
fn a_build_that_does_not_end() {
    let more = "#42=BOOLEAN_RESULT('',.UNION.,#43,#52);
#43=BOOLEAN_RESULT('',.DIFFERENCE.,#51,#44);
#44=SPHERE('',3.,#513);\n";
    let ex = exchange(&rooted("BOOLEAN_RESULT('',.DIFFERENCE.,#42,#44)", more));
    let read = scx_step::read(&ex, &ReadOptions::default()).unwrap();
    let body = read.bodies.iter().find(|b| b.entity == 40).unwrap();
    let doc = Document::default();
    let build = |budget: u64, stopped: bool| {
        let (settings, stop) = (Settings::new().with_budget(budget), Stop::new());
        if stopped {
            stop.set();
        }
        let mut scratch = Scratch::default();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        (scx_step::build(&ex, body, &mut cx), scratch.charged())
    };
    let (whole, all) = build(u64::MAX, false);
    whole.unwrap();
    assert_eq!(build(u64::MAX, true).0.unwrap_err(), BuildError::Cancelled);
    let (exact, charged) = build(all, false);
    assert_eq!(exact.unwrap().findings.undecided, []);
    assert!(charged <= all);
    // The check asks for a unit past many of these limits. It says what it leaves undecided for that,
    // the body is kept, and no more is reported than was allowed.
    for limit in all - 130..all {
        let (made, charged) = build(limit, false);
        assert_eq!(made.unwrap().findings.list, [], "{limit}");
        assert!(charged <= limit, "{charged} on {limit}");
    }
    // Two of them, 804 and 813 of 930, where the whole build once was refused for its check.
    for less in [126, 117] {
        let made = build(all - less, false).0.unwrap();
        assert!(made.findings.ran_short(), "{less} less than {all}");
    }
    let (mut nodes, mut open) = (Vec::new(), Vec::new());
    for part in 0..80 {
        let limit = all * part / 80;
        let (made, charged) = build(limit, false);
        let why = match made {
            Err(why) => why,
            // The tree is done, all of it, and the check of the body has what is left: where that is
            // too little, it says what it has not decided.
            Ok(b) => {
                assert!(charged <= limit, "{charged} on {limit}");
                let volume = 2000.0 - 4.5 * PI;
                near(measure(&b.body).volume, volume, volume, "volume");
                assert_eq!(b.findings.list, []);
                open.push(b.findings.undecided.len());
                continue;
            }
        };
        assert_eq!(why.kind(), ErrorKind::Exhausted, "{why}");
        if let BuildError::Tree { entity, cause } = why {
            // the whole limit, not what the operations before left of it
            let spent = BooleanError::Exhausted { limit };
            assert_eq!(cause, TreeFault::Boolean(Box::new(spent)));
            nodes.push(entity);
        }
    }
    // The further the budget reaches, the nearer to the root.
    nodes.dedup();
    assert_eq!(nodes, [43, 42, 41]);
    // And the more of the check is done. From one limit to the next a few more may stay undecided, as
    // each pair of faces has a share of what is left.
    let (less, more) = open.split_at(open.len() / 2);
    assert!(less.iter().min() >= more.iter().max(), "{open:?}");
    assert!(open[0] > 0, "{open:?}");
}

/// The build reads a tree again on its own budget: a long one ends there, before a body is made.
#[test]
fn a_build_that_ends_while_it_reads() {
    let long = 4_000;
    let root = format!("BOOLEAN_RESULT('',.UNION.,#{},#51)", 999 + long);
    let ex = exchange(&rooted(&root, &chain(vec!["UNION"; long], true)));
    let read = scx_step::read(&ex, &ReadOptions::default()).unwrap();
    let body = read.bodies.iter().find(|b| b.entity == 40).unwrap();
    let (doc, stop, limit) = (Document::default(), Stop::new(), 1_000);
    let settings = Settings::new().with_budget(limit);
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let why = scx_step::build(&ex, body, &mut cx).unwrap_err();
    assert_eq!(why, BuildError::Exhausted(Exhausted { limit }));
    // A unit for each node, and the one that is not there.
    assert_eq!(scratch.charged(), limit + 1);
}

/// The operations #1000 and on, one for each of `operators`, each done on the one before (the first
/// on the block #52), its first operand where `left`, and on the block #51.
pub(super) fn chain<'a>(operators: impl IntoIterator<Item = &'a str>, left: bool) -> String {
    let (mut text, mut before) = (String::new(), 52);
    for (id, operator) in (1000..).zip(operators) {
        let (a, b) = if left { (before, 51) } else { (51, before) };
        writeln!(text, "#{id}=BOOLEAN_RESULT('',.{operator}.,#{a},#{b});").unwrap();
        before = id;
    }
    text
}

/// A tree 100,000 deep is refused by name, on whichever side of its operations it goes down.
#[test]
fn a_tree_of_100_000() {
    for left in [true, false] {
        let more = chain(vec!["UNION"; 100_000], left);
        let why = fault(&rooted("BOOLEAN_RESULT('',.UNION.,#100999,#51)", &more));
        let limit = MAX_TREE_NODES;
        let many = Limit::TooManyInstances { id: 40, limit };
        assert_eq!(why, P21Error::Exhausted(many));
    }
}

/// So is one of too many operations each done on the one before. Those of one kind that are done
/// together are as one, and one less is read.
#[test]
fn a_tree_too_deep() {
    let limit = MAX_TREE_DEPTH;
    let mixed = ["UNION", "DIFFERENCE"].repeat(MAX_TREE_DEPTH / 2);
    // The root is one more.
    let last = 1000 + limit - 1;
    let root = format!("BOOLEAN_RESULT('',.UNION.,#{last},#53)");
    let why = fault(&rooted(&root, &chain(mixed.clone(), true)));
    let deep = P21Error::Exhausted(Limit::TooDeep { id: 41, limit });
    assert_eq!(why, deep.within(40));
    let root = format!("BOOLEAN_RESULT('',.UNION.,#53,#{last})");
    let right = fault(&rooted(&root, &chain(vec!["UNION"; limit], false)));
    assert_eq!(right, why);
    let read = |more: &str, last: usize| {
        let root = format!("BOOLEAN_RESULT('',.UNION.,#{last},#53)");
        let text = rooted(&root, more);
        scx_step::read(&exchange(&text), &ReadOptions::default()).unwrap()
    };
    for (more, last) in [
        (chain(mixed[1..].to_vec(), true), last - 1),
        (chain(vec!["UNION"; 3 * limit], true), 999 + 3 * limit),
    ] {
        assert!(read(&more, last).skipped.is_empty());
    }
}

/// So is one of too many nodes that is wide and not deep.
#[test]
fn a_tree_too_wide() {
    let mut more = String::new();
    let nodes = 2 * MAX_TREE_NODES;
    // Each operation is of the two after it, as in a heap; those with none are blocks.
    for at in 1..nodes {
        let id = 1000 + at;
        let (a, b) = (1000 + 2 * at, 1001 + 2 * at);
        if 2 * at + 1 < nodes {
            writeln!(more, "#{id}=BOOLEAN_RESULT('',.UNION.,#{a},#{b});").unwrap();
        } else {
            writeln!(more, "#{id}=BLOCK('',#511,1.,1.,1.);").unwrap();
        }
    }
    let why = fault(&rooted("BOOLEAN_RESULT('',.UNION.,#1001,#51)", &more));
    assert_eq!(
        why,
        P21Error::Exhausted(Limit::TooManyInstances {
            id: 40,
            limit: MAX_TREE_NODES
        })
    );
}

/// A node that many are made of is built once: this tree has 2^60 leaves by the paths to them.
#[test]
fn a_node_of_many_is_built_once() {
    let mut more = String::new();
    for id in 1000..1060 {
        let of = if id == 1000 { 51 } else { id - 1 };
        writeln!(more, "#{id}=BOOLEAN_RESULT('',.UNION.,#{of},#{of});").unwrap();
    }
    let got = read(&rooted("BOOLEAN_RESULT('',.UNION.,#1059,#52)", &more));
    let b = got.built.iter().find(|b| b.entity == 40).unwrap();
    near(measure(&b.body).volume, 2000.0, 2000.0, "volume");
}

/// Trees that share what they are made of are each a body, but not without end: past a million nodes
/// read again a further tree is refused.
#[test]
fn very_many_trees_of_the_same_nodes() {
    let (mut text, mut items) = (chain(vec!["UNION"; 4000], true), Vec::new());
    text += &block(52, PLAIN, [20.0, 0.0, 0.0], [10.0; 3]).replace("#53=", "#60=");
    text = text.replace("BLOCK('',#53,", "BLOCK('',#60,");
    text += "\n#51=BLOCK('',#30,10.,10.,10.);\n";
    for id in 10_000..10_300 {
        writeln!(text, "#{id}=CSG_SOLID('',#4999);").unwrap();
        items.push(format!("#{id}"));
    }
    let text = part(Unit::Mm, &items.join(","), &(PLAIN.records() + &text));
    let read = scx_step::read(&exchange(&text), &ReadOptions::default()).unwrap();
    // The first has 4002 nodes, the solid itself not counted, for the first time.
    assert_eq!(read.bodies.len(), 1 + 1_000_000 / 4002);
    assert_eq!(read.skipped.len(), 300 - read.bodies.len());
    for s in &read.skipped {
        let scx_step::SkipReason::Malformed(why) = &s.why else {
            panic!("{s:?}");
        };
        let (id, limit) = (s.entity, 1_000_000);
        let many = Limit::TooManyInstances { id, limit };
        assert_eq!(**why, P21Error::Exhausted(many));
    }
}

/// Solids of one tree that are made of one long list are each read with all of it, whatever lies
/// between: past a million entries read again the tree is refused, before it holds them all. The list
/// here has 1,000 entries, all one, and the first solid reads it for the first time.
#[test]
fn very_many_solids_of_one_list() {
    const LONG: usize = 1_000;
    const AREA: &str = "#72=PLANE('',#30);
#74=ORIENTED_EDGE('',*,*,#75,.T.);
#75=EDGE_CURVE('',#76,#76,#77,.T.);\n#76=VERTEX_POINT('',#32);\n#77=CIRCLE('',#30,1.);\n";
    let all = |id: u64| vec![format!("#{id}"); LONG].join(",");
    let round = format!("{AREA}#73=EDGE_LOOP('',({}));\n", all(74));
    let face = "#70=FACE_SURFACE('',(#71),#72,.T.);\n#71=FACE_OUTER_BOUND('',#73,.T.);\n";
    let along = format!(
        "#70=COMPOSITE_CURVE('',({}),.F.);
#71=COMPOSITE_CURVE_SEGMENT(.CONTINUOUS.,.T.,#72);\n#72=POLYLINE('',(#32,#73));
#73=CARTESIAN_POINT('',(0.,0.,9.));\n",
        all(71)
    );
    type Solid = fn(usize) -> String;
    let one: Solid = |id| format!("#{id}=EXTRUDED_FACE_SOLID('',#70,#33,1.);\n");
    let own: Solid = |id| {
        let (face, bound) = (id + 20_000, id + 30_000);
        format!(
            "#{id}=EXTRUDED_FACE_SOLID('',#{face},#33,1.);
#{face}=FACE_SURFACE('',(#{bound}),#72,.T.);\n#{bound}=FACE_OUTER_BOUND('',#73,.T.);\n"
        )
    };
    let disc: Solid = |id| format!("#{id}=SWEPT_DISK_SOLID('',#70,2.,$,0.,1.);\n");
    // What a further solid reads again: of a face that is read again too, its list of one bound.
    for (what, records, solid, again) in [
        ("one face", format!("{round}{face}"), one, LONG + 1),
        ("one loop of many faces", round, own, LONG),
        ("one curve of many discs", along, disc, LONG),
    ] {
        let of = |solids: usize| {
            let mut more = records.clone();
            for k in 0..solids {
                let (id, sum) = (10_000 + k, 20_000 + k);
                let before = if k == 0 { 51 } else { sum - 1 };
                more += &solid(id);
                writeln!(more, "#{sum}=BOOLEAN_RESULT('',.UNION.,#{before},#{id});").unwrap();
            }
            let last = 19_999 + solids;
            rooted(&format!("BOOLEAN_RESULT('',.UNION.,#{last},#52)"), &more)
        };
        let most = 1 + 1_000_000 / again;
        let read = scx_step::read(&exchange(&of(most)), &ReadOptions::default()).unwrap();
        assert!(read.skipped.is_empty(), "{what}: {:?}", read.skipped);
        assert_eq!(limit(fault(&of(most + 1))), too_many_again(), "{what}");
    }
}

/// Why the solid #40 is refused that reads more again than a million entries.
fn too_many_again() -> P21Error {
    let (id, limit) = (40, 1_000_000);
    P21Error::Exhausted(Limit::TooManyInstances { id, limit })
}

/// The error under all that it was reached through.
fn limit(mut why: P21Error) -> P21Error {
    while let P21Error::Within { source, .. } = why {
        why = *source;
    }
    why
}

/// So is one loop that a face lists many times, where two faces do: each by itself has no more edges
/// than a face may have. And one shell that a solid lists as many voids, before a face of it is read:
/// here there is none.
#[test]
fn very_many_times_one_list() {
    let refs = |id: u64, times: usize| vec![format!("#{id}"); times].join(",");
    let sum = "BOOLEAN_RESULT('',.UNION.,#42,#43)";
    let faces = |times: usize| {
        let mut more = format!(
            "#72=PLANE('',#30);\n#73=EDGE_LOOP('',({}));\n#74=ORIENTED_EDGE('',*,*,#75,.T.);
#75=EDGE_CURVE('',#76,#76,#77,.T.);\n#76=VERTEX_POINT('',#32);\n#77=CIRCLE('',#30,1.);
#78=FACE_BOUND('',#73,.T.);\n",
            refs(74, 1_000)
        );
        for (solid, face) in [(42, 70), (43, 71)] {
            let bounds = refs(78, times);
            writeln!(more, "#{solid}=EXTRUDED_FACE_SOLID('',#{face},#33,1.);").unwrap();
            writeln!(more, "#{face}=FACE_SURFACE('',({bounds}),#72,.T.);").unwrap();
        }
        rooted(sum, &more)
    };
    // The first time of all is none again.
    let read = scx_step::read(&exchange(&faces(500)), &ReadOptions::default()).unwrap();
    assert!(read.skipped.is_empty(), "{:?}", read.skipped);
    assert_eq!(limit(fault(&faces(999))), too_many_again());

    let voids = |times: usize| {
        let more = format!(
            "#42=BREP_WITH_VOIDS('',#70,({}));\n#43=BLOCK('',#30,1.,1.,1.);
#70=CLOSED_SHELL('',(#79));\n#71=ORIENTED_CLOSED_SHELL('',*,#72,.F.);
#72=CLOSED_SHELL('',({}));\n",
            refs(71, times),
            refs(79, 999)
        );
        limit(fault(&rooted(sum, &more)))
    };
    assert_eq!(voids(1_001).name(), "missing");
    assert_eq!(voids(1_002), too_many_again());

    // Nor does one shell list a face of many bounds without end: they are read each time.
    let faces = |times: usize| {
        let more = format!(
            "#42=MANIFOLD_SOLID_BREP('',#70);\n#43=BLOCK('',#30,1.,1.,1.);
#70=CLOSED_SHELL('',({}));\n#71=ADVANCED_FACE('',({}),#72,.T.);\n#72=PLANE('',#30);
#73=FACE_BOUND('',#74,.T.);\n#74=POLY_LOOP('',(#32));\n",
            refs(71, times),
            refs(73, 1_000)
        );
        rooted(sum, &more)
    };
    let read = scx_step::read(&exchange(&faces(1_001)), &ReadOptions::default()).unwrap();
    assert!(read.skipped.is_empty(), "{:?}", read.skipped);
    assert_eq!(limit(fault(&faces(1_002))), too_many_again());
}
