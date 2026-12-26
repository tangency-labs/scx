// Written for solidcorex. Apache-2.0.
//! Half spaces (`HALF_SPACE_SOLID`, `BOXED_HALF_SPACE`): which side of its surface one is, what a
//! solid is that one cuts, and where one gives no body.

use std::f64::consts::PI;

use scx_p21::P21Error;
use scx_step::{BuildError, TreeFault};

use super::faults::fault;
use super::operations::{holds, moved, placement, rooted, tree, unbuilt};
use super::*;

/// The half space #`id` of the plane across the x axis of the frame `place` at `x`, whose normal is
/// along that, on the records that are next.
fn across(id: u64, place: Place, x: f64, flag: &str) -> String {
    format!(
        "#{id}=HALF_SPACE_SOLID('',#{},.{flag}.);\n#{}=PLANE('',#{});\n{}\n",
        id + 1,
        id + 1,
        id + 2,
        placement(
            id + 2,
            place,
            [x, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0]
        )
    )
}

/// Half a block, on either side: where the flag is true the half space is what the plane's normal
/// points away from. An intersection keeps that and a difference the rest.
#[test]
fn a_block_cut_in_half() {
    for (operator, flag, x) in [
        ("INTERSECTION", "T", 2.5),
        ("INTERSECTION", "F", 7.5),
        ("DIFFERENCE", "T", 7.5),
        ("DIFFERENCE", "F", 2.5),
    ] {
        let records = move |place| {
            let half = across(200, place, 5.0, flag).replace("#200=", "#43=");
            format!("#42=BLOCK('',#30,10.,20.,30.);\n{half}")
        };
        holds((operator, records), 6, 3000.0, 1700.0, [x, 10.0, 15.0]);
    }
    // In an intersection it may be the first operand.
    let records = |place| {
        let half = across(200, place, 5.0, "T").replace("#200=", "#42=");
        format!("#43=BLOCK('',#30,10.,20.,30.);\n{half}")
    };
    holds(
        ("INTERSECTION", records),
        6,
        3000.0,
        1700.0,
        [2.5, 10.0, 15.0],
    );
}

/// The inside of a cylinder and of a sphere, whose normals point out of them.
#[test]
fn a_block_cut_by_a_curved_surface() {
    let by = |flag: &'static str| {
        move |place| {
            format!(
                "#42=BLOCK('',#30,30.,20.,10.);\n#43=HALF_SPACE_SOLID('',#44,.{flag}.);
#44=CYLINDRICAL_SURFACE('',#45,3.);\n{}",
                moved(45, place, [15.0, 10.0, 0.0])
            )
        }
    };
    let centre = [15.0, 10.0, 5.0];
    let (volume, area) = (6000.0 - 90.0 * PI, 2200.0 + 42.0 * PI);
    holds(("DIFFERENCE", by("T")), 7, volume, area, centre);
    holds(("INTERSECTION", by("F")), 7, volume, area, centre);
    holds(("INTERSECTION", by("T")), 3, 90.0 * PI, 78.0 * PI, centre);
    let ball = |_| {
        "#42=BLOCK('',#30,10.,10.,10.);\n#43=HALF_SPACE_SOLID('',#44,.T.);
#44=SPHERICAL_SURFACE('',#30,5.);"
            .to_owned()
    };
    let (volume, area) = (500.0 / 24.0 * PI, (18.75 + 12.5) * PI);
    holds(("INTERSECTION", ball), 4, volume, area, [1.875; 3]);
}

/// Half spaces among the other operands of operations of one kind.
#[test]
fn half_spaces_in_a_chain() {
    let records = |place| {
        format!(
            "#42=BOOLEAN_RESULT('',.DIFFERENCE.,#44,#45);
#44=BOOLEAN_RESULT('',.DIFFERENCE.,#46,#200);\n#46=BLOCK('',#30,30.,20.,10.);
#45=RIGHT_CIRCULAR_CYLINDER('',#221,12.,3.);\n{}{}{}",
            across(200, place, 5.0, "T"),
            across(210, place, 25.0, "F").replace("#210=", "#43="),
            moved(220, place, [15.0, 10.0, -1.0])
        )
    };
    let (volume, area) = (4000.0 - 90.0 * PI, 1600.0 + 42.0 * PI);
    holds(("DIFFERENCE", records), 7, volume, area, [15.0, 10.0, 5.0]);
}

/// The body #40 of the tree `operator` of `records`, sound, and its measures.
fn made(unit: Unit, operator: &str, records: &str) -> (Brep, Mass) {
    let records = PLAIN.records() + &tree(operator, records);
    let mut got = read(&part(unit, "#40", &records));
    assert_eq!((got.built.len(), got.unbuilt.len()), (1, 0));
    let body = got.built.remove(0).body;
    let full = run(|cx| check(&body, cx, Scope::Full)).unwrap();
    assert!(full.list.is_empty(), "{full:?}");
    let m = measure(&body);
    (body, m)
}

/// One in a box is a solid as any other: here with a block beside the box's half that is kept, or
/// in the half that is, which it is then all of.
#[test]
fn a_half_space_in_a_box() {
    for unit in [Unit::Mm, Unit::Inch] {
        for (flag, volume, area, x) in [("T", 4800.0, 2000.0, 4.0), ("F", 3000.0, 1700.0, 7.5)] {
            let records = format!(
                "#42=BOXED_HALF_SPACE('',#201,.{flag}.,#44);\n#44=BOX_DOMAIN(#32,10.,20.,30.);
#43=BLOCK('',#45,3.,20.,30.);\n{}{}",
                moved(45, PLAIN, [5.0, 0.0, 0.0]),
                across(200, PLAIN, 5.0, "T")
            );
            let (body, m) = made(unit, "UNION", &records);
            let mm = unit.mm();
            assert_eq!(body.faces().count(), 6, "{flag}");
            let volume = volume * mm * mm * mm;
            near(m.volume, volume, volume, "volume");
            near(m.area, area * mm * mm, area * mm * mm, "area");
            near(m.centroid().unwrap().x, x * mm, 100.0 * mm, "centroid");
        }
    }
}

/// A plane that a block does not reach, or only touches, leaves all of it or nothing.
#[test]
fn a_plane_beside_a_block() {
    for x in [10.0, 20.0] {
        let records = |flag| {
            let half = across(200, PLAIN, x, flag).replace("#200=", "#43=");
            format!("#42=BLOCK('',#30,10.,20.,30.);\n{half}")
        };
        let (body, m) = made(Unit::Mm, "INTERSECTION", &records("T"));
        assert_eq!(body.faces().count(), 6);
        near(m.volume, 6000.0, 6000.0, "volume");
        let half = across(200, PLAIN, x, "F");
        let why = unbuilt(&rooted("BOOLEAN_RESULT('',.INTERSECTION.,#51,#200)", &half));
        assert_eq!(why.name(), "step_tree_empty");
    }
}

/// What has no end is no body: a union with a half space, one less something, and those that no
/// solid stands with. The fault is that of the operation.
#[test]
fn what_has_no_end() {
    for root in [
        "BOOLEAN_RESULT('',.UNION.,#51,#200)",
        "BOOLEAN_RESULT('',.UNION.,#200,#51)",
        "BOOLEAN_RESULT('',.DIFFERENCE.,#200,#51)",
        "BOOLEAN_RESULT('',.DIFFERENCE.,#200,#200)",
        "BOOLEAN_RESULT('',.INTERSECTION.,#200,#200)",
    ] {
        let why = unbuilt(&rooted(root, &across(200, PLAIN, 5.0, "T")));
        let cause = TreeFault::Unbounded;
        assert_eq!(why, BuildError::Tree { entity: 41, cause }, "{root}");
        assert_eq!(why.name(), "step_tree_unbounded");
    }
}

/// A half space is no tree by itself, and only of a surface that parts space in two.
#[test]
fn a_half_space_that_does_not_read() {
    const HALF: &str = "#42=HALF_SPACE_SOLID('',#43,.T.);\n";
    for (root, half, more, node, name) in [
        (
            "HALF_SPACE_SOLID('',#43,.T.)",
            "",
            "#43=PLANE('',#30);",
            41,
            "wrong_type",
        ),
        (
            "BOOLEAN_RESULT('',.DIFFERENCE.,#51,#42)",
            HALF,
            "#43=CONICAL_SURFACE('',#30,1.,0.5);",
            43,
            "unsupported_entity",
        ),
        (
            "BOOLEAN_RESULT('',.DIFFERENCE.,#51,#42)",
            HALF,
            "",
            43,
            "missing",
        ),
        (
            "BOOLEAN_RESULT('',.DIFFERENCE.,#51,#44)",
            "",
            "#44=BOXED_HALF_SPACE('',#43,.T.,#45);\n#45=BOX_DOMAIN(#32,1.,0.,1.);",
            45,
            "solid_size",
        ),
    ] {
        let text = rooted(root, &format!("{half}{more}\n"));
        let mut why = &fault(&text);
        while let P21Error::Within { source, .. } = why {
            why = source;
        }
        assert_eq!((why.id(), why.name()), (Some(node), name), "{root} {more}");
    }
}
