// Written for solidcorex. Apache-2.0.
//! Copies of solids (`SOLID_REPLICA`): moved, turned, mirrored and scaled, listed by themselves and
//! in a tree, of a solid of any kind; and those that give no body.

use std::f64::consts::PI;

use scx_p21::P21Error;

use super::faults::{beside, fault};
use super::operations::{block, holds, moved, tree};
use super::*;

/// The operator #`id` that takes the world to the frame `place` at `at` there, scaled by `scale`,
/// with the frame's x axis turned round where `mirrored`; on the records that are next.
fn operator(id: u64, place: Place, at: [f64; 3], scale: f64, mirrored: bool) -> String {
    let x = if mirrored { -1.0 } else { 1.0 };
    let [p, a, b, c] = [1, 2, 3, 4].map(|k| id + k);
    format!(
        "#{id}=CARTESIAN_TRANSFORMATION_OPERATOR_3D('','',#{a},#{b},#{p},{scale:?},#{c});
#{p}=CARTESIAN_POINT('',{});
#{a}=DIRECTION('',{});
#{b}=DIRECTION('',{});
#{c}=DIRECTION('',{});\n",
        list(place.point(at)),
        list(place.direction([x, 0.0, 0.0])),
        list(place.direction([0.0, 1.0, 0.0])),
        list(place.direction([0.0, 0.0, 1.0]))
    )
}

/// The body #40, a copy, held against its measures in each of the ways of [`super::holds`].
fn copied(
    records: impl Fn(Place) -> String + 'static,
    faces: usize,
    volume: f64,
    area: f64,
    centroid: [f64; 3],
) {
    super::holds(&Row {
        what: records(PLAIN),
        records: Box::new(records),
        faces,
        volume,
        area,
        centroid,
    });
}

/// A wedge, which is no mirror image of itself moved, in another place, mirrored, and scaled.
#[test]
fn a_wedge_moved_mirrored_and_scaled() {
    // The mean width at y: 10 - 6 y / 20. Its square's half over the volume is the centre in x.
    let section = 140.0;
    let centre = [
        (10.0 * 10.0 + 10.0 * 4.0 + 4.0 * 4.0) * 20.0 / 6.0 / section,
        20.0 * 20.0 * (10.0 + 2.0 * 4.0) / 6.0 / section,
        15.0,
    ];
    let area = 2.0 * section + 30.0 * (10.0 + 4.0 + 20.0 + 436_f64.sqrt());
    for (at, scale, mirrored) in [
        ([3.0, -4.0, 5.0], 1.0, false),
        ([0.0; 3], 1.0, true),
        ([3.0, -4.0, 5.0], 0.5, true),
    ] {
        let records = move |place| {
            format!(
                "#40=SOLID_REPLICA('{NAME}',#41,#200);
#41=RIGHT_ANGULAR_WEDGE('',#42,10.,20.,30.,4.);\n{}\n{}",
                moved(42, PLAIN, [0.0; 3]),
                operator(200, place, at, scale, mirrored)
            )
        };
        let x = if mirrored { -scale } else { scale };
        let centroid = [
            at[0] + x * centre[0],
            at[1] + scale * centre[1],
            at[2] + scale * centre[2],
        ];
        let volume = 30.0 * section * scale * scale * scale;
        copied(records, 6, volume, area * scale * scale, centroid);
    }
}

/// The move #`id` by `by` in the frame `place`, on the record that is next.
fn shift(id: u64, place: Place, by: [f64; 3]) -> String {
    let by = list(place.direction(by));
    let at = id + 1;
    format!(
        "#{id}=CARTESIAN_TRANSFORMATION_OPERATOR_3D('','',$,$,#{at},1.,$);\n#{at}=CARTESIAN_POINT('',{by});\n"
    )
}

/// The copy of a solid by its faces, of the copy of one, and of a tree. None of what is copied is a
/// body itself, nor said to be unused.
#[test]
fn copies_of_solids_of_any_kind() {
    let size = [10.0, 20.0, 30.0];
    for kind in ["MANIFOLD_SOLID_BREP", "FACETED_BREP"] {
        let records = move |place| {
            format!(
                "#40=SOLID_REPLICA('{NAME}',#300,#200);\n{}{}",
                shift(200, place, [1.0, 2.0, 3.0]),
                faceted(kind, 300, place, [0.0; 3], size)
            )
        };
        copied(records, 6, 6000.0, 2200.0, [6.0, 12.0, 18.0]);
    }
    let again = move |place| {
        format!(
            "#40=SOLID_REPLICA('{NAME}',#41,#200);\n#41=SOLID_REPLICA('',#300,#200);\n{}{}",
            shift(200, place, [1.0, 2.0, 3.0]),
            block(300, place, [0.0; 3], size)
        )
    };
    copied(again, 6, 6000.0, 2200.0, [7.0, 14.0, 21.0]);
    let of_tree = move |place| {
        let cut = tree(
            "DIFFERENCE",
            "#42=BLOCK('',#30,30.,20.,10.);\n#43=RIGHT_CIRCULAR_CYLINDER('',#301,12.,3.);",
        );
        format!(
            "#40=SOLID_REPLICA('{NAME}',#49,#200);\n{}{}{}",
            shift(200, place, [0.0, 0.0, 9.0]),
            cut.replace("#40=", "#49="),
            moved(300, place, [15.0, 10.0, -1.0])
        )
    };
    let (volume, area) = (6000.0 - 90.0 * PI, 2200.0 + 42.0 * PI);
    copied(of_tree, 7, volume, area, [15.0, 10.0, 14.0]);
}

/// A copy of one operand as another: a plate with two holes.
#[test]
fn a_copy_in_a_tree() {
    let records = |place| {
        format!(
            "#42=BOOLEAN_RESULT('',.DIFFERENCE.,#44,#200);\n#43=SOLID_REPLICA('',#200,#210);
#44=BLOCK('',#30,30.,20.,10.);\n#200=RIGHT_CIRCULAR_CYLINDER('',#202,12.,3.);\n{}\n{}",
            moved(201, place, [7.0, 10.0, -1.0]),
            shift(210, place, [16.0, 0.0, 0.0])
        )
    };
    let (volume, area) = (6000.0 - 180.0 * PI, 2200.0 + 84.0 * PI);
    holds(("DIFFERENCE", records), 8, volume, area, [15.0, 10.0, 5.0]);
}

/// A copy that does not read is skipped, with the fault of the record that has it.
#[test]
fn a_copy_that_is_none() {
    let by = "#42=CARTESIAN_TRANSFORMATION_OPERATOR_3D('','',$,$,#32,1.,$);\n";
    for (parent, more, node, name) in [
        (40, "", 40, "cycle"),
        (41, "#41=SOLID_REPLICA('',#40,#42);\n", 40, "cycle"),
        (41, "", 41, "missing"),
        (
            41,
            "#41=ELLIPSOID('',#30,1.,2.,3.);\n",
            41,
            "unsupported_entity",
        ),
        (41, "#41=BLOCK('',#30,1.,0.,3.);\n", 41, "solid_size"),
        (
            41,
            "#41=HALF_SPACE_SOLID('',#43,.T.);\n#43=PLANE('',#30);\n",
            41,
            "wrong_type",
        ),
    ] {
        let text =
            format!("SOLID_REPLICA('',#{parent},#42);\n{by}{more}#99=DIRECTION('',(1.,0.,0.))");
        let mut why = &fault(&beside(&text));
        while let P21Error::Within { source, .. } = why {
            why = source;
        }
        assert_eq!((why.id(), why.name()), (Some(node), name), "{more}");
    }
}
