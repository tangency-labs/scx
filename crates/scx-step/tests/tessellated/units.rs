// Written for solidcorex. Apache-2.0.
//! What a read says of the length units its meshes are read and placed in.

use scx_num::budget::Stop;
use scx_num::vector3d::Point3;
use scx_p21::units::{UnitKind, Units};
use scx_step::{AssumedUnits, Import, ImportWarning, PlacedMesh, ReadOptions, World};

use crate::fixture::*;

/// A context #2 of angles in degrees that names no length unit.
const DEGREES: &str = "#2=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNIT_ASSIGNED_CONTEXT((#3))\
    REPRESENTATION_CONTEXT('',''));\
    #3=(CONVERSION_BASED_UNIT('DEGREE',#4)NAMED_UNIT(#5)PLANE_ANGLE_UNIT());\
    #4=PLANE_ANGLE_MEASURE_WITH_UNIT(PLANE_ANGLE_MEASURE(0.5),#6);\
    #5=DIMENSIONAL_EXPONENTS(0.,0.,0.,0.,0.,0.,0.);\
    #6=(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.));";

/// Millimetres and radians, as the context #82.
const FIRST: &str = "#81=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));\
    #82=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNIT_ASSIGNED_CONTEXT((#81,#83))\
    REPRESENTATION_CONTEXT('',''));#83=(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.));";
/// A body with no shell: it does not read, and is placed all the same.
const BODY: &str = "#60=MANIFOLD_SOLID_BREP('',$);";

/// Two parts that both list `item`: the shape of the one is #90 in millimetres, that of the
/// other #95 in the context #2 of `second`.
fn twice(second: &str, item: &str) -> String {
    let part = |n: u64, shape: u64| {
        format!(
            "#{n}=PRODUCT('P{n}','P{n}','',(#17));#{}=PRODUCT_DEFINITION_FORMATION('','',#{n});\
             #{}=PRODUCT_DEFINITION('','',#{},#8);#{}=PRODUCT_DEFINITION_SHAPE('','',#{});\
             #{}=SHAPE_DEFINITION_REPRESENTATION(#{},#{shape});",
            n + 1,
            n + 2,
            n + 1,
            n + 3,
            n + 2,
            n + 4,
            n + 3
        )
    };
    format!(
        "{FIRST}{second}#17=PRODUCT_CONTEXT('',#9,'');#8=PRODUCT_DEFINITION_CONTEXT('',#9,'');\
         #9=APPLICATION_CONTEXT('');{}{}\
         #90=TESSELLATED_SHAPE_REPRESENTATION('',({item}),#82);\
         #95=TESSELLATED_SHAPE_REPRESENTATION('',({item}),#2);",
        part(100, 90),
        part(110, 95)
    )
}

/// `data` read with a length unit of 10 mm assumed.
fn read_assuming(data: &str) -> Import {
    let opts = ReadOptions::default().assuming_units(Units {
        len: 10.0,
        ..Units::default()
    });
    read_with(data, &opts, &Stop::new())
}

/// The representations a length, and no angle, was assumed for, with the units said.
fn assumed(got: &Import) -> Vec<(Option<u64>, Units)> {
    let length_only = |a: &AssumedUnits| {
        assert!(a.which.length && !a.which.angle);
        (a.representation, a.units)
    };
    got.read.report.assumed.iter().map(length_only).collect()
}

/// The length assumed, and the angle that [`DEGREES`] names.
const SAID: Units = Units {
    len: 10.0,
    ang: 0.5,
};

/// How much larger `world` makes what it places.
fn scale(world: &World) -> f64 {
    let World::Placed(world) = world else {
        panic!("{world:?}");
    };
    world.x_axis().length()
}

#[test]
fn a_length_assumed_to_place_a_mesh_in_a_second_representation_is_said() {
    let got = read_assuming(&(twice(DEGREES, "#10") + &box_of_faces(|_| [0.; 3])));
    assert_eq!(got.meshes[0].representation, 90);
    let placed = got.read.products.meshes.iter();
    let placed: Vec<_> = placed
        .map(|p| (p.representation, scale(&p.world)))
        .collect();
    assert_eq!(placed, [(90, 1.0), (95, 10.0)]);
    assert_eq!(assumed(&got), [(Some(95), SAID)]);
}

#[test]
fn the_angle_a_file_names_is_said_beside_the_length_assumed() {
    let data = format!("#90=TESSELLATED_SHAPE_REPRESENTATION('',(#10),#2);{DEGREES}");
    let got = read_assuming(&(data + &box_of_faces(|_| [0.; 3])));
    assert_eq!(assumed(&got), [(Some(90), SAID)]);
}

#[test]
fn a_length_assumed_to_place_a_body_in_a_second_representation_is_said() {
    let got = read_assuming(&(twice(DEGREES, "#60") + BODY));
    let placed = got.read.products.placed.iter();
    let placed: Vec<_> = placed
        .map(|p| (p.representation, scale(&p.world)))
        .collect();
    assert_eq!(placed, [(90, 1.0), (95, 10.0)]);
    assert_eq!(assumed(&got), [(Some(95), SAID)]);
}

/// A mapped item of #90, one along x, alone in the shape #95 of the second part.
fn mapped_alone(second: &str, item: &str) -> String {
    twice(second, item).replace(&format!("('',({item}),#2)"), "('',(#70),#2)")
        + "#70=MAPPED_ITEM('',#71,#72);#71=REPRESENTATION_MAP(#74,#90);\
           #72=AXIS2_PLACEMENT_3D('',#73,$,$);#73=CARTESIAN_POINT('',(1.,0.,0.));\
           #74=AXIS2_PLACEMENT_3D('',#75,$,$);#75=CARTESIAN_POINT('',(0.,0.,0.));"
}

#[test]
fn a_length_assumed_for_a_mapped_item_alone_is_said() {
    let mesh = mapped_alone(DEGREES, "#10") + &box_of_faces(|_| [0.; 3]);
    for data in [mesh, mapped_alone(DEGREES, "#60") + BODY] {
        let got = read_assuming(&data);
        let tree = &got.read.products;
        let bodies = tree.placed.iter().map(|p| p.world);
        let placed = bodies.chain(tree.meshes.iter().map(|p| p.world));
        let at = |world: World| world.placed().unwrap().apply(Point3::ORIGIN).to_array()[0];
        assert!(placed.map(at).any(|x| x == 10.0), "{data}");
        assert_eq!(assumed(&got), [(Some(95), SAID)], "{data}");
    }
}

#[test]
fn a_length_assumed_for_the_origin_of_a_map_is_said() {
    // The map's origin, one along x, is in the representation #96 of axes only, which names no
    // length unit; the one related to it has the item, in millimetres as all else.
    let data = |item| {
        let data = mapped_alone(DEGREES, item)
            .replace("(#74,#90)", "(#74,#96)")
            .replace("('',(#70),#2)", "('',(#70),#82)")
            .replace("(0.,0.,0.)", "(1.,0.,0.)");
        data + "#96=SHAPE_REPRESENTATION('',(#74),#2);\
                #97=SHAPE_REPRESENTATION_RELATIONSHIP('','',#96,#90);"
    };
    let mesh = data("#10") + &box_of_faces(|_| [0.; 3]);
    for data in [mesh, data("#60") + BODY] {
        let got = read_assuming(&data);
        let tree = &got.read.products;
        let bodies = tree.placed.iter().map(|p| p.world);
        let placed = bodies.chain(tree.meshes.iter().map(|p| p.world));
        let at = |world: World| world.placed().unwrap().apply(Point3::ORIGIN).to_array()[0];
        assert_eq!(placed.map(at).collect::<Vec<_>>(), [-9.0], "{data}");
        assert_eq!(assumed(&got), [(Some(96), SAID)], "{data}");
    }
}

#[test]
fn a_length_assumed_for_a_body_and_a_mesh_of_one_representation_is_said_once() {
    // The representation is read for the body, which does not read, and then for the mesh.
    let data = format!("#90=SHAPE_REPRESENTATION('',(#60,#10),#2);{DEGREES}{BODY}");
    let got = read_assuming(&(data + &box_of_faces(|_| [0.; 3])));
    assert_eq!((got.read.skipped.len(), got.meshes.len()), (1, 1));
    assert_eq!(assumed(&got), [(Some(90), SAID)]);
}

#[test]
fn the_lengths_assumed_are_by_representation_whatever_they_are_for() {
    // The body of #95 is read before the mesh of #90.
    let data = format!(
        "#90=TESSELLATED_SHAPE_REPRESENTATION('',(#10),#2);\
         #95=SHAPE_REPRESENTATION('',(#60),#2);{DEGREES}{BODY}"
    );
    let got = read_assuming(&(data + &box_of_faces(|_| [0.; 3])));
    assert_eq!(assumed(&got), [(Some(90), SAID), (Some(95), SAID)]);
}

#[test]
fn a_prefix_that_is_not_known_is_said_of_a_second_representation_too() {
    let odd = context("#1=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.GROSS.,.METRE.));");
    for data in [twice(&odd, "#10"), mapped_alone(&odd, "#10")] {
        let got = read(&(data + &box_of_faces(|_| [0.; 3])));
        let of = |w: &ImportWarning| match w {
            ImportWarning::UnknownPrefix { representation, .. } => *representation,
            _ => None,
        };
        let said: Vec<u64> = got.read.report.warnings.iter().filter_map(of).collect();
        assert_eq!(said, [95]);
    }
}

/// A part whose shape is #90 of the items `first` in millimetres and #95 of `second`, related to
/// it, in the context #2 of `context`; and the box #10 of the faces #20 to #25.
fn shape_of_two(first: &str, context: &str, second: &str) -> String {
    let lists = |id, items| format!("#{id}=TESSELLATED_SHAPE_REPRESENTATION('',({items})");
    twice(context, "#10")
        .replace(&lists(90, "#10"), &lists(90, first))
        .replace(&lists(95, "#10"), &lists(95, second))
        // One part of both.
        .replace("#114=SHAPE_DEFINITION_REPRESENTATION(#113,#95);", "")
        + "#97=SHAPE_REPRESENTATION_RELATIONSHIP('','',#90,#95);"
        + &box_of_faces(|_| [0.; 3])
}

/// The meshes of a part whose shape is #90 of `first` in millimetres and #95 of `second`,
/// related to it, in the context #2 of `context`, as placed: each with its representation and
/// how many millimetres its file unit is there.
fn in_two_units(first: &str, context: &str, second: &str) -> Vec<(u64, u64, f64)> {
    let got = read(&shape_of_two(first, context, second));
    let read_at = |mesh| {
        got.read
            .meshes
            .iter()
            .find(|m| m.entity == mesh)
            .unwrap()
            .mm
    };
    let placed = got.read.products.meshes.iter();
    let unit = |p: &PlacedMesh| read_at(p.mesh).unwrap() * scale(&p.world);
    placed
        .map(|p| (p.mesh, p.representation, unit(p)))
        .collect()
}

#[test]
fn a_face_beside_its_solid_in_another_unit_is_placed_in_that_unit() {
    let placed = in_two_units("#10", &context(INCH), "#20");
    assert_eq!(placed, [(10, 90, 1.0), (20, 95, 25.4)]);
}

#[test]
fn a_mesh_a_shape_lists_in_two_units_is_placed_in_each() {
    // The face is beside its solid in both.
    let placed = in_two_units("#10,#20", &context(INCH), "#10,#20");
    assert_eq!(placed, [(10, 90, 1.0), (10, 95, 25.4)]);
}

#[test]
fn a_unit_written_in_two_ways_is_one() {
    // A conversion to 1 mm that is a last bit off, as the product of two factors can be.
    let odd = context(INCH).replace("LENGTH_MEASURE(25.4)", "LENGTH_MEASURE(1.0000000000000002)");
    assert_eq!(in_two_units("#10", &odd, "#20").len(), 1);
    assert_eq!(in_two_units("#10,#20", &odd, "#10,#20").len(), 1);
}

/// A face with one triangle in a shape of related representations that all list it, in units of
/// `first`, of `second` and of each of `more` millimetres: how many millimetres its shorter leg,
/// `1 / first` of the first unit, is where the tree places it.
fn legs(first: f64, second: f64, more: &[f64]) -> Vec<f64> {
    let unit = |id: u64, mm: f64| {
        let is = id + 100_000;
        format!(
            "#{id}=(CONVERSION_BASED_UNIT('X',#{is})LENGTH_UNIT()NAMED_UNIT(#6));\
             #{is}=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE({mm:e}),#7);"
        )
    };
    let millimetre = "#7=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));";
    let leg = first.recip();
    let data = twice(&context(&(unit(1, second) + millimetre)), "#20")
        .replace("#81=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));", &unit(81, first))
        // One part of both.
        .replace("#114=SHAPE_DEFINITION_REPRESENTATION(#113,#95);", "")
        + &format!(
            "#97=SHAPE_REPRESENTATION_RELATIONSHIP('','',#90,#95);\
             #20=TRIANGULATED_FACE('',#30,3,(),$,(),((1,2,3)));\
             #30=COORDINATES_LIST('',3,((0.,0.,0.),({leg:e},0.,0.),(0.,{leg:e},0.)));"
        );
    let more = more.iter().zip((200..).step_by(4)).map(|(&mm, id)| {
        let [unit_id, context, link] = [id + 1, id + 2, id + 3];
        unit(unit_id, mm)
            + &format!(
                "#{id}=TESSELLATED_SHAPE_REPRESENTATION('',(#20),#{context});\
                 #{context}=(GEOMETRIC_REPRESENTATION_CONTEXT(3)\
                 GLOBAL_UNIT_ASSIGNED_CONTEXT((#{unit_id},#3))REPRESENTATION_CONTEXT('',''));\
                 #{link}=SHAPE_REPRESENTATION_RELATIONSHIP('','',#90,#{id});"
            )
    });
    let got = read(&(data + &more.collect::<String>()));
    let mesh = got.meshes[0].mesh.as_ref().unwrap();
    let placed = got.read.products.meshes.iter();
    let leg = |p: &PlacedMesh| mesh.positions[1].to_array()[0] * scale(&p.world);
    placed.map(leg).collect()
}

#[test]
fn units_far_from_a_millimetre_are_told_apart() {
    // Past the greatest and below the least number of single precision, far from both, and two
    // that are one number in it.
    for (first, second, times) in [
        (1e40, 1e44, 1e4),
        (1e-46, 1e-50, 1e-4),
        (1e-3, 1e3, 1e6),
        (1.0, 1.000_000_05, 1.000_000_05),
    ] {
        let legs = legs(first, second, &[]);
        assert_eq!(legs.len(), 2, "{first:e} and {second:e}");
        near(legs[0], 1.0, 1e-12);
        near(legs[1] / times, 1.0, 1e-12);
    }
}

#[test]
fn units_a_last_bit_apart_are_one_wherever_they_are() {
    // The first is where a number rounded to 24 bits goes up, so rounding tells the two apart.
    let edge = 1.0_f64 + 1.0 / 16_777_216.0;
    for unit in [edge, 25.4, 304.8, 1e40, 1e-46] {
        for second in [unit.next_up(), unit.next_down()] {
            assert_eq!(legs(unit, second, &[]).len(), 1, "{unit:e} and {second:e}");
        }
    }
    // Two of them where a third is as far from the first as one of its unit can be, and farther.
    let edge = 1.000_000_000_001_f64;
    assert_eq!(legs(1.0, edge, &[edge.next_up()]).len(), 1);
    // One between two that are too far apart to be one unit does not make them one.
    let (between, apart) = (1.000_000_000_000_75, 1.000_000_000_001_5);
    assert_eq!(legs(1.0, apart, &[]).len(), 2);
    assert_eq!(legs(1.0, apart, &[between]).len(), 2);
    let apart = 1.000_000_1_f64;
    assert_eq!(legs(1.0, apart, &[apart.next_up()]).len(), 2);
}

#[test]
fn a_mesh_is_placed_by_its_length_unit_whatever_is_wrong_with_the_angles_of_a_body() {
    // A representation in inches with no angle unit lists the mesh and a body, which is read in
    // #80, where both units are named. The other one of the mesh is in millimetres.
    let inches = "#1=(CONVERSION_BASED_UNIT('INCH',#5)LENGTH_UNIT()NAMED_UNIT(#6));\
         #5=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#81);\
         #2=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNIT_ASSIGNED_CONTEXT((#1))\
         REPRESENTATION_CONTEXT('',''));";
    // The mesh is read in #90, and placed by it and by #95.
    for (first, second, times) in [
        ("(#60,#10),#2", "(#10),#82", 1.0 / 25.4),
        ("(#10),#82", "(#60,#10),#2", 25.4),
    ] {
        let data = twice(inches, "#10")
            .replace("('',(#10),#82)", &format!("('',{first})"))
            .replace("#95=TESSELLATED_SHAPE_REPRESENTATION('',(#10),#2)", "#95=")
            .replace("#95=;", &format!("#95=SHAPE_REPRESENTATION('',{second});"))
            + "#80=SHAPE_REPRESENTATION('',(#60),#82);\
               #98=SHAPE_REPRESENTATION_RELATIONSHIP('','',#80,#90);"
            + BODY
            + &box_of_faces(|_| [0.; 3]);
        let got = read(&data);
        assert_eq!(got.meshes[0].representation, 90, "{second}");
        let placed = got.read.products.meshes.iter();
        let placed: Vec<_> = placed
            .map(|p| (p.representation, scale(&p.world)))
            .collect();
        assert_eq!(placed.len(), 2, "{second}");
        assert_eq!(placed[0], (90, 1.0), "{second}");
        assert_eq!(placed[1].0, 95, "{second}");
        near(placed[1].1, times, 1e-12);
    }
}

#[test]
fn a_mapped_item_two_units_list_is_placed_by_each() {
    // The item #70 one along x places #74 and #75, which list the item #80 one along y, and that
    // places the box in millimetres. #90 and #74 are in millimetres, #95 and #75 in the unit #1.
    let items = "#70=MAPPED_ITEM('',#71,#72);#71=REPRESENTATION_MAP(#77,#74);\
         #72=AXIS2_PLACEMENT_3D('',#73,$,$);#73=CARTESIAN_POINT('',(1.,0.,0.));\
         #74=TESSELLATED_SHAPE_REPRESENTATION('',(#79),#82);\
         #75=TESSELLATED_SHAPE_REPRESENTATION('',(#79),#2);\
         #76=SHAPE_REPRESENTATION_RELATIONSHIP('','',#74,#75);\
         #77=AXIS2_PLACEMENT_3D('',#78,$,$);#78=CARTESIAN_POINT('',(0.,0.,0.));\
         #79=MAPPED_ITEM('',#84,#85);#84=REPRESENTATION_MAP(#77,#87);\
         #85=AXIS2_PLACEMENT_3D('',#86,$,$);#86=CARTESIAN_POINT('',(0.,1.,0.));\
         #87=TESSELLATED_SHAPE_REPRESENTATION('',(#10),#82);";
    let at = |context: &str| -> Vec<[f64; 3]> {
        let got = read(&(shape_of_two("#70", context, "#70") + items));
        let placed = got.read.products.meshes.iter();
        let origin = |p: &PlacedMesh| {
            assert_eq!((p.mesh, p.representation), (10, 87));
            assert_eq!(p.mapped_by, [70, 79]);
            let World::Placed(world) = p.world else {
                panic!("{:?}", p.world);
            };
            world.apply(Point3::ORIGIN).to_array()
        };
        placed.map(origin).collect()
    };
    let each = [[1., 1.], [1., 25.4], [25.4, 1.], [25.4, 25.4]];
    assert_eq!(at(&context(INCH)), each.map(|[x, y]| [x, y, 0.]));
    // In one unit, however it is written, all four are one.
    assert_eq!(at(&context(MM)), [[1., 1., 0.]]);
    let odd = context(INCH).replace("LENGTH_MEASURE(25.4)", "LENGTH_MEASURE(1.0000000000000002)");
    assert_eq!(at(&odd), [[1., 1., 0.]]);
}

#[test]
fn each_fault_of_a_mapped_item_is_said_once() {
    // The context of #90 and #96 names no length unit, that of #95 names two.
    let two = context(INCH).replace("((#1,#3))", "((#1,#7,#3))");
    let data = shape_of_two("#70", &two, "#70").replace("('',(#70),#82)", "('',(#70),#79)")
        + "#70=MAPPED_ITEM('',#71,#72);#71=REPRESENTATION_MAP(#72,#74);\
           #72=AXIS2_PLACEMENT_3D('',#73,$,$);#73=CARTESIAN_POINT('',(1.,0.,0.));\
           #74=TESSELLATED_SHAPE_REPRESENTATION('',(#10),#82);\
           #79=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNIT_ASSIGNED_CONTEXT((#83))\
           REPRESENTATION_CONTEXT('',''));\
           #96=TESSELLATED_SHAPE_REPRESENTATION('',(#70),#79);\
           #98=SHAPE_REPRESENTATION_RELATIONSHIP('','',#90,#96);";
    let got = read(&data);
    let of = |w: &ImportWarning| match w {
        ImportWarning::MappedItemLeftOut { item: 70, why } => Some(format!("{why:?}")),
        _ => None,
    };
    let said: Vec<String> = got.read.report.warnings.iter().filter_map(of).collect();
    assert_eq!(said.len(), 2, "{said:?}");
    assert!(said[0].contains("Missing("), "{said:?}");
    assert!(said[1].contains("Conflicting("), "{said:?}");
}

/// A length unit whose size does not read.
const WIBBLE: &str = "#1=(LENGTH_UNIT()NAMED_UNIT(*)WIBBLE_UNIT($,.METRE.));";

#[test]
fn a_length_unit_of_a_mesh_that_does_not_read_is_said() {
    // The unit is the mesh's only one, and the length assumed is taken for it.
    let got = read_assuming(&loose(WIBBLE, "#10", &box_of_faces(|_| [0.; 3])));
    near(volume(got.meshes[0].mesh.as_ref().unwrap()), 6_000., 1e-9);
    assert_eq!(assumed(&got).len(), 1);
    let units = |got: &Import| {
        let of = |w: &&ImportWarning| {
            matches!(
                w,
                ImportWarning::UnreadableUnit { .. } | ImportWarning::IgnoredUnit { .. }
            )
        };
        got.read
            .report
            .warnings
            .iter()
            .filter(of)
            .cloned()
            .collect::<Vec<_>>()
    };
    assert_eq!(
        units(&got),
        [ImportWarning::UnreadableUnit {
            representation: Some(90),
            unit: 1,
            kind: UnitKind::Length,
            size: 10.,
        }]
    );
    // Beside it the context names millimetres, and the mesh is read in them.
    let both = format!(
        "{FIRST}{WIBBLE}#2=(GEOMETRIC_REPRESENTATION_CONTEXT(3)\
         GLOBAL_UNIT_ASSIGNED_CONTEXT((#1,#81))REPRESENTATION_CONTEXT('',''));\
         #90=TESSELLATED_SHAPE_REPRESENTATION('',(#10),#2);{}",
        box_of_faces(|_| [0.; 3])
    );
    let got = read_assuming(&both);
    near(volume(got.meshes[0].mesh.as_ref().unwrap()), 6., 1e-9);
    assert!(assumed(&got).is_empty());
    assert_eq!(
        units(&got),
        [ImportWarning::IgnoredUnit {
            representation: Some(90),
            unit: 1,
            kind: UnitKind::Length,
            size: 1.,
        }]
    );
}

/// The length unit #1 of `mm` millimetres, as a conversion.
fn odd_unit(mm: f64) -> String {
    INCH.replace("LENGTH_MEASURE(25.4)", &format!("LENGTH_MEASURE({mm:?})"))
}

#[test]
fn an_unrelated_part_does_not_change_which_units_are_one() {
    // The solid is listed in one unit and its face in another, 0.75 parts in 10^12 apart. Another
    // part has a mesh of its own in millimetres, as far from the first unit as that is from the
    // second. All three are on either side of any border drawn from the least of them.
    let (solid, face) = (1.000_000_000_000_75_f64, 1.000_000_000_001_5_f64);
    let first = "#81=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));";
    let conversion = format!(
        "#81=(CONVERSION_BASED_UNIT('X',#181)LENGTH_UNIT()NAMED_UNIT(#6));\
         #181=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE({solid:?}),#7);"
    );
    let shape = shape_of_two("#10", &context(&odd_unit(face)), "#20");
    assert!(shape.contains(first));
    let shape = shape.replace(first, &conversion);
    // Its ids are below those of the shape's representations, or above.
    for (rep, id) in [(50, 400), (950, 960)] {
        let other = format!(
            "#{id}=PRODUCT('Other','Other','',(#17));\
             #{}=PRODUCT_DEFINITION_FORMATION('','',#{id});\
             #{}=PRODUCT_DEFINITION('','',#{},#8);#{}=PRODUCT_DEFINITION_SHAPE('','',#{});\
             #{}=SHAPE_DEFINITION_REPRESENTATION(#{},#{rep});\
             #{rep}=TESSELLATED_SHAPE_REPRESENTATION('',(#{}),#{});\
             #{}=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNIT_ASSIGNED_CONTEXT((#7,#3))\
             REPRESENTATION_CONTEXT('',''));\
             #{}=TRIANGULATED_FACE('',#30,3,(),$,(),((1,2,3)));",
            id + 1,
            id + 2,
            id + 1,
            id + 3,
            id + 2,
            id + 4,
            id + 3,
            id + 5,
            id + 6,
            id + 6,
            id + 5
        );
        let placed = |data: &str| -> Vec<(u64, u64)> {
            let got = read(data);
            let placed = got.read.products.meshes.iter();
            placed.map(|p| (p.mesh, p.representation)).collect()
        };
        assert_eq!(placed(&shape), [(10, 90)]);
        let mut both = placed(&(shape.clone() + &other));
        both.sort_unstable();
        assert_eq!(both, [(10, 90), (id + 5, rep)], "{rep}");
    }
}

#[test]
fn units_in_small_steps_do_not_run_together() {
    // Each of the 1000 is 2^-51 from the next, and the last 1.44 parts in 10^12 from the first.
    let edge = 1.000_000_000_001_f64;
    let step = 2.0 * f64::EPSILON;
    let steps: Vec<f64> = (1..=1_000).map(|k| edge + f64::from(k) * step).collect();
    let legs = legs(1.0, edge, &steps);
    assert_eq!(legs.len(), 2, "{legs:?}");
    // The first that is past the unit of the one placed is placed too, and stands for the rest.
    assert!(legs[1] > 1.000_000_000_001 && legs[1] < 1.000_000_000_001_01);
}

#[test]
fn a_face_is_within_two_steps_of_the_solid_that_is_placed() {
    // The solid is listed at 1 mm and at `near`, which is one unit with that, so it is placed
    // once; its face is listed at `far`, one unit with `near` and not with 1 mm.
    let (near, far) = (1.000_000_000_000_75_f64, 1.000_000_000_001_5_f64);
    let placed = |second: &str| -> Vec<(u64, u64)> {
        let more = format!(
            "#92=AXIS2_PLACEMENT_3D('',#93,$,$);#93=CARTESIAN_POINT('',(0.,0.,0.));\
             #96=TESSELLATED_SHAPE_REPRESENTATION('',(#20),#401);\
             #401=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNIT_ASSIGNED_CONTEXT((#402,#3))\
             REPRESENTATION_CONTEXT('',''));\
             #402=(CONVERSION_BASED_UNIT('Y',#403)LENGTH_UNIT()NAMED_UNIT(#6));\
             #403=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE({far:?}),#7);\
             #98=SHAPE_REPRESENTATION_RELATIONSHIP('','',#90,#96);"
        );
        let got = read(&(shape_of_two("#10", &context(&odd_unit(near)), second) + &more));
        let placed = got.read.products.meshes.iter();
        placed.map(|p| (p.mesh, p.representation)).collect()
    };
    assert_eq!(placed("#10"), [(10, 90)]);
    // Without the solid at `near` the face has none in its unit.
    assert_eq!(placed("#92"), [(10, 90), (20, 96)]);
}
