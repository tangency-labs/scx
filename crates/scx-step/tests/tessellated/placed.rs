// Written for solidcorex. Apache-2.0.
//! Where the product tree puts the meshes, and how they look.

use scx_brep::Document;
use scx_num::budget::Stop;
use scx_num::vector3d::Point3;
use scx_step::{ImportWarning, Occurrence, ReadOptions};

use crate::fixture::*;

/// The product `name`: its `PRODUCT_DEFINITION` is #`pd`, its `PRODUCT_DEFINITION_SHAPE`
/// #`pd + 4`.
fn product(pd: u64, name: &str) -> String {
    format!(
        "#{}=PRODUCT('{name}','{name}','',(#{}));#{}=PRODUCT_CONTEXT('',#9,'mechanical');\
         #{}=PRODUCT_DEFINITION_FORMATION('','',#{});#{pd}=PRODUCT_DEFINITION('design','',#{},#8);\
         #{}=PRODUCT_DEFINITION_SHAPE('','',#{pd});",
        pd + 1,
        pd + 2,
        pd + 2,
        pd + 3,
        pd + 1,
        pd + 3,
        pd + 4
    )
}

/// The box #10 as the part `Block`, whose shape is `representation` (#90), used twice by the
/// assembly `Pair`: at the origin, and turned a quarter about Z and moved to (100, 0, 0). The
/// assembly is in millimetres, the part in `unit`.
pub fn pair(unit: &str, representation: &str) -> String {
    let mut t = context(unit);
    t += "#8=PRODUCT_DEFINITION_CONTEXT('part definition',#9,'design');#9=APPLICATION_CONTEXT('');";
    t += "#201=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));\
          #202=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNIT_ASSIGNED_CONTEXT((#201,#3))\
          REPRESENTATION_CONTEXT('',''));";
    t += &product(300, "Block");
    t += &product(400, "Pair");
    t += &format!("#90={representation};#91=SHAPE_DEFINITION_REPRESENTATION(#304,#90);");
    t += "#92=AXIS2_PLACEMENT_3D('',#93,$,$);#93=CARTESIAN_POINT('',(0.,0.,0.));\
          #490=SHAPE_REPRESENTATION('',(#92,#494),#202);#491=SHAPE_DEFINITION_REPRESENTATION(#404,#490);\
          #494=AXIS2_PLACEMENT_3D('',#495,#496,#497);#495=CARTESIAN_POINT('',(100.,0.,0.));\
          #496=DIRECTION('',(0.,0.,1.));#497=DIRECTION('',(0.,1.,0.));";
    for (k, to) in [(0_u64, 92_u64), (1, 494)] {
        let n = 600 + k * 10;
        t += &format!(
            "#{n}=NEXT_ASSEMBLY_USAGE_OCCURRENCE('{k}','Block:{k}','',#400,#300,$);\
             #{}=PRODUCT_DEFINITION_SHAPE('','',#{n});#{}=ITEM_DEFINED_TRANSFORMATION('','',#92,#{to});\
             #{}=(REPRESENTATION_RELATIONSHIP('','',#90,#490)\
             REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION(#{})SHAPE_REPRESENTATION_RELATIONSHIP());\
             #{}=CONTEXT_DEPENDENT_SHAPE_REPRESENTATION(#{},#{});",
            n + 1,
            n + 2,
            n + 3,
            n + 2,
            n + 4,
            n + 3,
            n + 1
        );
    }
    t
}

const LISTS_THE_BOX: &str = "TESSELLATED_SHAPE_REPRESENTATION('',(#10,#92),#2)";

/// The box of the mesh #10 of `data` in the world, at each of its placements.
fn boxes(data: &str) -> Vec<[[f64; 3]; 2]> {
    let got = read(data);
    assert_eq!(got.meshes.len(), 1);
    let mesh = got.meshes[0].mesh.as_ref().unwrap();
    let tree = &got.read.products;
    tree.placements_of_mesh(10)
        .map(|p| {
            let part = &tree.parts[tree.instances[p.instance].part];
            assert_eq!((part.name.as_str(), p.representation), ("Block", 90));
            let world = p.world.placed().unwrap();
            let at: Vec<Point3> = mesh.positions.iter().map(|&q| world.apply(q)).collect();
            let ends = |pick: fn(f64, f64) -> f64, from: f64| {
                at.iter().fold([from; 3], |e, q| {
                    [pick(e[0], q.x), pick(e[1], q.y), pick(e[2], q.z)]
                })
            };
            [
                ends(f64::min, f64::INFINITY),
                ends(f64::max, f64::NEG_INFINITY),
            ]
        })
        .collect()
}

#[track_caller]
fn same_boxes(got: &[[[f64; 3]; 2]], want: &[[[f64; 3]; 2]]) {
    assert_eq!(got.len(), want.len(), "{got:?}");
    for (g, w) in got
        .iter()
        .flatten()
        .flatten()
        .zip(want.iter().flatten().flatten())
    {
        near(*g, *w, 1e-9);
    }
}

/// A mesh has no body number. Each of its places has a way of its own: in a part used twice, and
/// where the part's shape copies it twice by mapped items. One in no part has no place.
#[test]
fn each_placement_of_a_mesh_has_a_way_of_its_own() {
    let copied = "SHAPE_REPRESENTATION('',(#92,#81,#82),#2);\
                  #80=TESSELLATED_SHAPE_REPRESENTATION('',(#10,#92),#2);\
                  #83=REPRESENTATION_MAP(#92,#80);\
                  #81=MAPPED_ITEM('',#83,#92);#82=MAPPED_ITEM('',#83,#494)";
    for (shape, copies) in [
        (LISTS_THE_BOX, &[&[][..]][..]),
        (copied, &[&[81][..], &[82]]),
    ] {
        let got = read(&format!("{}{}", pair(MM, shape), box_of_faces(|_| [0.; 3])));
        let tree = &got.read.products;
        let mut ways: Vec<Occurrence> = (tree.placements_of_mesh(10))
            .map(|p| tree.mesh_occurrence(p).unwrap())
            .collect();
        ways.sort();
        let of = |by: u64| {
            copies.iter().map(move |mapped| Occurrence {
                root: 400,
                uses: vec![by],
                mapped_by: mapped.to_vec(),
            })
        };
        let want: Vec<_> = of(600).chain(of(610)).collect();
        assert_eq!(ways, want);
        assert_eq!(got.read.all_placements().count(), 0);
    }
    let got = read(&loose(MM, "#10", &box_of_faces(|_| [0.; 3])));
    assert_eq!(got.meshes.len(), 1);
    assert_eq!(got.read.products.placements_of_mesh(10).count(), 0);
}

#[test]
fn a_part_used_twice_places_its_mesh_twice() {
    let data = format!("{}{}", pair(MM, LISTS_THE_BOX), box_of_faces(|_| [0.; 3]));
    same_boxes(
        &boxes(&data),
        &[
            [[0., 0., 0.], [1., 2., 3.]],
            [[98., 0., 0.], [100., 1., 3.]],
        ],
    );
    // Read once, placed twice, and nothing left out.
    let got = read(&data);
    assert_eq!(got.meshes.len(), 1);
    assert_eq!(got.read.products.meshes_of(1).count(), 1);
    assert_eq!(got.read.products.meshes_of(2).count(), 1);
    let said = &got.read.report.warnings;
    let left: Vec<_> = said
        .iter()
        .filter(|w| !matches!(w, ImportWarning::Protocol(_)))
        .collect();
    assert_eq!(left, [&ImportWarning::OnlyMeshes { meshes: 1 }]);
}

#[test]
fn a_part_in_inches_is_placed_in_a_millimetre_assembly() {
    let data = format!("{}{}", pair(INCH, LISTS_THE_BOX), box_of_faces(|_| [0.; 3]));
    same_boxes(
        &boxes(&data),
        &[
            [[0., 0., 0.], [25.4, 50.8, 76.2]],
            [[49.2, 0., 0.], [100., 25.4, 76.2]],
        ],
    );
}

#[test]
fn a_representation_written_as_its_second_edition_subtype_or_complex_lists_its_mesh() {
    for rep in [
        "TESSELLATED_SHAPE_REPRESENTATION_WITH_ACCURACY_PARAMETERS('',(#10,#92),#2,\
         (CHORDAL_DEVIATION(0.1)))",
        "(REPRESENTATION('',(#10,#92),#2)SHAPE_REPRESENTATION()TESSELLATED_SHAPE_REPRESENTATION())",
        "SHAPE_REPRESENTATION('',(#92,#10),#2)",
    ] {
        let data = format!("{}{}", pair(MM, rep), box_of_faces(|_| [0.; 3]));
        assert_eq!(boxes(&data).len(), 2, "{rep}");
    }
}

#[test]
fn a_mesh_reached_through_two_representations_of_one_shape_is_placed_once() {
    // The part's shape is #95, which has only the axes; #90 with the mesh is the same shape.
    let data = pair(MM, LISTS_THE_BOX).replace(
        "SHAPE_DEFINITION_REPRESENTATION(#304,#90)",
        "SHAPE_DEFINITION_REPRESENTATION(#304,#95)",
    ) + "#95=SHAPE_REPRESENTATION('',(#92),#2);\
         #96=SHAPE_REPRESENTATION_RELATIONSHIP('','',#95,#90);\
         #97=TESSELLATED_SHAPE_REPRESENTATION('',(#10),#2);\
         #98=SHAPE_REPRESENTATION_RELATIONSHIP('','',#95,#97);"
        + &box_of_faces(|_| [0.; 3]);
    let got = read(&data);
    assert_eq!(got.meshes.len(), 1);
    assert_eq!(got.read.products.meshes.len(), 2, "one for each use");
}

/// The colour `name` for `item`, from the entity #`n` on.
pub fn styled(n: u64, item: u64, name: &str, rgb: &str) -> String {
    format!(
        "#{n}=STYLED_ITEM('',(#{}),#{item});#{}=PRESENTATION_STYLE_ASSIGNMENT((#{}));\
         #{}=SURFACE_STYLE_USAGE(.BOTH.,#{});#{}=SURFACE_SIDE_STYLE('',(#{}));\
         #{}=SURFACE_STYLE_FILL_AREA(#{});#{}=FILL_AREA_STYLE('',(#{}));\
         #{}=FILL_AREA_STYLE_COLOUR('',#{});#{}=COLOUR_RGB('{name}',{rgb});",
        n + 1,
        n + 1,
        n + 2,
        n + 2,
        n + 3,
        n + 3,
        n + 4,
        n + 4,
        n + 5,
        n + 5,
        n + 6,
        n + 6,
        n + 7,
        n + 7
    )
}

#[test]
fn a_mesh_has_its_colours_layers_and_visibility() {
    // The solid is steel, its face #21 red, and #22 stands for the exact face #800, which is
    // green. The solid is on two layers and hidden by an invisibility of the second.
    let data = loose(MM, "#10", &box_of_faces(|_| [0.; 3])).replace(
        "TRIANGULATED_FACE('side 2',#32,4,(),$,",
        "TRIANGULATED_FACE('side 2',#32,4,(),#800,",
    ) + &styled(700, 10, "steel", "0.2,0.4,0.6")
        + &styled(720, 21, "red", "1.,0.,0.")
        + &styled(740, 800, "green", "0.,1.,0.")
        + "#800=ADVANCED_FACE('',(),#801,.T.);#801=PLANE('',$);\
           #810=PRESENTATION_LAYER_ASSIGNMENT('Meshes','',(#10,#10));\
           #811=PRESENTATION_LAYER_ASSIGNMENT('Hidden','',(#700));\
           #812=INVISIBILITY((#811));";
    let got = only(&data);
    let name = |s: &Option<std::sync::Arc<scx_step::presentation::Style>>| {
        s.as_ref().and_then(|s| s.name.clone()).unwrap_or_default()
    };
    assert_eq!(name(&got.style), "steel");
    assert_eq!(got.style.as_ref().unwrap().colour, [0.2, 0.4, 0.6]);
    let layers: Vec<&str> = got.layers.iter().map(|l| &**l).collect();
    assert_eq!(layers, ["Meshes", "Hidden"]);
    assert!(got.invisible);
    let m = got.mesh.unwrap();
    let faces: Vec<String> = m.faces.iter().map(|f| name(&f.style)).collect();
    assert_eq!(faces, ["", "red", "green", "", "", ""]);
}

#[test]
fn a_mesh_asked_for_twice_has_its_layers_each_time() {
    let data = loose(MM, "#10", &box_of_faces(|_| [0.; 3]))
        + "#810=PRESENTATION_LAYER_ASSIGNMENT('Meshes','',(#10));";
    let ex = exchange(&data);
    let listed = scx_step::read(&ex, &ReadOptions::default()).unwrap().meshes;
    let twice = [listed[0].clone(), listed[0].clone()];
    let got = scx_step::tessellated::read(&ex, &twice, &Document::default(), &Stop::new());
    assert_eq!((got.len(), got[0].layers.len()), (2, 1));
    assert_eq!(got[0], got[1]);
}

#[test]
fn the_layers_and_the_look_are_by_id_whatever_section_they_are_in() {
    // The solid has two layers and two looks, those of the lower ids in a second section.
    let data = loose(MM, "#10", &box_of_faces(|_| [0.; 3]))
        + &styled(720, 10, "red", "1.,0.,0.")
        + "#811=PRESENTATION_LAYER_ASSIGNMENT('Second','',(#10));ENDSEC;DATA;\
           #810=PRESENTATION_LAYER_ASSIGNMENT('First','',(#10));"
        + &styled(700, 10, "steel", "0.2,0.4,0.6");
    let got = only(&data);
    let layers: Vec<&str> = got.layers.iter().map(|l| &**l).collect();
    assert_eq!(layers, ["First", "Second"]);
    let look = got.style.unwrap();
    assert_eq!(look.name.as_deref(), Some("steel"));
}

#[test]
fn a_face_listed_beside_its_solid_is_one_mesh() {
    let data = loose(MM, "#20,#10,#21", &box_of_faces(|_| [0.; 3]));
    assert_eq!(only(&data).entity, 10);
}

#[test]
fn a_face_another_representation_lists_alone_is_a_mesh_too() {
    // The part's shape is the one face; a representation of no part has the whole solid.
    let data = pair(MM, "TESSELLATED_SHAPE_REPRESENTATION('',(#20,#92),#2)")
        + "#80=TESSELLATED_SHAPE_REPRESENTATION('',(#10,#21),#2);"
        + &box_of_faces(|_| [0.; 3]);
    let got = read(&data);
    let ids: Vec<u64> = got.meshes.iter().map(|m| m.entity).collect();
    assert_eq!(ids, [10, 20]);
    let tree = &got.read.products;
    assert_eq!(tree.placements_of_mesh(20).count(), 2);
    assert_eq!(tree.placements_of_mesh(10).count(), 0);
}

/// The part `Block` alone, whose shape is `representation` (#90).
fn block(representation: &str) -> String {
    format!(
        "{}#8=PRODUCT_DEFINITION_CONTEXT('part definition',#9,'design');#9=APPLICATION_CONTEXT('');\
         {}#90={representation};#91=SHAPE_DEFINITION_REPRESENTATION(#304,#90);",
        context(MM),
        product(300, "Block")
    )
}

/// The faces #1000 on, `n` of them, of one triangle on the list #30.
fn triangles(n: u64) -> String {
    let faces = (1_000..1_000 + n)
        .map(|id| format!("#{id}=TRIANGULATED_FACE('',#30,3,(),$,(),((1,2,3)));"));
    faces.collect::<String>() + "#30=COORDINATES_LIST('',3,((0.,0.,0.),(1.,0.,0.),(0.,1.,0.)));"
}

/// The items #`from` to #`to`, the last left out, as a list's elements.
pub fn ids(from: u64, to: u64) -> String {
    let ids: Vec<String> = (from..to).map(|id| format!("#{id}")).collect();
    ids.join(",")
}

#[test]
fn a_mesh_listed_twice_takes_one_of_the_places_there_are() {
    // The part's shape is two representations of the same 5,001 meshes, the last of them in the
    // second only: 10,001 listings of 5,001 placements, of 10,000 there may be.
    let data = block(&format!(
        "TESSELLATED_SHAPE_REPRESENTATION('',({}),#2)",
        ids(1_000, 6_000)
    )) + &format!(
        "#95=TESSELLATED_SHAPE_REPRESENTATION('',({}),#2);\
         #96=SHAPE_REPRESENTATION_RELATIONSHIP('','',#90,#95);",
        ids(1_000, 6_001)
    ) + &triangles(5_001);
    let got = read(&data);
    let tree = &got.read.products;
    assert_eq!(tree.meshes.len(), 5_001);
    assert_eq!(tree.placements_of_mesh(6_000).count(), 1);
    let said = &got.read.report.warnings;
    let left = |w: &ImportWarning| matches!(w, ImportWarning::MeshesLeftOut { .. });
    assert!(!said.iter().any(left), "{said:?}");
}

#[test]
fn a_mesh_is_read_in_the_first_representation_by_id_whatever_section_it_is_in() {
    // #90 comes first in the file and names no units; #80, in a second section, is in inches.
    let data = context(INCH)
        + "#90=TESSELLATED_SHAPE_REPRESENTATION('',(#10),#91);\
           #91=(GEOMETRIC_REPRESENTATION_CONTEXT(3)REPRESENTATION_CONTEXT('',''));"
        + &box_of_faces(|_| [0.; 3])
        + "ENDSEC;DATA;#80=TESSELLATED_SHAPE_REPRESENTATION('',(#10),#2);";
    let got = only(&data);
    assert_eq!(got.representation, 80);
    near(volume(&got.mesh.unwrap()), 98_322.384, 1e-6);
}

#[test]
fn a_face_beside_its_solid_is_no_mesh_however_often_both_are_listed() {
    // A solid of 2,000 faces beside the first of them in 1,001 representations.
    let mut data = context(MM)
        + &format!("#10=TESSELLATED_SOLID('',({}),$);", ids(1_000, 3_000))
        + &triangles(2_000);
    for id in 5_000..6_001 {
        data += &format!("#{id}=TESSELLATED_SHAPE_REPRESENTATION('',(#1000,#10),#2);");
    }
    assert_eq!(only(&data).entity, 10);
}

#[test]
fn a_face_beside_one_of_many_solids_that_have_it_is_no_mesh() {
    // One face of 1,500 solids, beside the last of them in 1,500 representations, and alone in
    // none; then alone in one more.
    let mut data = context(MM) + &triangles(1);
    for id in 2_000..3_500 {
        data += &format!("#{id}=TESSELLATED_SOLID('',(#1000),$);");
    }
    for id in 4_000..5_500 {
        data += &format!("#{id}=TESSELLATED_SHAPE_REPRESENTATION('',(#1000,#3499),#2);");
    }
    data += &format!(
        "#6000=TESSELLATED_SHAPE_REPRESENTATION('',({}),#2);",
        ids(2_000, 3_500)
    );
    let entities =
        |data: &str| -> Vec<u64> { read(data).meshes.iter().map(|m| m.entity).collect() };
    let solids: Vec<u64> = (2_000..3_500).collect();
    assert_eq!(entities(&data), solids);
    let alone = data + "#6001=TESSELLATED_SHAPE_REPRESENTATION('',(#1000),#2);";
    assert_eq!(entities(&alone)[0], 1_000);
}

#[test]
fn a_representation_that_is_invisible_hides_its_meshes_however_it_is_written() {
    for rep in [
        "TESSELLATED_SHAPE_REPRESENTATION('',(#10,#92),#2)",
        "TESSELLATED_SHAPE_REPRESENTATION_WITH_ACCURACY_PARAMETERS('',(#10,#92),#2,\
         (CHORDAL_DEVIATION(0.1)))",
        "(REPRESENTATION('',(#10,#92),#2)SHAPE_REPRESENTATION()TESSELLATED_SHAPE_REPRESENTATION())",
    ] {
        let data = pair(MM, rep) + &box_of_faces(|_| [0.; 3]);
        assert!(!only(&data).invisible, "{rep}");
        assert!(
            only(&(data + "#800=INVISIBILITY((#90));")).invisible,
            "{rep}"
        );
    }
}

#[test]
fn a_face_beside_a_solid_that_does_not_have_it_is_a_mesh_after_many_look_ups() {
    // Two faces of 1,500 solids: #1000 beside the last of them in 1,500 representations, and
    // then #1001 beside the solid #11 alone, which has another face.
    let mut data = context(MM) + &triangles(3);
    for id in 2_000..3_500 {
        data += &format!("#{id}=TESSELLATED_SOLID('',(#1000,#1001),$);");
    }
    for id in 4_000..5_500 {
        data += &format!("#{id}=TESSELLATED_SHAPE_REPRESENTATION('',(#1000,#3499),#2);");
    }
    data += &format!(
        "#6000=TESSELLATED_SHAPE_REPRESENTATION('',({}),#2);\
         #6001=TESSELLATED_SHAPE_REPRESENTATION('',(#1001,#11),#2);\
         #6002=TESSELLATED_SHAPE_REPRESENTATION('',(#1002,#11),#2);\
         #11=TESSELLATED_SOLID('',(#1002),$);",
        ids(2_000, 3_500)
    );
    let got = read(&data);
    let first = got.meshes.iter().map(|m| (m.entity, m.representation));
    let first: Vec<_> = first.take(3).collect();
    assert_eq!(first, [(11, 6_001), (1_001, 6_001), (2_000, 6_000)]);
}

#[test]
fn a_file_with_too_many_faces_to_look_through_leaves_none_out_and_says_so() {
    // The faces #1000 on, all of them of each of the solids #3000 on, stand beside the solids
    // #5000 on, which have another. Finding that no one has them takes 1,000,000 look-ups for
    // each representation.
    let shared = ids(1_000, 2_000);
    let mut data = context(MM) + &triangles(1_001);
    for id in 3_000..4_000 {
        data += &format!("#{id}=TESSELLATED_SOLID('',({shared}),$);");
    }
    for id in 5_000..6_000 {
        data += &format!("#{id}=TESSELLATED_SOLID('',(#2000),$);");
    }
    let (some, others) = (ids(3_000, 4_000), ids(5_000, 6_000));
    data += &format!(
        "#7000=TESSELLATED_SHAPE_REPRESENTATION('',({some}),#2);\
         #7001=TESSELLATED_SHAPE_REPRESENTATION('',(#2000),#2);"
    );
    for (reps, short) in [(2, false), (3, true)] {
        let mut data = data.clone();
        for id in 8_000..8_000 + reps {
            data += &format!("#{id}=TESSELLATED_SHAPE_REPRESENTATION('',({shared},{others}),#2);");
        }
        let got = scx_step::read(&exchange(&data), &ReadOptions::default()).unwrap();
        assert_eq!(got.meshes.len(), 3_001);
        let limit = 2_000_000;
        let said = &got.report.warnings;
        let says = said.contains(&ImportWarning::FacesNotCompared { limit });
        assert_eq!(says, short, "{reps}: {said:?}");
        // Any of the parts may have a face beside its solid then.
        assert_eq!(got.products.meshes_cut, short.then_some(0));
    }
}

/// The parts `Block` and `Side`, whose shapes are the representations of `items` (#90) and of
/// `others` (#95).
pub fn two_parts(items: &str, others: &str) -> String {
    let lists = |items| format!("TESSELLATED_SHAPE_REPRESENTATION('',({items}),#2)");
    block(&lists(items))
        + &product(400, "Side")
        + &format!(
            "#95={};#96=SHAPE_DEFINITION_REPRESENTATION(#404,#95);",
            lists(others)
        )
        + "#92=AXIS2_PLACEMENT_3D('',#93,$,$);#93=CARTESIAN_POINT('',(0.,0.,0.));"
        + &box_of_faces(|_| [0.; 3])
}

/// The mesh of each placement in `data` and the representation that lists it there.
pub fn placements(data: &str) -> Vec<(u64, u64)> {
    let tree = read(data).read.products;
    let placed = tree.meshes.iter();
    placed.map(|p| (p.mesh, p.representation)).collect()
}

#[test]
fn a_face_is_placed_where_it_is_alone_and_not_beside_its_solid() {
    // The face #20 is the part `Side`, and stands beside its solid in `Block`.
    let data = two_parts("#20,#10,#92", "#20,#92");
    assert_eq!(placements(&data), [(10, 90), (20, 95)]);
}

#[test]
fn a_face_is_not_placed_with_its_solid_from_another_representation_of_the_shape() {
    // `Block` has the solid in #90 and the face in #97, related to it as the same shape.
    let data = two_parts("#10,#92", "#21,#92")
        + "#97=TESSELLATED_SHAPE_REPRESENTATION('',(#20,#92),#2);\
           #98=SHAPE_REPRESENTATION_RELATIONSHIP('','',#90,#97);";
    assert_eq!(placements(&data), [(10, 90), (21, 95)]);
}

#[test]
fn a_face_beside_its_solid_is_placed_with_it_where_that_does_not_read() {
    // The faces #21 to #25 read; the solid does not, for its face #20.
    let good = two_parts("#10,#21,#92", "#21,#92");
    assert_eq!(placements(&good), [(10, 90), (21, 95)]);
    let bad = good.replacen("(1,3,4)", "(1,3,9)", 1);
    assert_eq!(placements(&bad), [(10, 90), (21, 90), (21, 95)]);
}

#[test]
fn a_face_beside_its_solid_is_placed_with_it_where_the_points_do_not_suffice_for_that() {
    // The solid #10 has six lists of four points and the set #11 one of ten besides. The mesh
    // before them takes all but `left` of the points of the file.
    let read_with = |left: usize| {
        let points = |n| vec!["(0. ,0. ,1. )"; n].join(" , ");
        let n = 1_000_000 - left;
        let data = two_parts("#20,#21,#7,#10,#11,#92", "#21,#92")
            + &format!(
                "#7=TESSELLATED_POINT_SET('',#6,(1));#6=COORDINATES_LIST('',{n},({}));\
                 #11=TESSELLATED_GEOMETRIC_SET('',(#10,#12));\
                 #12=TESSELLATED_POINT_SET('',#13,(1));#13=COORDINATES_LIST('',10,({}));",
                points(n),
                points(10)
            );
        let got = read(&data);
        let meshes = got.meshes.iter().map(|m| (m.entity, m.mesh.is_ok()));
        let placed = got.read.products.meshes.iter();
        let placed = placed.map(|p| (p.mesh, p.representation));
        let listed: Vec<u64> = got.read.meshes.iter().map(|m| m.entity).collect();
        let meshes: Vec<_> = meshes.collect();
        assert_eq!(listed, meshes.iter().map(|m| m.0).collect::<Vec<_>>());
        (meshes, placed.collect::<Vec<_>>())
    };
    // The set and the face of the other part, whose list is read by then.
    let (meshes, placed) = read_with(34);
    assert_eq!(meshes, [(7, true), (11, true), (21, true)]);
    assert_eq!(placed, [(7, 90), (11, 90), (21, 95)]);
    // The set is refused; the solid in it has the faces, and is read once.
    let (meshes, placed) = read_with(28);
    assert_eq!(meshes, [(7, true), (10, true), (11, false), (21, true)]);
    assert_eq!(placed, [(7, 90), (10, 90), (11, 90), (21, 95)]);
    // So is the solid, and the faces are left.
    let (meshes, placed) = read_with(8);
    let faces = [(20, true), (21, true)];
    assert_eq!(meshes[..3], [(7, true), (10, false), (11, false)]);
    assert_eq!(meshes[3..], faces);
    let block = [(20, 90), (21, 90), (7, 90), (10, 90), (11, 90)];
    assert_eq!(placed[..5], block);
    assert_eq!(placed[5..], [(21, 95)]);
}

#[test]
fn a_face_beside_a_drawn_set_that_has_it_is_a_mesh() {
    // The set #50 is a drawn annotation, which is no mesh, so it takes the place of nothing.
    let drawn = "#50=(GEOMETRIC_REPRESENTATION_ITEM()REPRESENTATION_ITEM('')STYLED_ITEM((),#50)\
                 STYLED_TESSELLATED_ITEM_WITH_COLOURS()TESSELLATED_GEOMETRIC_SET((#21))\
                 TESSELLATED_ITEM());";
    let data = two_parts("#50,#21,#92", "#22,#92") + drawn;
    assert_eq!(placements(&data), [(21, 90), (22, 95)]);
    // Nor where a set that is a mesh of another part has it.
    let data =
        two_parts("#50,#21,#92", "#51,#92") + drawn + "#51=TESSELLATED_GEOMETRIC_SET('',(#50));";
    assert_eq!(placements(&data), [(21, 90), (51, 95)]);
}

#[test]
fn a_face_is_not_placed_beside_its_solid_where_both_are_mapped() {
    let data = two_parts("#99,#92", "#20,#92")
        + "#97=TESSELLATED_SHAPE_REPRESENTATION('',(#20,#10,#92),#2);\
           #98=REPRESENTATION_MAP(#92,#97);#99=MAPPED_ITEM('',#98,#92);";
    assert_eq!(placements(&data), [(10, 97), (20, 95)]);
}

/// `n` uses of the exact body #50 mapped into one representation, as items from #10000 on.
pub fn mapped_bodies(n: u64) -> String {
    let mut data = String::from(
        "#50=MANIFOLD_SOLID_BREP('',#51);#51=CLOSED_SHELL('',());\
         #52=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#50,#92),#2);#53=REPRESENTATION_MAP(#92,#52);",
    );
    for id in 10_000..10_000 + n {
        data += &format!("#{id}=MAPPED_ITEM('',#53,#92);");
    }
    data
}

#[test]
fn the_limit_of_bodies_leaves_the_meshes_placed() {
    // 10,001 bodies and then the solid #10 in one part, and the face #20 in the next.
    let data = two_parts(&(ids(10_000, 20_001) + ",#10,#92"), "#20,#92") + &mapped_bodies(10_001);
    let got = read(&data).read;
    assert_eq!(got.products.placed.len(), 10_000);
    let left = |w: &&ImportWarning| {
        matches!(
            w,
            ImportWarning::BodiesLeftOut { .. } | ImportWarning::MeshesLeftOut { .. }
        )
    };
    let said: Vec<_> = got.report.warnings.iter().filter(left).collect();
    assert_eq!(said, [&ImportWarning::BodiesLeftOut { limit: 10_000 }]);
    assert_eq!(placements(&data), [(10, 90), (20, 95)]);
}

#[test]
fn a_body_listed_twice_takes_one_of_the_places_there_are() {
    // 5,001 bodies, each in both of the two representations of the shape.
    let solids: String = (1_000..6_001)
        .map(|id| format!("#{id}=MANIFOLD_SOLID_BREP('',#51);"))
        .collect();
    let lists = |id| {
        format!(
            "#{id}=ADVANCED_BREP_SHAPE_REPRESENTATION('',({}),#2);",
            ids(1_000, 6_001)
        )
    };
    let data = block("SHAPE_REPRESENTATION('',(#92),#2)")
        + "#92=AXIS2_PLACEMENT_3D('',#93,$,$);#93=CARTESIAN_POINT('',(0.,0.,0.));\
           #51=CLOSED_SHELL('',());#97=SHAPE_REPRESENTATION_RELATIONSHIP('','',#90,#95);\
           #98=SHAPE_REPRESENTATION_RELATIONSHIP('','',#90,#96);"
        + &lists(95)
        + &lists(96)
        + &solids;
    let got = read(&data).read;
    assert_eq!(got.products.placed.len(), 5_001);
    let left = |w: &ImportWarning| matches!(w, ImportWarning::BodiesLeftOut { .. });
    assert!(!got.report.warnings.iter().any(left));
}

#[test]
fn a_part_of_many_bodies_used_many_times_is_walked_to_a_limit_and_says_so() {
    // The parts #400, #420, ... each use the next one twice: 100,000 instances, all of one
    // shape, a mesh and then 2,000 bodies. The mesh is placed until 10,000,000 items are met.
    let bodies: String = (10_000..12_000)
        .map(|id| format!("#{id}=MANIFOLD_SOLID_BREP('',#51);"))
        .collect();
    let mut data = block(&format!(
        "TESSELLATED_SHAPE_REPRESENTATION('',(#10,#10,{}),#2)",
        ids(10_000, 12_000)
    )) + &box_of_faces(|_| [0.; 3])
        + "#51=CLOSED_SHELL('',());"
        + &bodies;
    for part in (400..740).step_by(20) {
        data += &product(part, "Side");
        data += &format!(
            "#{}=SHAPE_DEFINITION_REPRESENTATION(#{},#90);",
            part + 8,
            part + 4
        );
    }
    for part in (400..720).step_by(20) {
        for uses in [part + 9, part + 10] {
            data += &format!(
                "#{uses}=NEXT_ASSEMBLY_USAGE_OCCURRENCE('','','',#{part},#{},$);",
                part + 20
            );
        }
    }
    let got = scx_step::read(&exchange(&data), &ReadOptions::default()).unwrap();
    assert_eq!(got.products.instances.len(), 100_000);
    assert_eq!(got.products.placed.len(), 10_000);
    assert_eq!(got.products.meshes.len(), 10_000_000_usize.div_ceil(2_001));
    // The limit is met among the bodies of the instance whose mesh is the last.
    let last = got.products.meshes.last().map(|m| m.instance);
    assert_eq!(got.products.meshes_cut, last);
    let said: Vec<_> = got
        .report
        .warnings
        .iter()
        .map(ToString::to_string)
        .collect();
    for left in [
        "more than 10000 bodies: the rest are left out",
        "assembly: some components were left out: #90: expands to more than 10000000 instances",
    ] {
        assert!(said.iter().any(|w| w == left), "{said:?}");
    }
}

/// The box, red in just the given context.
fn red_in(rep: u64) -> String {
    pair(MM, LISTS_THE_BOX)
        + &box_of_faces(|_| [0.; 3])
        + &styled(700, 10, "red", "1.,0.,0.").replace(
            "PRESENTATION_STYLE_ASSIGNMENT((#702))",
            &format!("PRESENTATION_STYLE_BY_CONTEXT((#702),#{rep})"),
        )
}

/// Only the second use of the box is red. A layer naming that styled item
/// names the mesh, but hiding it must leave the first use alone.
#[test]
fn a_layer_keeps_the_mesh_and_hides_only_its_styled_placement() {
    let data = red_in(614) + "#810=PRESENTATION_LAYER_ASSIGNMENT('Second','',(#700));";
    for hidden in [700, 810] {
        let got = read(&format!("{data}#811=INVISIBILITY((#{hidden}));"));
        let mesh = &got.meshes[0];
        assert_eq!(mesh.layers.len(), 1);
        assert_eq!(&*mesh.layers[0], "Second");
        assert!(mesh.style.is_none());
        assert!(!mesh.invisible);
        let look = &got.presentation;
        assert_eq!(look.layers[0].items, [10]);
        assert!(look.unresolved.is_empty());
        assert!(look.style_at(&[600], 10).is_none());
        assert!(!look.hidden_at(&[600], 10));
        assert_eq!(look.style_at(&[610], 10).unwrap().colour, [1., 0., 0.]);
        assert!(look.hidden_at(&[610], 10));
    }
    // A later colour on the same path does not undo the layer's hide.
    let blue = styled(720, 10, "blue", "0.,0.,1.").replace(
        "STYLED_ITEM('',(#721),#10)",
        "CONTEXT_DEPENDENT_OVER_RIDING_STYLED_ITEM('',(#721),#10,#700,(#613))",
    );
    let look = read(&(data + "#811=INVISIBILITY((#810));" + &blue)).presentation;
    assert_eq!(look.style_at(&[610], 10).unwrap().colour, [0., 0., 1.]);
    assert!(look.hidden_at(&[610], 10));
    assert!(!look.hidden_at(&[600], 10));
}

/// A representation of a usage lists the very same mesh as the part's own.
/// A second usage claiming it makes the path ambiguous, never a shared style.
#[test]
fn a_usage_context_wins_over_membership_even_when_ambiguous() {
    let own = read(&red_in(90)).presentation;
    assert!(own.unresolved.is_empty());
    assert!(own.occurrences.is_empty());
    assert_eq!(own.styles[&10].colour, [1., 0., 0.]);

    let usage = red_in(820)
        + "#820=TESSELLATED_SHAPE_REPRESENTATION('',(#10),#2);\
        #821=SHAPE_DEFINITION_REPRESENTATION(#611,#820);";
    let placed = read(&usage).presentation;
    assert!(placed.styles.is_empty());
    assert!(placed.style_at(&[600], 10).is_none());
    assert_eq!(placed.style_at(&[610], 10).unwrap().colour, [1., 0., 0.]);

    let ambiguous = usage + "#822=SHAPE_DEFINITION_REPRESENTATION(#601,#820);";
    for (text, rep) in [(ambiguous, 820), (red_in(490), 490)] {
        let look = read(&text).presentation;
        assert_eq!(look.unresolved[&700], [rep]);
        assert!(look.styles.is_empty());
        assert!(look.occurrences.is_empty());
    }
}

#[test]
fn hiding_a_presentation_respects_the_scope_of_each_styled_item() {
    for (context, shared) in [(90, true), (614, false)] {
        let data = red_in(context)
            + "#810=MECHANICAL_DESIGN_GEOMETRIC_PRESENTATION_REPRESENTATION('',(#700),#2);\
               #811=INVISIBILITY((#810));";
        let got = read(&data);
        let look = &got.presentation;
        assert!(!look.invisible.contains(&700));
        assert_eq!(look.invisible.contains(&10), shared);
        assert_eq!(got.meshes[0].invisible, shared);
        assert_eq!(look.hidden_at(&[600], 10), shared);
        assert!(look.hidden_at(&[610], 10));
    }
}

#[test]
fn a_triangulated_face_can_be_painted_on_one_use_of_its_solid_or_shell() {
    for container in ["TESSELLATED_SOLID", "TESSELLATED_SHELL"] {
        let data = red_in(614)
            .replace("TESSELLATED_SOLID", container)
            .replace("STYLED_ITEM('',(#701),#10)", "STYLED_ITEM('',(#701),#21)")
            + "#810=CONTEXT_DEPENDENT_INVISIBILITY((#700),#614);";
        let look = read(&data).presentation;
        assert!(look.styles.is_empty());
        assert!(look.unresolved.is_empty());
        assert!(look.style_at(&[600], 21).is_none());
        assert!(!look.hidden_at(&[600], 21));
        assert_eq!(look.style_at(&[610], 21).unwrap().colour, [1., 0., 0.]);
        assert!(look.hidden_at(&[610], 21));
        assert!(!look.hidden_at(&[610], 10));
        assert!(look.style_at(&[610], 22).is_none());
    }
}

#[test]
fn a_definition_and_a_placement_can_share_one_styled_item_in_either_order() {
    let blue = styled(710, 10, "blue", "0.,0.,1.")
        .replace("#710=STYLED_ITEM('',(#711),#10);", "")
        .replace(
            "PRESENTATION_STYLE_ASSIGNMENT((#712))",
            "PRESENTATION_STYLE_BY_CONTEXT((#712),#90)",
        );
    for list in ["#701,#711", "#711,#701"] {
        let data = red_in(614).replace("(#701)", &format!("({list})")) + &blue;
        let look = read(&data).presentation;
        assert!(look.unresolved.is_empty());
        assert_eq!(look.styles[&10].colour, [0., 0., 1.]);
        assert_eq!(look.style_at(&[600], 10).unwrap().colour, [0., 0., 1.]);
        assert_eq!(look.style_at(&[610], 10).unwrap().colour, [1., 0., 0.]);
    }
}

/// The two sets share the box and refer back to one another. A reference
/// from the box to exact geometry is a link, never another mesh child.
#[test]
fn cyclic_mesh_sets_do_not_pass_a_style_to_an_unrelated_item() {
    use scx_step::presentation::presentation;

    let data = red_in(614)
        .replace(
            LISTS_THE_BOX,
            "TESSELLATED_SHAPE_REPRESENTATION('',(#820,#92),#2)",
        )
        .replace("#25),$)", "#25),#822)")
        + "#820=TESSELLATED_GEOMETRIC_SET('',(#821,#10));\
           #821=TESSELLATED_GEOMETRIC_SET('',(#820,#10));\
           #822=MANIFOLD_SOLID_BREP('other',#823);#823=CLOSED_SHELL('',());";
    let at = |item| {
        presentation(&exchange(&data.replace(
            "STYLED_ITEM('',(#701),#10)",
            &format!("STYLED_ITEM('',(#701),#{item})"),
        )))
    };
    assert!(at(21).style_at(&[610], 21).is_some());
    let other = at(822);
    assert_eq!(other.unresolved[&700], [614]);
    assert!(other.styles.is_empty());
    assert!(other.occurrences.is_empty());
}

/// The lightweight reader has no presentation field. Keep the records for
/// a caller that can map the mesh and the occurrence when saving a net.
#[test]
fn a_mesh_override_remains_available_to_the_unused_record_writer() {
    use scx_step::nets::{self, Anchor, Limits, UseRecord};

    let data = red_in(610) + "#810=CONTEXT_DEPENDENT_INVISIBILITY((#700),#610);";
    let ex = exchange(&data);
    let opts = ReadOptions::default();
    let look = read(&data).presentation;
    assert!(look.hidden_at(&[610], 10));
    assert_eq!(look.style_at(&[610], 10).unwrap().colour, [1., 0., 0.]);
    let report = scx_step::read(&ex, &opts).unwrap().report;
    assert!(
        report
            .warnings
            .iter()
            .any(|w| matches!(w, ImportWarning::Unused { first: 810, .. }))
    );
    let kept = nets::read(&ex, &opts, &Limits::default()).unwrap();
    assert!(kept.left_out().is_empty());
    let net = kept
        .iter()
        .find(|net| net.records().contains(&810))
        .unwrap();
    assert!(net.records().contains(&700));
    assert!(net.records().contains(&701));
    assert_eq!(kept.anchor(10), Some(Anchor::Mesh(10)));
    assert_eq!(
        kept.anchor(610),
        Some(Anchor::Occurrence {
            usage: 610,
            record: UseRecord::Usage
        })
    );
}
