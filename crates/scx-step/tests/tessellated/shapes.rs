// Written for solidcorex. Apache-2.0.
//! A part's exact shape with alternatives beside it (CAx-IF Recommended Practices for
//! Alternative Shapes 1.0, section 5).

use core::f64::consts::PI;

use scx_brep::op::Scratch;
use scx_mass::{RelAccuracy, volume as body_volume};
use scx_num::budget::{Budget, Stop};
use scx_step::{Import, ImportWarning, PlacedBody};

use crate::fixture::*;
use crate::placed::{ids, mapped_bodies, pair, placements, two_parts};

/// The cylinder #1000 of diameter 20 and height 30 at the origin: its wall between the two
/// rims, closed along a seam, and its two ends.
const CYLINDER: &str = "#1001=CARTESIAN_POINT('',(0.,0.,0.));#1002=DIRECTION('',(0.,0.,1.));\
    #1003=DIRECTION('',(1.,0.,0.));#1004=AXIS2_PLACEMENT_3D('',#1001,#1002,#1003);\
    #1005=CYLINDRICAL_SURFACE('',#1004,10.);#1006=CARTESIAN_POINT('',(0.,0.,30.));\
    #1007=AXIS2_PLACEMENT_3D('',#1006,#1002,#1003);#1008=CIRCLE('',#1004,10.);\
    #1009=CIRCLE('',#1007,10.);#1010=CARTESIAN_POINT('',(10.,0.,0.));\
    #1011=CARTESIAN_POINT('',(10.,0.,30.));#1012=VERTEX_POINT('',#1010);\
    #1013=VERTEX_POINT('',#1011);#1014=VECTOR('',#1002,1.);#1015=LINE('',#1010,#1014);\
    #1016=EDGE_CURVE('',#1012,#1012,#1008,.T.);#1017=EDGE_CURVE('',#1013,#1013,#1009,.T.);\
    #1018=EDGE_CURVE('',#1012,#1013,#1015,.T.);#1019=ORIENTED_EDGE('',*,*,#1016,.T.);\
    #1020=ORIENTED_EDGE('',*,*,#1018,.T.);#1021=ORIENTED_EDGE('',*,*,#1017,.F.);\
    #1022=ORIENTED_EDGE('',*,*,#1018,.F.);#1023=EDGE_LOOP('',(#1019,#1020,#1021,#1022));\
    #1024=FACE_OUTER_BOUND('',#1023,.T.);#1025=ADVANCED_FACE('',(#1024),#1005,.T.);\
    #1026=PLANE('',#1004);#1027=PLANE('',#1007);#1028=ORIENTED_EDGE('',*,*,#1016,.F.);\
    #1029=ORIENTED_EDGE('',*,*,#1017,.T.);#1030=EDGE_LOOP('',(#1028));\
    #1031=EDGE_LOOP('',(#1029));#1032=FACE_OUTER_BOUND('',#1030,.T.);\
    #1033=FACE_OUTER_BOUND('',#1031,.T.);#1034=ADVANCED_FACE('',(#1032),#1026,.F.);\
    #1035=ADVANCED_FACE('',(#1033),#1027,.T.);#1036=CLOSED_SHELL('',(#1025,#1034,#1035));\
    #1000=MANIFOLD_SOLID_BREP('Peg',#1036);";

/// The mesh #10 of the same cylinder with a hexagon for its rims, tied to #1000: two fans and
/// a strip of one list.
const HEXAGON: &str = "#10=TESSELLATED_SOLID('Peg',(#20,#21,#22),#1000);\
    #20=COMPLEX_TRIANGULATED_FACE('',#30,12,(),#1025,(),((7,1,8,2,9,3,10,4,11,5,12,6,7,1)),());\
    #21=COMPLEX_TRIANGULATED_FACE('',#30,6,(),#1034,(6,5,4,3,2,1),(),((1,2,3,4,5,6)));\
    #22=COMPLEX_TRIANGULATED_FACE('',#30,6,(),#1035,(7,8,9,10,11,12),(),((1,2,3,4,5,6)));\
    #30=COORDINATES_LIST('',12,((10.,0.,0.),(5.,8.660254037844386,0.),(-5.,8.660254037844386,0.),\
    (-10.,0.,0.),(-5.,-8.660254037844386,0.),(5.,-8.660254037844386,0.),(10.,0.,30.),\
    (5.,8.660254037844386,30.),(-5.,8.660254037844386,30.),(-10.,0.,30.),\
    (-5.,-8.660254037844386,30.),(5.,-8.660254037844386,30.)));";

const EXACT: &str = "ADVANCED_BREP_SHAPE_REPRESENTATION('Peg',(#92,#1000),#2)";
/// The mesh as a shape `LOD_1` of the part of its own.
const COARSE: &str = "#80=TESSELLATED_SHAPE_REPRESENTATION('LOD_1',(#10),#2);\
    #81=SHAPE_DEFINITION_REPRESENTATION(#304,#80);";
/// The mark that makes that an alternative.
const MARK: &str = "#82=NAME_ATTRIBUTE('alternative shape representation',#81);";

/// The peg used twice, its exact shape #90 and what `more` adds.
fn peg(more: &str) -> Import {
    read(&format!("{}{CYLINDER}{HEXAGON}{more}", pair(MM, EXACT)))
}

/// Each placed body's volume, by its entity.
fn volumes(got: &Import, of: &[PlacedBody]) -> Vec<f64> {
    of.iter()
        .map(|p| {
            assert!(p.world.placed().is_some());
            let built = got.built.iter().find(|b| b.entity == p.body).unwrap();
            let v = body_volume(
                &built.body,
                RelAccuracy::new(1e-9).unwrap(),
                &mut Scratch::default(),
                &mut Budget::unlimited(),
                &Stop::new(),
            );
            v.unwrap().value
        })
        .collect()
}

/// The representation, name and mark of each shape of the part `Block`.
fn shapes(got: &Import) -> Vec<(u64, &str, bool)> {
    let tree = &got.read.products;
    let part = tree.parts.iter().position(|p| p.name == "Block").unwrap();
    assert!(tree.shapes.iter().all(|s| s.part == part));
    tree.shapes_of(part)
        .map(|s| (s.representation, &*s.name, s.alternative))
        .collect()
}

#[test]
fn a_mesh_marked_an_alternative_is_placed_beside_the_exact_body() {
    let got = peg(&format!("{COARSE}{MARK}"));
    let tree = &got.read.products;
    // Two pegs of 3000 pi, and nothing counted twice.
    let v = volumes(&got, &tree.placed);
    assert_eq!(v.len(), 2);
    for v in v {
        near(v, 3_000.0 * PI, 1e-5);
    }
    assert!(tree.alternatives.is_empty());
    assert_eq!(tree.meshes.len(), 2);
    assert_eq!(shapes(&got), [(90, "Peg", false), (80, "LOD_1", true)]);
    for (body, mesh) in tree.placed.iter().zip(&tree.meshes) {
        assert_eq!((body.instance, body.world), (mesh.instance, mesh.world));
        assert_eq!(tree.shapes[body.shape].representation, 90);
        assert_eq!(&*tree.shapes[mesh.shape].name, "LOD_1");
        assert!(tree.shapes[mesh.shape].alternative);
    }
    let mesh = &got.meshes[0];
    assert_eq!(mesh.link, Some(1_000));
    let m = mesh.mesh.as_ref().unwrap();
    assert_eq!((m.triangles.len(), m.closed.clone()), (20, Ok(())));
    // A hexagon of radius 10 is 150 sqrt 3.
    near(volume(m), 30.0 * 150.0 * 3f64.sqrt(), 1e-9);
}

#[test]
fn a_mesh_of_the_main_shape_is_no_alternative() {
    // The same shape written twice: by a relationship, by a second definition without a mark,
    // and in the exact body's own representation.
    let related = "#80=TESSELLATED_SHAPE_REPRESENTATION('',(#10),#2);\
        #81=SHAPE_REPRESENTATION_RELATIONSHIP('','',#90,#80);";
    for (more, want) in [
        (related, vec![(90, "Peg", false), (80, "Peg", false)]),
        (COARSE, vec![(90, "Peg", false), (80, "LOD_1", false)]),
    ] {
        // `shapes` gives them by the representation's place in the file.
        let got = peg(more);
        let mut shapes = shapes(&got);
        shapes.sort_unstable_by_key(|s| core::cmp::Reverse(s.0));
        assert_eq!(shapes, want);
        let tree = &got.read.products;
        assert_eq!((tree.placed.len(), tree.meshes.len()), (2, 2));
        assert!(tree.alternatives.is_empty());
    }
}

#[test]
fn an_exact_alternative_is_kept_apart_from_the_placed_bodies() {
    // The alternative has a copy of the body, and the body itself, which is the main shape's
    // too. It has both, as the part is one shape or the other.
    let copy = CYLINDER.replace(
        "#1000=MANIFOLD_SOLID_BREP('Peg'",
        "#1100=MANIFOLD_SOLID_BREP('Copy'",
    );
    let copy = &copy[copy.find("#1100").unwrap()..];
    let more = format!(
        "{copy}#80=ADVANCED_BREP_SHAPE_REPRESENTATION('Simplified',(#1100,#1000),#2);\
         #81=SHAPE_DEFINITION_REPRESENTATION(#304,#80);{MARK}"
    );
    let got = peg(&more);
    let tree = &got.read.products;
    let bodies = |of: &[PlacedBody]| of.iter().map(|p| p.body).collect::<Vec<_>>();
    assert_eq!(bodies(&tree.placed), [1_000, 1_000]);
    assert_eq!(bodies(&tree.alternatives), [1_100, 1_000, 1_100, 1_000]);
    near(volumes(&got, &tree.alternatives)[2], 3_000.0 * PI, 1e-5);
    let shape = &tree.shapes[tree.alternatives[0].shape];
    assert_eq!((&*shape.name, shape.alternative), ("Simplified", true));
    assert_eq!(said(&got), [4]);
}

#[test]
fn a_mesh_of_the_main_shape_and_an_alternative_is_in_both() {
    // #90 has the exact body and its mesh, `LOD_1` the mesh alone, and `LOD_2` one face of it.
    let exact = "TESSELLATED_SHAPE_REPRESENTATION('Peg',(#92,#1000,#10,#20),#2)";
    let more = "#83=TESSELLATED_SHAPE_REPRESENTATION('LOD_2',(#20),#2);\
        #84=SHAPE_DEFINITION_REPRESENTATION(#304,#83);\
        #85=NAME_ATTRIBUTE('alternative shape representation',#84);";
    let data = format!("{}{CYLINDER}{HEXAGON}{COARSE}{MARK}{more}", pair(MM, exact));
    let got = read(&data);
    let tree = &got.read.products;
    let placed = tree.meshes_of(1).map(|p| (p.mesh, p.representation));
    assert_eq!(placed.collect::<Vec<_>>(), [(10, 90), (10, 80), (20, 83)]);
    assert_eq!((tree.placed.len(), tree.meshes.len()), (2, 6));
    let want = [(90, "Peg", false), (80, "LOD_1", true), (83, "LOD_2", true)];
    assert_eq!(shapes(&got), want);
}

#[test]
fn a_part_of_alternatives_only_has_the_first_with_a_body_as_its_main_shape() {
    // Not #81, the mesh, though its definition is before #91, the exact body.
    let both = format!("{COARSE}{MARK}#83=NAME_ATTRIBUTE('Alternative Shape Representation',#91);");
    let got = peg(&both);
    assert_eq!(shapes(&got), [(90, "Peg", false), (80, "LOD_1", true)]);
    let tree = &got.read.products;
    assert_eq!((tree.placed.len(), tree.alternatives.len()), (2, 0));
}

/// `peg` with an exact shape #80 beside the main shape #90, marked an alternative, and what
/// `main` lists in that one.
fn beside(main: &str, more: &str) -> Import {
    let main = format!("SHAPE_REPRESENTATION('Peg',({main}),#2)");
    read(&format!(
        "{}{CYLINDER}{HEXAGON}#80=ADVANCED_BREP_SHAPE_REPRESENTATION('LOD_1',(#92,#1000),#2);\
         #81=SHAPE_DEFINITION_REPRESENTATION(#304,#80);{MARK}{more}",
        pair(MM, &main)
    ))
}

/// How many bodies the import says are of alternative shapes.
fn said(got: &Import) -> Vec<usize> {
    let warnings = got.read.report.warnings.iter();
    warnings
        .filter_map(|w| match w {
            ImportWarning::AlternativeBodies { placed } => Some(*placed),
            _ => None,
        })
        .collect()
}

#[test]
fn an_alternative_that_alone_has_a_body_is_placed_as_the_part() {
    // The main shape has nothing, only a mesh, or a copy of a shape that has nothing.
    let empty = "#70=SHAPE_REPRESENTATION('',(#92),#2);#71=REPRESENTATION_MAP(#92,#70);\
        #72=MAPPED_ITEM('',#71,#92);";
    for (main, more) in [("#92", ""), ("#92,#10", ""), ("#92,#72", empty)] {
        let got = beside(main, more);
        let tree = &got.read.products;
        for v in volumes(&got, &tree.placed) {
            near(v, 3_000.0 * PI, 1e-5);
        }
        assert_eq!(
            (tree.placed.len(), tree.alternatives.len()),
            (2, 0),
            "{main}"
        );
        assert!(shapes(&got).contains(&(80, "LOD_1", false)), "{main}");
        assert_eq!(said(&got), [], "{main}");
    }
    // One whose body is in what it copies.
    let full = "#70=SHAPE_REPRESENTATION('',(#92,#1000),#2);#71=REPRESENTATION_MAP(#92,#70);\
        #72=MAPPED_ITEM('',#71,#92);";
    let got = beside("#92,#72", full);
    let tree = &got.read.products;
    assert_eq!((tree.placed.len(), tree.alternatives.len()), (2, 2));
    assert_eq!(said(&got), [2]);
}

#[test]
fn a_mark_that_is_read_is_not_unused() {
    let unused = |got: &Import| {
        let warnings = got.read.report.warnings.iter();
        warnings
            .filter_map(|w| match w {
                ImportWarning::Unused { what, first, .. } => Some((what.to_string(), *first)),
                _ => None,
            })
            .collect::<Vec<_>>()
    };
    assert_eq!(unused(&peg(&format!("{COARSE}{MARK}"))), []);
    // Any other name is said to be unused, as the shape is not kept apart for it.
    let other = peg(&format!(
        "{COARSE}#82=NAME_ATTRIBUTE('alternative shape',#81);"
    ));
    assert_eq!(unused(&other), [("names and identifiers".to_owned(), 82)]);
}

#[test]
fn a_mark_on_another_name_or_thing_marks_nothing() {
    for mark in [
        "#82=NAME_ATTRIBUTE('LOD_1',#81);",
        "#82=NAME_ATTRIBUTE('alternative shape representation',#80);",
        "#82=NAME_ATTRIBUTE('alternative shape representation',#404);",
        "#82=NAME_ATTRIBUTE($,$);",
    ] {
        let got = peg(&format!("{COARSE}{mark}"));
        assert!(shapes(&got).iter().all(|s| !s.2), "{mark}");
    }
}

#[test]
fn the_limits_of_main_shapes_alternatives_and_meshes_are_apart() {
    // `Block` has 10,001 bodies in its main shape #90 or in the alternative #80, and one in the
    // other. `Side` after it has one body and one mesh.
    let many = ids(10_000, 20_001);
    let alternative = |items: &str| {
        format!(
            "#80=SHAPE_REPRESENTATION('',({items},#92),#2);\
             #81=SHAPE_DEFINITION_REPRESENTATION(#304,#80);{MARK}{}",
            mapped_bodies(10_001)
        )
    };
    for (data, placed, others) in [
        (two_parts(&many, "#50,#20") + &alternative("#50"), 10_000, 1),
        (two_parts("#50", "#50,#20") + &alternative(&many), 2, 10_000),
    ] {
        let got = read(&data).read;
        let tree = &got.products;
        assert_eq!(
            (tree.placed.len(), tree.alternatives.len()),
            (placed, others)
        );
        let limit = ImportWarning::BodiesLeftOut { limit: 10_000 };
        assert!(got.report.warnings.contains(&limit));
        assert_eq!(placements(&data), [(20, 95)]);
    }
}

/// `Side` maps the shape `mapped` of `Block`, which has the solids #50 and #10 in its main shape
/// #90 and #60 and #21 in the alternative #80, with `more`: the placements of the main shapes,
/// each with its part, what it has and the items that map it; and those of the alternatives.
type Placements = Vec<(String, u64, Vec<u64>)>;
fn copied(mapped: u64, more: &str) -> (Placements, Placements) {
    let data = two_parts("#50,#10,#92", "#99")
        + &mapped_bodies(0)
        + &format!(
            "#60=MANIFOLD_SOLID_BREP('',#51);#99=MAPPED_ITEM('',#98,#92);\
             #98=REPRESENTATION_MAP(#92,#{mapped});\
             #80=TESSELLATED_SHAPE_REPRESENTATION('LOD_1',(#60,#21,#92),#2);\
             #81=SHAPE_DEFINITION_REPRESENTATION(#304,#80);{MARK}{more}"
        );
    let got = read(&data).read;
    let tree = &got.products;
    let bodies = tree.placed.iter().chain(&tree.alternatives);
    let bodies = bodies.map(|p| (p.shape, p.instance, p.body, &p.mapped_by));
    let meshes = tree.meshes.iter();
    let meshes = meshes.map(|p| (p.shape, p.instance, p.mesh, &p.mapped_by));
    let (mut main, mut others) = (Vec::new(), Vec::new());
    for (shape, instance, item, by) in bodies.chain(meshes) {
        let of = if tree.shapes[shape].alternative {
            &mut others
        } else {
            &mut main
        };
        let part = &tree.parts[tree.instances[instance].part];
        of.push((part.name.clone(), item, by.clone()));
    }
    (main, others)
}

const RELATED: &str = "#97=SHAPE_REPRESENTATION_RELATIONSHIP('','',#90,#80);";

#[test]
fn a_mapped_copy_of_a_shape_has_no_alternative_with_it() {
    // `Block` is the template of the copy, not a part beside it, whether or not the file relates
    // its two shapes.
    let side = |item| ("Side".to_owned(), item, vec![99]);
    for more in [RELATED, ""] {
        let (main, others) = copied(90, more);
        assert_eq!(main, [side(50), side(10)], "{more}");
        assert_eq!(others, [], "{more}");
    }
}

#[test]
fn a_mapped_copy_of_an_alternative_has_that_shape_alone() {
    // The main shape of `Block` is not in the copy, so `Block` is a part of its own.
    let (side, block) = (
        |item| ("Side".to_owned(), item, vec![99]),
        |item| ("Block".to_owned(), item, vec![]),
    );
    for more in [RELATED, ""] {
        let (main, others) = copied(80, more);
        assert_eq!(main, [block(50), side(60), block(10), side(21)], "{more}");
        assert_eq!(others, [block(60), block(21)], "{more}");
    }
}

/// `Pair` with two pegs and, as shapes of its own, the envelopes `marked`: each a definition's
/// id and a solid, in the order of the ids and all marked alternatives. Its frame #490 lists
/// `frame`, and is a shape of it as #491.
fn assembly(frame: &str, marked: &[(u64, u64)]) -> Import {
    let mut data = format!("{}{CYLINDER}", pair(MM, EXACT)).replace(
        "SHAPE_REPRESENTATION('',(#92,#494)",
        &format!("SHAPE_REPRESENTATION('',(#92,#494{frame})"),
    );
    for &(id, solid) in marked {
        data += &format!("#{solid}=MANIFOLD_SOLID_BREP('Envelope',#1036);");
        if id != 491 {
            data += &format!(
                "#{}=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#92,#{solid}),#202);\
                 #{id}=SHAPE_DEFINITION_REPRESENTATION(#404,#{});",
                id + 100,
                id + 100
            );
        }
        data += &format!(
            "#{}=NAME_ATTRIBUTE('alternative shape representation',#{id});",
            id + 200
        );
    }
    read(&data)
}

#[test]
fn an_envelope_of_an_assembly_is_not_placed_beside_its_components() {
    // One envelope and two, beside a frame of the assembly that has no mark, and with the
    // frame itself as one of them, so that no shape of it is without the mark. The two stand
    // before and after the frame's definition.
    let (own, before, after) = ((491, 1_500), (71, 1_600), (571, 1_700));
    for (frame, marked) in [
        ("", vec![before]),
        ("", vec![before, after]),
        (",#1500", vec![own]),
        (",#1500", vec![before, own]),
        (",#1500", vec![own, after]),
    ] {
        let got = assembly(frame, &marked);
        let tree = &got.read.products;
        let bodies = |of: &[PlacedBody]| of.iter().map(|p| p.body).collect::<Vec<_>>();
        assert_eq!(bodies(&tree.placed), [1_000, 1_000], "{marked:?}");
        for v in volumes(&got, &tree.placed) {
            near(v, 3_000.0 * PI, 1e-5);
        }
        let want: Vec<u64> = marked.iter().map(|&(_, solid)| solid).collect();
        assert_eq!(bodies(&tree.alternatives), want, "{marked:?}");
        let apart = tree.alternatives.iter().map(|p| {
            let part = &tree.parts[tree.instances[p.instance].part];
            (&*part.name, tree.shapes[p.shape].alternative)
        });
        assert!(apart.into_iter().all(|of| of == ("Pair", true)));
        assert_eq!(said(&got), [marked.len()], "{marked:?}");
    }
}

#[test]
fn a_part_of_one_marked_shape_is_that_shape() {
    let got = peg("#82=NAME_ATTRIBUTE('alternative shape representation',#91);");
    let tree = &got.read.products;
    assert_eq!((tree.placed.len(), tree.alternatives.len()), (2, 0));
    assert_eq!(shapes(&got), [(90, "Peg", false)]);
    assert_eq!(said(&got), []);
}
