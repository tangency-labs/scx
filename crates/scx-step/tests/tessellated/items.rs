// Written for solidcorex. Apache-2.0.
//! Curve sets, point sets, wires, surface sets of strips, sets of items and repositioned items.

use scx_brep::Document;
use scx_mesh::{MeshError, MeshRefusal};
use scx_num::vector3d::Vec3;
use scx_step::tessellated::{
    Counted, ImportedMesh, MAX_ITEMS, Malformed, MeshKind, Reader, Tessellated, TessellatedError,
    TessellatedMesh, tessellated,
};
use scx_step::{ImportWarning, ReadOptions};

use crate::fixture::*;
use crate::placed::{ids, styled};

const SQUARE: &str = "#30=COORDINATES_LIST('',4,((0.,0.,0.),(1.,0.,0.),(1.,1.,0.),(0.,1.,0.)));";

/// The points `at` of `m`.
fn points(m: &TessellatedMesh, at: &[u32]) -> Vec<[f64; 3]> {
    at.iter()
        .map(|&i| m.positions[i as usize].to_array())
        .collect()
}

/// Why item #10 of `data` gives no mesh.
fn fault(data: &str) -> TessellatedError {
    only(&loose(MM, "#10", &format!("{data}{SQUARE}")))
        .mesh
        .unwrap_err()
}

fn malformed(entity: u64, what: Malformed) -> TessellatedError {
    TessellatedError::Malformed { entity, what }
}

#[test]
fn a_curve_set_is_its_polylines_and_no_triangles() {
    let data = format!("#10=TESSELLATED_CURVE_SET('grid',#30,((1,2,3,1),(3,4)));{SQUARE}");
    let got = only(&loose(INCH, "#10", &data));
    assert_eq!(
        (got.name.as_str(), &got.kind),
        ("grid", &MeshKind::CurveSet)
    );
    let m = got.mesh.unwrap();
    assert!(m.triangles.is_empty() && m.faces.is_empty() && m.points.is_empty());
    assert_eq!(m.closed, Err(MeshError::Refused(MeshRefusal::Empty)));
    assert_eq!(m.positions.len(), 4, "the polylines share their points");
    assert_eq!(m.curves.len(), 2);
    assert!(m.curves.iter().all(|c| (c.entity, c.within) == (10, 10)));
    let closed = &m.curves[0].points;
    assert_eq!(closed.first(), closed.last());
    assert_eq!(
        points(&m, closed),
        [[0., 0., 0.], [25.4, 0., 0.], [25.4, 25.4, 0.], [0., 0., 0.]]
    );
    assert_eq!(
        points(&m, &m.curves[1].points),
        [[25.4, 25.4, 0.], [0., 25.4, 0.]]
    );
}

/// Two triangles back to back bound nothing: the weld takes both out, and what is left is no closed
/// mesh. Beside a third they take nothing from it.
#[test]
fn triangles_back_to_back_alone_are_no_mesh() {
    let set = |triangles: &str| {
        let set = format!("#10=TRIANGULATED_SURFACE_SET('',#30,4,(),(),({triangles}));");
        only(&loose(MM, "#10", &(set + SQUARE))).mesh.unwrap()
    };
    let empty = MeshError::Refused(MeshRefusal::Empty);
    let m = set("(1,2,3),(1,3,2)");
    assert_eq!(m.triangles.len(), 2, "as the file gives them");
    assert_eq!(m.closed, Err(empty.clone()));
    assert_eq!(m.weld(&Document::default()).unwrap_err(), empty);
    let m = set("(1,2,3),(1,3,2),(1,3,4)");
    assert!(m.closed.is_err());
    assert_ne!(m.closed, Err(empty), "one triangle is open");
    assert_eq!(m.weld(&Document::default()).unwrap().triangles().len(), 1);
}

#[test]
fn a_point_set_is_its_points() {
    let data = format!("#10=TESSELLATED_POINT_SET('',#30,(2,4));{SQUARE}");
    let got = only(&loose(MM, "#10", &data));
    assert_eq!(got.kind, MeshKind::PointSet);
    let m = got.mesh.unwrap();
    assert!(m.triangles.is_empty() && m.curves.is_empty());
    assert_eq!(m.points.len(), 1);
    assert_eq!(
        points(&m, &m.points[0].points),
        [[1., 0., 0.], [0., 1., 0.]]
    );
}

#[test]
fn a_wire_is_its_edges_and_vertices_with_what_they_stand_for() {
    let data = format!(
        "#10=TESSELLATED_WIRE('rim',(#40,#41,#42),#99);\
         #40=TESSELLATED_EDGE('',#30,#97,(1,2,3));\
         #41=TESSELLATED_CONNECTING_EDGE('',#30,$,(3,4),.T.,#20,#20,(1,2),(1,2));\
         #42=TESSELLATED_VERTEX('',#30,#98,4);\
         #97=LINE('',$,$);#98=VERTEX_POINT('',$);#99=CURVE_BOUNDED_SURFACE('',$,(),.F.);{SQUARE}"
    );
    let got = only(&loose(MM, "#10", &data));
    assert_eq!((&got.kind, got.link), (&MeshKind::Wire, Some(99)));
    let m = got.mesh.unwrap();
    let edges: Vec<_> = m
        .curves
        .iter()
        .map(|c| (c.entity, c.within, c.link))
        .collect();
    assert_eq!(edges, [(40, 10, Some(97)), (41, 10, None)]);
    assert_eq!(m.curves[0].points.last(), m.curves[1].points.first());
    let v = &m.points[0];
    assert_eq!((v.entity, v.within, v.link), (42, 10, Some(98)));
    assert_eq!(points(&m, &v.points), [[0., 1., 0.]]);
}

#[test]
fn a_surface_set_of_strips_and_fans_is_one_face() {
    let data = format!(
        "#10=COMPLEX_TRIANGULATED_SURFACE_SET('',#30,4,((0.,0.,1.)),(),((1,2,4,3)),((1,2,3,4)));\
         {SQUARE}"
    );
    let got = only(&loose(MM, "#10", &data));
    assert_eq!((&got.kind, got.link), (&MeshKind::SurfaceSet, None));
    let m = got.mesh.unwrap();
    whole(&m);
    assert_eq!((m.faces.len(), m.triangles.len()), (1, 4));
    assert!((0..4).all(|t| turn(&m, t) == Vec3::Z && m.normals[t] == [Vec3::Z; 3]));
    // Two pairs over the same square.
    near(area(&m), 2.0, 1e-15);
}

/// A set #10 of the box solid #11 and of the set #50, turned a quarter about Z at (10, 0, 0),
/// of the triangle #51, which is itself turned so that its Z is along X at (1, 0, 0).
fn nested() -> String {
    box_of_faces(|_| [0.; 3]).replace("#10=", "#11=")
        + "#10=TESSELLATED_GEOMETRIC_SET('all',(#11,#50));\
           #50=(GEOMETRIC_REPRESENTATION_ITEM()REPOSITIONED_TESSELLATED_ITEM(#60)\
           REPRESENTATION_ITEM('turned')TESSELLATED_GEOMETRIC_SET((#51,#53,#51))TESSELLATED_ITEM());\
           #51=(GEOMETRIC_REPRESENTATION_ITEM()REPOSITIONED_TESSELLATED_ITEM(#61)\
           REPRESENTATION_ITEM('tip')TESSELLATED_ITEM()TESSELLATED_SURFACE_SET(#52,3,((0.,0.,1.)))\
           TRIANGULATED_SURFACE_SET((),((1,2,3))));\
           #52=COORDINATES_LIST('',3,((0.,0.,0.),(1.,0.,0.),(0.,1.,0.)));\
           #53=TESSELLATED_CURVE_SET('',#52,((1,2)));\
           #60=AXIS2_PLACEMENT_3D('',#62,#63,#64);#62=CARTESIAN_POINT('',(10.,0.,0.));\
           #63=DIRECTION('',(0.,0.,1.));#64=DIRECTION('',(0.,1.,0.));\
           #61=AXIS2_PLACEMENT_3D('',#65,#66,#64);#65=CARTESIAN_POINT('',(1.,0.,0.));\
           #66=DIRECTION('',(1.,0.,0.));"
}

#[test]
fn repositioned_items_are_placed_by_every_placement_above_them() {
    for (unit, mm) in [(MM, 1.0), (INCH, 25.4)] {
        let got = only(&loose(unit, "#10", &nested()));
        assert_eq!((got.name.as_str(), &got.kind), ("all", &MeshKind::Set));
        let m = got.mesh.unwrap();
        whole(&m);
        // The box's six faces, where they were; then the triangle, once.
        let within: Vec<u64> = m.faces.iter().map(|f| f.within).collect();
        assert_eq!(within, [11, 11, 11, 11, 11, 11, 50]);
        let tip = &m.faces[6];
        assert_eq!((tip.entity, &*tip.name), (51, "tip"));
        // #61 takes (u, v, w) to (1 + w, u, v), and #60 takes (a, b, c) to (10 - b, a, c).
        let want = [[10., 1., 0.], [9., 1., 0.], [10., 1., 1.]];
        let t = tip.triangles.start;
        for (p, w) in corners(&m, t).iter().zip(want) {
            for (got, want) in p.to_array().into_iter().zip(w) {
                near(got, want * mm, 1e-12 * mm);
            }
        }
        for n in m.normals[t] {
            assert!((n - Vec3::Y).length() < 1e-15, "{n:?}");
        }
        assert!((turn(&m, t) / (mm * mm) - Vec3::Y).length() < 1e-12);
        // The curve beside it has the same list but only the outer placement.
        assert_eq!((m.curves.len(), m.curves[0].within), (1, 50));
        let line = points(&m, &m.curves[0].points);
        for (p, w) in line.iter().zip([[10., 0., 0.], [10., 1., 0.]]) {
            for (got, want) in p.iter().zip(w) {
                near(*got, want * mm, 1e-12 * mm);
            }
        }
    }
}

#[test]
fn a_repositioned_solid_is_closed_where_it_is_put() {
    let data = box_of_faces(|_| [0.; 3]).replace(
        "#10=TESSELLATED_SOLID('Box',(#20,#21,#22,#23,#24,#25),$);",
        "#10=(GEOMETRIC_REPRESENTATION_ITEM()REPOSITIONED_TESSELLATED_ITEM(#60)\
         REPRESENTATION_ITEM('Box')TESSELLATED_ITEM()\
         TESSELLATED_SOLID((#20,#21,#22,#23,#24,#25),#70));\
         #70=MANIFOLD_SOLID_BREP('',$);\
         #60=AXIS2_PLACEMENT_3D('',#61,$,$);#61=CARTESIAN_POINT('',(0.,0.,7.));",
    );
    let got = only(&loose(MM, "#10", &data));
    assert_eq!((got.name.as_str(), &got.kind), ("Box", &MeshKind::Solid));
    assert_eq!(got.link, Some(70));
    let m = got.mesh.unwrap();
    assert_eq!(m.closed, Ok(()));
    near(volume(&m), 6.0, 1e-12);
    let low = m
        .positions
        .iter()
        .map(|p| p.z)
        .fold(f64::INFINITY, f64::min);
    assert_eq!(low, 7.0);
}

#[test]
fn an_item_two_sets_place_is_there_twice() {
    // One triangle in two sets a unit apart: two faces, no shared point, one coordinates list.
    let data = format!(
        "#10=TESSELLATED_GEOMETRIC_SET('',(#40,#41));\
         #40=TESSELLATED_GEOMETRIC_SET('',(#50));\
         #41=(GEOMETRIC_REPRESENTATION_ITEM()REPOSITIONED_TESSELLATED_ITEM(#60)\
         REPRESENTATION_ITEM('')TESSELLATED_GEOMETRIC_SET((#50))TESSELLATED_ITEM());\
         #50=TRIANGULATED_SURFACE_SET('',#30,4,(),(),((1,2,3)));\
         #60=AXIS2_PLACEMENT_3D('',#61,$,$);#61=CARTESIAN_POINT('',(0.,0.,1.));{SQUARE}"
    );
    let m = only(&loose(MM, "#10", &data)).mesh.unwrap();
    whole(&m);
    assert_eq!((m.faces.len(), m.positions.len()), (2, 6));
    let faces: Vec<_> = m.faces.iter().map(|f| (f.entity, f.within)).collect();
    assert_eq!(faces, [(50, 40), (50, 41)]);
    assert_eq!(corners(&m, 1)[0].to_array(), [0., 0., 1.]);
}

#[test]
fn a_face_has_the_look_of_the_nearest_item_that_has_one() {
    let data = loose(MM, "#10", &nested())
        + &styled(700, 10, "steel", "0.2,0.4,0.6")
        + &styled(720, 11, "green", "0.,1.,0.")
        + &styled(740, 21, "red", "1.,0.,0.");
    let got = only(&data);
    let name = |s: &Option<std::sync::Arc<scx_step::presentation::Style>>| {
        s.as_ref().and_then(|s| s.name.clone()).unwrap_or_default()
    };
    // The set's own is the item's, and stands for the faces that have none.
    assert_eq!(name(&got.style), "steel");
    let m = got.mesh.unwrap();
    let faces: Vec<String> = m.faces.iter().map(|f| name(&f.style)).collect();
    let g = "green";
    assert_eq!(faces, [g, "red", g, g, g, g, ""]);
}

#[test]
fn items_beside_the_set_that_has_them_are_not_meshes_of_their_own() {
    let data = loose(MM, "#11,#10,#50", &nested());
    assert_eq!(only(&data).entity, 10);
}

#[test]
fn an_item_beside_a_set_that_has_it_deeper_is_not_a_mesh_of_its_own() {
    // #10 has #12, which no representation lists, and that has the solid #11.
    let data = box_of_faces(|_| [0.; 3]).replace("#10=", "#11=")
        + "#10=TESSELLATED_GEOMETRIC_SET('',(#12));#12=TESSELLATED_GEOMETRIC_SET('',(#11));";
    assert_eq!(only(&loose(MM, "#11,#10", &data)).entity, 10);
    assert_eq!(only(&loose(MM, "#10,#21", &data)).entity, 10);
}

#[test]
fn an_item_beside_a_set_that_puts_it_elsewhere_is_a_mesh_too() {
    let data = format!(
        "#10=(GEOMETRIC_REPRESENTATION_ITEM()REPOSITIONED_TESSELLATED_ITEM(#60)\
         REPRESENTATION_ITEM('')TESSELLATED_GEOMETRIC_SET((#50))TESSELLATED_ITEM());\
         #50=TRIANGULATED_SURFACE_SET('',#30,4,(),(),((1,2,3)));\
         #60=AXIS2_PLACEMENT_3D('',#61,$,$);#61=CARTESIAN_POINT('',(0.,0.,1.));{SQUARE}"
    );
    let got = read(&loose(MM, "#50,#10", &data)).meshes;
    let low = |m: &ImportedMesh| m.mesh.as_ref().unwrap().positions[0].z;
    let got: Vec<_> = got.iter().map(|m| (m.entity, low(m))).collect();
    assert_eq!(got, [(10, 1.), (50, 0.)]);
}

#[test]
fn sets_that_have_each_other_are_refused_and_not_left_out() {
    let data = "#40=TESSELLATED_GEOMETRIC_SET('',(#41));#41=TESSELLATED_GEOMETRIC_SET('',(#40));";
    let got = read(&loose(MM, "#40,#41", data)).meshes;
    assert_eq!(got.iter().map(|m| m.entity).collect::<Vec<_>>(), [40, 41]);
    for m in got {
        let refused = m.mesh.unwrap_err();
        assert!(matches!(
            refused,
            TessellatedError::Malformed {
                what: Malformed::Nesting,
                ..
            }
        ));
    }
}

/// The meshes of `data`, by entity id, and whether each reads.
fn which_read(data: &str) -> Vec<(u64, bool)> {
    let got = read(data).meshes;
    got.iter().map(|m| (m.entity, m.mesh.is_ok())).collect()
}

#[test]
fn an_item_beside_a_set_that_does_not_read_is_a_mesh_of_its_own() {
    // #50 reads. What the set has beside it does not, for one reason each.
    for other in [
        "#51=CUBIC_BEZIER_TRIANGULATED_FACE('',#30,4,(),$,(),((1,2,3)));",
        "#51=TRIANGULATED_SURFACE_SET('',#30,4,(),(),((1,2,9)));",
        "#51=TRIANGULATED_SURFACE_SET('',#31,1,(),(),((1,1,1)));\
         #31=COORDINATES_LIST('',1,((0.,0.,1.E99)));",
        "#51=TRIANGULATED_SURFACE_SET('',#31,1,(),(),((1,1,1)));\
         #31=COORDINATES_LIST('',2,((0.,0.,1.)));",
    ] {
        let data = format!(
            "#10=TESSELLATED_GEOMETRIC_SET('',(#12,#51));#12=TESSELLATED_GEOMETRIC_SET('',(#50));\
             #50=TRIANGULATED_SURFACE_SET('',#30,4,(),(),((1,2,3)));{other}{SQUARE}"
        );
        let of = |items| which_read(&loose(MM, items, &data));
        assert_eq!(of("#10"), [(10, false)], "{other}");
        assert_eq!(of("#10,#50"), [(10, false), (50, true)], "{other}");
        // The set #12 reads, and has it.
        assert_eq!(of("#10,#12,#50"), [(10, false), (12, true)], "{other}");
    }
    // A solid is no other than a set.
    let data = box_of_faces(|_| [0.; 3]).replacen("(1,3,4)", "(1,3,9)", 1);
    let faces = (21..26).map(|face| (face, true));
    let want: Vec<_> = [(10, false), (20, false)]
        .into_iter()
        .chain(faces)
        .collect();
    let items = "#20,#21,#22,#23,#24,#25,#10";
    assert_eq!(which_read(&loose(MM, items, &data)), want);
}

#[test]
fn an_item_beside_a_set_that_is_not_looked_through_is_not_lost_with_it() {
    // Each of the sets #10 to #12 has 990,000 items before the one that is no entity, so two are
    // looked through and the third is not. All have the triangle #50.
    let mut data = format!("#50=TRIANGULATED_SURFACE_SET('',#30,4,(),(),((1,2,3)));{SQUARE}");
    let points = ids(5_000, 6_000);
    for id in 5_000..6_000 {
        data += &format!("#{id}=TESSELLATED_POINT_SET('',#30,(1));");
    }
    for id in 6_000..6_990 {
        data += &format!("#{id}=TESSELLATED_GEOMETRIC_SET('',({points}));");
    }
    for id in 10..13 {
        let sets = ids(6_000, 6_990);
        data += &format!("#{id}=TESSELLATED_GEOMETRIC_SET('',(#50,{sets},#99));");
    }
    assert_eq!(
        which_read(&loose(MM, "#10,#11,#12,#50", &data)),
        [(10, false), (11, false), (12, false), (50, true)]
    );
}

#[test]
fn an_item_beside_a_set_in_units_that_do_not_read_is_a_mesh_where_they_do() {
    // #90 names no length unit, so it gives no mesh; the set says so for what it has.
    let data = format!(
        "#90=TESSELLATED_SHAPE_REPRESENTATION('',(#10,#50),#4);\
         #4=(GEOMETRIC_REPRESENTATION_CONTEXT(3)REPRESENTATION_CONTEXT('',''));\
         #10=TESSELLATED_GEOMETRIC_SET('',(#50));\
         #50=TRIANGULATED_SURFACE_SET('',#30,4,(),(),((1,2,3)));{SQUARE}"
    );
    assert_eq!(which_read(&data), [(10, false)]);
    let second = "#95=TESSELLATED_SHAPE_REPRESENTATION('',(#10,#50),#2);";
    let data = data + &context(MM) + second;
    assert_eq!(which_read(&data), [(10, false), (50, true)]);
}

#[test]
fn a_set_that_reads_only_where_it_is_a_mesh_has_the_items_beside_it() {
    // The set #10 has #12, and that #50. Beside #10 the set #12 is no mesh, so it is read in #95,
    // whose units are millimetres, and not in those of #90, in which it does not read.
    let data = format!(
        "#90=TESSELLATED_SHAPE_REPRESENTATION('',(#10,#12),#4);\
         #95=TESSELLATED_SHAPE_REPRESENTATION('',(#12,#50),#2);\
         #10=TESSELLATED_GEOMETRIC_SET('',(#12));#12=TESSELLATED_GEOMETRIC_SET('',(#50));\
         #50=TRIANGULATED_SURFACE_SET('',#30,4,(),(),((1,2,3)));{SQUARE}"
    ) + &context(MM);
    let unitless = "#4=(GEOMETRIC_REPRESENTATION_CONTEXT(3)REPRESENTATION_CONTEXT('',''));";
    assert_eq!(
        which_read(&(data.clone() + unitless)),
        [(10, false), (12, true)]
    );
    // Units in which every coordinate is past the range; #10 is read before, in millimetres.
    let vast = "#4=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNIT_ASSIGNED_CONTEXT((#5))\
                REPRESENTATION_CONTEXT('',''));\
                #5=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.EXA.,.METRE.));\
                #80=TESSELLATED_SHAPE_REPRESENTATION('',(#10),#2);";
    assert_eq!(which_read(&(data + vast)), [(10, true), (12, true)]);
}

#[test]
fn an_item_reads_by_its_entity_id() {
    // As a drawn annotation is read, whose items no shape's representation lists.
    let ex = exchange(&format!(
        "#10=TESSELLATED_GEOMETRIC_SET('',(#11));\
         #11=TESSELLATED_CURVE_SET('',#30,((1,2)));{SQUARE}"
    ));
    let doc = Document::default();
    let mut reader = Reader::new(&ex);
    let m = reader.read(10, 10.0, &doc).unwrap();
    assert_eq!((m.curves[0].entity, m.curves[0].within), (11, 10));
    assert_eq!(points(&m, &m.curves[0].points), [[0.; 3], [10., 0., 0.]]);
    assert_eq!(
        reader.read(99, 1.0, &doc),
        Err(malformed(99, Malformed::Item))
    );
}

#[test]
fn curves_and_points_have_no_mesh_to_weld() {
    let data = loose(
        MM,
        "#10",
        &format!("#10=TESSELLATED_CURVE_SET('',#30,((1,2)));{SQUARE}"),
    );
    let got = tessellated(
        &exchange(&data),
        &ReadOptions::default(),
        &Document::default(),
    );
    assert_eq!(got.len(), 1);
    assert_eq!(
        got[0].mesh.as_ref().unwrap_err(),
        &TessellatedError::Unsupported {
            entity: 10,
            kind: "TESSELLATED_CURVE_SET".into()
        }
    );
}

#[test]
fn what_has_no_triangles_leaves_the_points_to_the_next() {
    // A list as long as the limit is of curves and points only; the set #14 has a face too, and is
    // read by the import alone.
    let points = vec!["(0. ,0. ,1. )"; 1_000_000].join(" , ");
    let data = loose(
        MM,
        "#10,#11,#12,#13,#14,#15",
        &format!(
            "#10=TESSELLATED_CURVE_SET('',#31,((1,2)));#11=TESSELLATED_POINT_SET('',#31,(1));\
             #12=TESSELLATED_WIRE('',(#16),$);#16=TESSELLATED_EDGE('',#31,$,(1,2));\
             #13=TESSELLATED_GEOMETRIC_SET('',(#10,#11,#12));\
             #14=TESSELLATED_GEOMETRIC_SET('',(#10,#15));\
             #15=TRIANGULATED_SURFACE_SET('',#30,4,(),(),((1,2,3)));{SQUARE}\
             #31=COORDINATES_LIST('',1000000,({points}));"
        ),
    );
    let doc = Document::default();
    let got = tessellated(&exchange(&data), &ReadOptions::default(), &doc);
    let triangles = |t: &Tessellated| match &t.mesh {
        Ok(mesh) => Some(mesh.triangles().len()),
        Err(TessellatedError::Unsupported { entity, .. }) if *entity == t.entity => None,
        Err(e) => panic!("{e}"),
    };
    let got: Vec<_> = got.iter().map(|t| (t.entity, triangles(t))).collect();
    let none = [10, 11, 12, 13, 14].map(|id| (id, None));
    assert_eq!(got[..5], none);
    assert_eq!(got[5..], [(15, Some(1))]);
}

#[test]
fn what_does_not_read_leaves_the_points_to_the_next() {
    // The set #10 has a list that reads and one that does not; with the first there are three
    // points left, one too few for #11.
    let points = vec!["(0. ,0. ,1. )"; 999_997].join(" , ");
    let data = format!(
        "#10=TESSELLATED_GEOMETRIC_SET('',(#12,#13));#11=TESSELLATED_POINT_SET('',#30,(1));\
         #12=TESSELLATED_POINT_SET('',#31,(1));#13=TESSELLATED_POINT_SET('',#32,(1));{SQUARE}\
         #31=COORDINATES_LIST('',999997,({points}));\
         #32=COORDINATES_LIST('',3,((0.,0.,0.),(0.,0.,1.),(0.,0.,1.E99)));"
    );
    let got = read(&loose(MM, "#10,#11", &data)).meshes;
    let why = got[0].mesh.as_ref().unwrap_err();
    assert_eq!(*why, malformed(32, Malformed::Coordinate));
    assert_eq!(got[1].mesh.as_ref().map(|m| m.points.len()), Ok(1));
}

#[test]
fn a_malformed_item_says_what_is_wrong() {
    for (what, data) in [
        (Malformed::Run, "TESSELLATED_CURVE_SET('',#30,((1,2),(3)))"),
        (Malformed::Run, "TESSELLATED_CURVE_SET('',#30,())"),
        (Malformed::Run, "TESSELLATED_CURVE_SET('',#30,(1,2))"),
        (Malformed::Index, "TESSELLATED_CURVE_SET('',#30,((1,5)))"),
        (Malformed::Index, "TESSELLATED_CURVE_SET('',#30,((0,1)))"),
        (Malformed::List, "TESSELLATED_CURVE_SET('',#30,$)"),
        (Malformed::Run, "TESSELLATED_POINT_SET('',#30,())"),
        (Malformed::Index, "TESSELLATED_POINT_SET('',#30,(9))"),
        (Malformed::Coordinates, "TESSELLATED_POINT_SET('',#31,(1))"),
        (Malformed::List, "TESSELLATED_GEOMETRIC_SET('',$)"),
        (Malformed::Item, "TESSELLATED_GEOMETRIC_SET('',(1))"),
        (Malformed::Item, "TESSELLATED_GEOMETRIC_SET('',(#98))"),
        (Malformed::TriangleCount, "TESSELLATED_GEOMETRIC_SET('',())"),
        (Malformed::Nesting, "TESSELLATED_GEOMETRIC_SET('',(#10))"),
    ] {
        let got = fault(&format!("#10={data};"));
        // A set that holds itself is found as deep as sets may nest.
        assert_eq!(got, malformed(10, what), "{data}");
    }
    // What a set, wire or solid may not have, and an edge and a vertex by themselves.
    for (entity, kind, data) in [
        (
            11,
            "TRIANGULATED_FACE",
            "#10=TESSELLATED_WIRE('',(#11),$);#11=TRIANGULATED_FACE('',#30,4,(),$,(),((1,2,3)));",
        ),
        (
            11,
            "TESSELLATED_CURVE_SET",
            "#10=TESSELLATED_SOLID('',(#11),$);#11=TESSELLATED_CURVE_SET('',#30,((1,2)));",
        ),
        (
            10,
            "TESSELLATED_VERTEX",
            "#10=TESSELLATED_VERTEX('',#30,$,1);",
        ),
        (
            11,
            "CARTESIAN_POINT",
            "#10=TESSELLATED_GEOMETRIC_SET('',(#11));#11=CARTESIAN_POINT('',(0.,0.,0.));",
        ),
    ] {
        let kind = kind.to_owned();
        assert_eq!(fault(data), TessellatedError::Unsupported { entity, kind });
    }
}

#[test]
fn a_placement_that_does_not_read_refuses_its_item() {
    for (location, data) in [
        ("$", ""),
        ("#61", ""),
        // The reference direction is along the axis.
        (
            "#60",
            "#60=AXIS2_PLACEMENT_3D('',#62,#63,#63);#62=CARTESIAN_POINT('',(0.,0.,0.));\
             #63=DIRECTION('',(0.,0.,1.));",
        ),
        // Farther than any coordinate may be.
        (
            "#60",
            "#60=AXIS2_PLACEMENT_3D('',#62,$,$);#62=CARTESIAN_POINT('',(0.,1.E10,0.));",
        ),
    ] {
        let data = format!(
            "#10=(GEOMETRIC_REPRESENTATION_ITEM()REPOSITIONED_TESSELLATED_ITEM({location})\
             REPRESENTATION_ITEM('')TESSELLATED_CURVE_SET(#30,((1,2)))TESSELLATED_ITEM());{data}"
        );
        assert_eq!(fault(&data), malformed(10, Malformed::Placement), "{data}");
    }
}

/// The item #`id` of the type and attributes `of`, moved by `x` along x.
fn moved(id: u64, x: f64, of: &str) -> String {
    format!(
        "#{id}=(GEOMETRIC_REPRESENTATION_ITEM()REPOSITIONED_TESSELLATED_ITEM(#{})\
         REPRESENTATION_ITEM(''){of}TESSELLATED_ITEM());\
         #{}=AXIS2_PLACEMENT_3D('',#{},$,$);#{}=CARTESIAN_POINT('',({x:?},0.,0.));",
        id + 1,
        id + 1,
        id + 2,
        id + 2
    )
}

#[test]
fn a_point_put_too_far_out_is_refused_and_leaves_the_points_to_the_next() {
    let far = "#30=COORDINATES_LIST('',3,((9.E8,0.,0.),(9.E8,1.,0.),(9.E8,0.,1.)));";
    for of in [
        "TESSELLATED_CURVE_SET(#30,((1,2)))",
        "TESSELLATED_POINT_SET(#30,(1))",
        "TESSELLATED_SURFACE_SET(#30,3,())TRIANGULATED_SURFACE_SET((),((1,2,3)))",
    ] {
        let at = |x| only(&loose(MM, "#10", &(moved(10, x, of) + far))).mesh;
        assert_eq!(at(9e8), Err(malformed(10, Malformed::Coordinate)), "{of}");
        assert_eq!(at(9e7).unwrap().positions[0].x, 9.9e8, "{of}");
        assert_eq!(at(-9e8).unwrap().positions[0].x, 0.0, "{of}");
    }
    // Each of the two has a list of its own, of more than half the points there may be.
    let points = vec!["(9.E8 ,0. ,1. )"; 600_000].join(" , ");
    let data = moved(10, 9e8, "TESSELLATED_POINT_SET(#30,(1))")
        + &format!(
            "#20=TESSELLATED_POINT_SET('',#31,(1));#30=COORDINATES_LIST('',600000,({points}));\
             #31=COORDINATES_LIST('',600000,({points}));"
        );
    assert_eq!(
        which_read(&loose(MM, "#10,#20", &data)),
        [(10, false), (20, true)]
    );
}

/// The set #10 and `deep` more, #100 the first, each in the one before; the last has a curve.
fn chain(deep: u64) -> String {
    let mut t = "#10=TESSELLATED_GEOMETRIC_SET('',(#100));".to_owned();
    for id in 100..100 + deep {
        t += &format!("#{id}=TESSELLATED_GEOMETRIC_SET('',(#{}));", id + 1);
    }
    t + &format!("#{}=TESSELLATED_CURVE_SET('',#30,((1,2)));", 100 + deep)
}

#[test]
fn sets_nest_as_deep_as_assemblies() {
    // #10 and 31 more hold the curve: 32 sets.
    let data = loose(MM, "#10", &format!("{}{SQUARE}", chain(31)));
    assert_eq!(only(&data).mesh.unwrap().curves.len(), 1);
    assert_eq!(fault(&chain(32)), malformed(131, Malformed::Nesting));
}

#[test]
fn a_solid_reads_in_the_deepest_set_there_can_be() {
    // Its faces are no set of their own, nor are a wire's edges.
    let deepest = |item: &str, more: &str| {
        let sets = chain(31).replace("(#131)", &format!("({item})"));
        only(&loose(MM, "#10", &format!("{sets}{more}{SQUARE}")))
    };
    let solid = "#140=TESSELLATED_SOLID('',(#141),$);\
         #141=TRIANGULATED_FACE('',#30,4,(),$,(),((1,2,3)));";
    assert_eq!(deepest("#140", solid).mesh.unwrap().triangles.len(), 1);
    let wire = "#140=TESSELLATED_WIRE('',(#141),$);#141=TESSELLATED_EDGE('',#30,$,(1,2));";
    assert_eq!(deepest("#140", wire).mesh.unwrap().curves.len(), 1);
}

#[test]
fn attributes_an_item_has_too_many_of_are_not_looked_at_each_time_it_is_used() {
    // An item with 100,000 attributes more than its type has, used 100,000 times: by a set
    // that lists it over and over, and by a solid each of its own.
    let more = ",$   ".repeat(100_000);
    let many = |item: &str| vec![item; 100_000].join(",");
    let set = format!(
        "#10=TESSELLATED_GEOMETRIC_SET('',({}));#40=TESSELLATED_GEOMETRIC_SET('',(#41){more});\
         #41=TESSELLATED_POINT_SET('',#30,(1));{SQUARE}",
        many("#40")
    );
    assert_eq!(only(&loose(MM, "#10", &set)).mesh.unwrap().points.len(), 1);
    let ids: Vec<String> = (200_000..300_000).map(|id| format!("#{id}")).collect();
    let mut solids = format!(
        "#10=TESSELLATED_GEOMETRIC_SET('',({}));\
         #41=TRIANGULATED_FACE('',#30,4,(),$,(),((1,2,3)){more});{SQUARE}",
        ids.join(",")
    );
    for id in ids {
        solids += &format!("{id}=TESSELLATED_SOLID('',(#41),$);");
    }
    let got = only(&loose(MM, "#10", &solids)).mesh.unwrap();
    assert_eq!(got.triangles.len(), 100_000);
}

#[test]
fn a_short_file_cannot_ask_for_items_without_end() {
    // A set of a thousand sets of the same thousand point sets reaches 1,001,000 items.
    let thousand = |from: u64| {
        let ids: Vec<String> = (from..from + 1_000).map(|id| format!("#{id}")).collect();
        ids.join(",")
    };
    let mut data = format!("#10=TESSELLATED_GEOMETRIC_SET('',({}));", thousand(1_000));
    for id in 1_000..2_000 {
        data += &format!("#{id}=TESSELLATED_GEOMETRIC_SET('',(#2000));");
        data += &format!("#{}=TESSELLATED_POINT_SET('',#30,(1));", id + 2_000);
    }
    let few = loose(
        MM,
        "#10",
        &format!("{data}#2000=TESSELLATED_POINT_SET('',#30,(1));{SQUARE}"),
    );
    assert_eq!(only(&few).mesh.unwrap().points.len(), 1_000);
    data += &format!("#2000=TESSELLATED_GEOMETRIC_SET('',({}));", thousand(3_000));
    assert!(data.len() < 200_000, "{}", data.len());
    // The root has 1,000 and each of its sets 1 + 1,000, so the 999th passes the million.
    let TessellatedError::TooMany {
        entity,
        what,
        count,
        left,
    } = fault(&data)
    else {
        panic!("not refused by its size");
    };
    assert_eq!((entity, what, count), (2_000, Counted::Items, 1_000));
    assert_eq!(left, MAX_ITEMS - 1_000 - 998 * 1_001 - 1);
    // One of its points beside it is a mesh, as it has none; so for each such set.
    data += &format!(
        "#11=TESSELLATED_GEOMETRIC_SET('',({}));{SQUARE}",
        thousand(1_000)
    );
    let got = which_read(&loose(MM, "#10,#11,#3500", &data));
    assert_eq!(got[..2], [(10, false), (11, false)]);
    assert_eq!(got[2..].len(), 1);
}

#[test]
fn the_corners_of_all_polylines_together_have_a_limit() {
    // Each of 501 sets has the one polyline of 2,000 corners; 500 take the whole million.
    let run: Vec<&str> = (0..2_000).map(|i| ["1", "2"][i % 2]).collect();
    let mut data = format!(
        "#20=TESSELLATED_CURVE_SET('',#30,(({})));{SQUARE}",
        run.join("  ,")
    );
    let ids: Vec<u64> = (1_000..1_501).collect();
    for id in &ids {
        data += &format!("#{id}=TESSELLATED_GEOMETRIC_SET('',(#20));");
    }
    let items: Vec<String> = ids.iter().map(|id| format!("#{id}")).collect();
    let got = read(&loose(MM, &items.join(","), &data)).meshes;
    assert!(got[..500].iter().all(|m| m.mesh.is_ok()));
    assert_eq!(
        got[500].mesh,
        Err(TessellatedError::TooMany {
            entity: 1_500,
            what: Counted::Corners,
            count: 2_000,
            left: 0
        })
    );
}

#[test]
fn what_a_set_that_is_read_has_is_not_unused() {
    // The set #10 has a wire of an edge and a set of a placed curve set; nothing has #17.
    let data = format!(
        "#10=TESSELLATED_GEOMETRIC_SET('',(#11,#13));#11=TESSELLATED_WIRE('',(#12),$);\
         #12=TESSELLATED_EDGE('',#30,$,(1,2));#13=TESSELLATED_GEOMETRIC_SET('',(#14));\
         #14=(GEOMETRIC_REPRESENTATION_ITEM()REPOSITIONED_TESSELLATED_ITEM(#15)\
         REPRESENTATION_ITEM('')TESSELLATED_CURVE_SET(#30,((1,2)))TESSELLATED_ITEM());\
         #15=AXIS2_PLACEMENT_3D('',#16,$,$);#16=CARTESIAN_POINT('',(0.,0.,5.));\
         #17=TESSELLATED_POINT_SET('',#30,(1));{SQUARE}"
    );
    let got = read(&loose(MM, "#10", &data));
    assert_eq!(got.meshes[0].mesh.as_ref().unwrap().curves.len(), 2);
    let warnings = got.read.report.warnings.iter();
    let unused = warnings.filter_map(|w| match w {
        ImportWarning::Unused { what, count, first } => Some((what.as_str(), *count, *first)),
        _ => None,
    });
    assert_eq!(unused.collect::<Vec<_>>(), [("tessellated shapes", 1, 17)]);
}
