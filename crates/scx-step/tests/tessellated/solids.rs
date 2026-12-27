// Written for solidcorex. Apache-2.0.
//! What the triangles of a tessellated solid, shell or face are.

use scx_brep::Document;
use scx_mesh::{MeshError, MeshRefusal};
use scx_num::budget::Stop;
use scx_num::error::ErrorKind;
use scx_num::vector3d::Vec3;
use scx_p21::units::Units;
use scx_step::tessellated::{
    Counted, GivenNormals, MAX_TRIANGLES, Malformed, MeshKind, TessellatedError, mesh, tessellated,
};
use scx_step::{ImportWarning, ReadOptions};

use crate::fixture::*;

#[test]
fn a_box_of_six_faces_is_closed_and_keeps_its_faces() {
    let data = loose(MM, "#10", &box_of_faces(|_| [0.; 3]));
    let got = only(&data);
    assert_eq!((got.entity, got.representation), (10, 90));
    assert_eq!((got.name.as_str(), &got.kind), ("Box", &MeshKind::Solid));
    assert_eq!(got.link, None);
    let m = got.mesh.unwrap();
    whole(&m);
    assert_eq!((m.triangles.len(), m.faces.len()), (12, 6));
    assert_eq!(m.closed, Ok(()));
    near(volume(&m), 6.0, 1e-12);
    near(area(&m), 22.0, 1e-12);
    for (k, f) in m.faces.iter().enumerate() {
        assert_eq!((f.entity, f.link), (20 + k as u64, None));
        assert_eq!(&*f.name, format!("side {k}"));
        assert_eq!((f.given, f.triangles.len()), (GivenNormals::None, 2));
    }
    // The file gives no normals: each corner has its triangle's own.
    for (t, n) in m.normals.iter().enumerate() {
        let own = *turn(&m, t).normalized().unwrap();
        assert_eq!(*n, [own; 3]);
    }
}

#[test]
fn a_box_in_inches_reads_in_millimetres() {
    let m = only(&loose(INCH, "#10", &box_of_faces(|_| [0.; 3])))
        .mesh
        .unwrap();
    assert_eq!(m.closed, Ok(()));
    near(volume(&m), 98_322.384, 1e-6);
    near(area(&m), 14_193.52, 1e-6);
}

#[test]
fn faces_of_strips_share_one_list_through_their_indices() {
    let m = only(&loose(MM, "#10", &box_of_strips())).mesh.unwrap();
    whole(&m);
    assert_eq!((m.positions.len(), m.triangles.len()), (8, 12));
    assert_eq!(m.closed, Ok(()));
    near(volume(&m), 6.0, 1e-12);
    assert!(m.faces.iter().all(|f| f.given == GivenNormals::One));
    // The one normal of each face is the way its triangles turn.
    for (t, n) in m.normals.iter().enumerate() {
        let own = *turn(&m, t).normalized().unwrap();
        assert_eq!(*n, [own; 3], "triangle {t}");
    }
}

/// Six points of a flat zigzag, and of a flat fan about the first.
const ZIGZAG: [[f64; 3]; 6] = [
    [0., 0., 0.],
    [1., 0., 0.],
    [0., 1., 0.],
    [1., 1., 0.],
    [0., 2., 0.],
    [1., 2., 0.],
];
const RIM: [[f64; 3]; 6] = [
    [0., 0., 0.],
    [2., 0., 0.],
    [2., 1., 0.],
    [1., 2., 0.],
    [0., 2., 0.],
    [-1., 1., 0.],
];

fn complex_face(points: &[[f64; 3]], strips: &str, fans: &str) -> String {
    let data = format!(
        "#10=COMPLEX_TRIANGULATED_FACE('run',#30,{n},(),$,(),({strips}),({fans}));\
         #30=COORDINATES_LIST('',{n},({}));",
        coords(points),
        n = points.len()
    );
    loose(MM, "#10", &data)
}

#[test]
fn a_strip_of_six_points_is_four_triangles_facing_one_way() {
    let got = only(&complex_face(&ZIGZAG, "(1,2,3,4,5,6)", ""));
    assert_eq!((got.name.as_str(), &got.kind), ("run", &MeshKind::Face));
    let m = got.mesh.unwrap();
    whole(&m);
    assert_eq!(m.triangles.len(), 4);
    for t in 0..4 {
        assert_eq!(turn(&m, t), Vec3::Z, "triangle {t}");
    }
    assert!(matches!(
        m.closed,
        Err(MeshError::Refused(MeshRefusal::OpenEdge { .. }))
    ));
}

#[test]
fn a_fan_of_six_points_is_four_triangles_facing_one_way() {
    let m = only(&complex_face(&RIM, "", "(1,2,3,4,5,6)")).mesh.unwrap();
    whole(&m);
    assert_eq!(m.triangles.len(), 4);
    for t in 0..4 {
        assert_eq!(corners(&m, t)[0].to_array(), [0.; 3]);
        let n = turn(&m, t);
        assert!(n.x == 0.0 && n.y == 0.0 && n.z > 0.0, "triangle {t}: {n:?}");
    }
    // The polygon's area by its corners' cross products: (0 + 2 + 3 + 2 + 2 + 0) / 2.
    near(area(&m), 4.5, 1e-12);
}

#[test]
fn strips_run_together_keep_their_stitches_and_weld_without_them() {
    // Two triangles far apart in one strip, tied by triangles with two corners at one point.
    let points = [
        [0., 0., 0.],
        [1., 0., 0.],
        [0., 1., 0.],
        [5., 0., 0.],
        [6., 0., 0.],
        [5., 1., 0.],
    ];
    let m = only(&complex_face(&points, "(1,2,3,3,4,4,5,6)", ""))
        .mesh
        .unwrap();
    assert_eq!(m.triangles.len(), 6);
    let flat = (0..6).filter(|&t| turn(&m, t) == Vec3::ZERO).count();
    assert_eq!(flat, 4);
    let welded = m.weld(&Document::default()).unwrap();
    assert_eq!(welded.triangles().len(), 2);
}

#[test]
fn a_box_with_a_face_a_micrometre_off_is_not_closed() {
    let off = |k| if k == 1 { [0., 0., 0.001] } else { [0.; 3] };
    let m = only(&loose(MM, "#10", &box_of_faces(off))).mesh.unwrap();
    assert_eq!((m.triangles.len(), m.faces.len()), (12, 6));
    assert!(matches!(
        m.closed,
        Err(MeshError::Refused(MeshRefusal::OpenEdge { .. }))
    ));
}

#[test]
fn normals_are_the_files_or_the_triangles_own() {
    let face = |normals: &str| {
        let data = format!(
            "#10=TRIANGULATED_FACE('',#30,3,({normals}),$,(),((3,1,2)));\
             #30=COORDINATES_LIST('',3,((0.,0.,0.),(1.,0.,0.),(0.,1.,0.)));"
        );
        only(&loose(MM, "#10", &data)).mesh.unwrap()
    };
    let (x, y, z) = (Vec3::new(1., 0., 0.), Vec3::new(0., 1., 0.), Vec3::Z);
    let each = face("(2.,0.,0.),(0.,3.,0.),(0.,0.,1.)");
    assert_eq!(each.faces[0].given, GivenNormals::Each);
    assert_eq!(each.normals, [[z, x, y]]);
    let one = face("(0.,3.,0.)");
    assert_eq!(one.faces[0].given, GivenNormals::One);
    assert_eq!(one.normals, [[y; 3]]);
    assert_eq!(face("").normals, [[z; 3]]);
    // One with no direction, or not three numbers, is as if the file gave none.
    assert_eq!(
        face("(2.,0.,0.),(0.,0.,0.),(0.,1.)").normals,
        [[z, x, z]],
        "the triangle's own at points 2 and 3"
    );
}

#[test]
fn a_shell_keeps_its_faces_and_passes_over_edges_and_vertices() {
    let data = "#10=TESSELLATED_SHELL('Patch',(#40,#20,#41,#42,#20),#99);\
        #20=TRIANGULATED_FACE('',#30,3,(),#97,(),((1,2,3)));\
        #30=COORDINATES_LIST('',3,((0.,0.,0.),(1.,0.,0.),(0.,1.,0.)));\
        #40=TESSELLATED_EDGE('',#30,$,(1,2));\
        #41=TESSELLATED_CONNECTING_EDGE('',#30,$,(1,2),.T.,#20,#20,(1,2),(1,2));\
        #42=TESSELLATED_VERTEX('',#30,$,1);\
        #97=PLANE('',$);#99=OPEN_SHELL('',());";
    let got = only(&loose(MM, "#10", data));
    assert_eq!((&got.kind, got.link), (&MeshKind::Shell, Some(99)));
    let m = got.mesh.unwrap();
    assert_eq!((m.triangles.len(), m.faces.len()), (1, 1));
    assert_eq!(m.faces[0].link, Some(97));
}

#[test]
fn an_item_that_does_not_read_leaves_the_others() {
    // The solid #10 reads; each of these does not, and says which entity is wrong.
    let bad = |items: &str, data: &str| {
        let data = format!("{}{data}", box_of_faces(|_| [0.; 3]));
        let got = read(&loose(MM, &format!("#10,{items}"), &data));
        assert_eq!(got.meshes.len(), 2);
        assert_eq!(got.meshes[0].mesh.as_ref().unwrap().closed, Ok(()));
        got.meshes[1].mesh.clone().unwrap_err()
    };
    let malformed = |entity, what| TessellatedError::Malformed { entity, what };
    let solid = |face: &str| {
        bad(
            "#50",
            &format!("#50=TESSELLATED_SOLID('',(#51),$);#51={face};"),
        )
    };
    assert_eq!(
        solid("TRIANGULATED_FACE('',#30,4,(),$,(),((1,2,5)))"),
        malformed(51, Malformed::Index)
    );
    assert_eq!(
        solid("TRIANGULATED_FACE('',#30,2,(),$,(1,5),((1,2,1)))"),
        malformed(51, Malformed::Index)
    );
    assert_eq!(
        solid("COMPLEX_TRIANGULATED_FACE('',#30,4,(),$,(),((1,2)),())"),
        malformed(51, Malformed::Strip)
    );
    assert_eq!(
        solid("COMPLEX_TRIANGULATED_FACE('',#30,4,(),$,(),((1,2,3,9)),())"),
        malformed(51, Malformed::Index)
    );
    assert_eq!(
        solid("COMPLEX_TRIANGULATED_FACE('',#30,4,(),$,(),(),((1,2,0)))"),
        malformed(51, Malformed::Index)
    );
    assert_eq!(
        solid("COMPLEX_TRIANGULATED_FACE('',#30,4,(),$,(),(),())"),
        malformed(51, Malformed::TriangleCount)
    );
    assert_eq!(
        solid("TRIANGULATED_FACE('',#30,4,((0.,0.,1.),(0.,0.,1.)),$,(),((1,2,3)))"),
        malformed(51, Malformed::NormalCount)
    );
    assert_eq!(
        solid(
            "TRIANGULATED_FACE('',#52,3,(),$,(),((1,2,3)));#52=COORDINATES_LIST('',3,((0.,0.,0.),(1.,0.),(0.,1.,0.)))"
        ),
        malformed(52, Malformed::Coordinate)
    );
    assert_eq!(
        solid("CUBIC_BEZIER_TRIANGULATED_FACE('',#30,4,(),$,((1,2,3,4,1,2,3,4,1,2)))"),
        TessellatedError::Unsupported {
            entity: 51,
            kind: "CUBIC_BEZIER_TRIANGULATED_FACE".into()
        }
    );
    assert_eq!(
        bad(
            "#50",
            "#50=TESSELLATED_SOLID('',(#51,#60),$);#51=TRIANGULATED_FACE('',#30,4,(),$,(),((1,2,3)));"
        ),
        malformed(50, Malformed::Item)
    );
    assert_eq!(
        bad(
            "#50",
            "#50=TESSELLATED_SOLID('',(#51),$);#51=TESSELLATED_EDGE('',#30,$,(1,2));"
        ),
        malformed(50, Malformed::TriangleCount)
    );
}

/// A strip of `n` indices over four points, spaced: a file has at least four bytes for each of
/// its parameters, or it is refused before anything is read of it.
fn run(n: usize) -> String {
    let at: Vec<&str> = (0..n).map(|i| ["1", "2", "3", "4"][i % 4]).collect();
    format!("({})", at.join("  ,"))
}

const SQUARE: &str = "#30=COORDINATES_LIST('',4,((0.,0.,0.),(1.,0.,0.),(1.,1.,0.),(0.,1.,0.)));";

#[test]
fn more_triangles_than_the_file_may_have_are_refused_before_they_are_read() {
    // A thousand solids of one face of 2,000 triangles claim them all in a short file; the one
    // triangle after them is the 2,000,001st.
    let mut data = format!(
        "#20=COMPLEX_TRIANGULATED_FACE('',#30,4,(),$,(),({}),());{SQUARE}",
        run(2_002)
    );
    let mut items = Vec::new();
    for id in 1_000..2_000 {
        data += &format!("#{id}=TESSELLATED_SOLID('',(#20),$);");
        items.push(format!("#{id}"));
    }
    data += "#2000=TRIANGULATED_FACE('',#30,4,(),$,(),((1,2,3)));";
    items.push("#2000".into());
    let data = loose(MM, &items.join(","), &data);
    assert!(data.len() < 100_000, "{}", data.len());
    let got = read(&data).meshes;
    assert_eq!(got.len(), 1_001);
    assert!(got[..1_000].iter().all(|m| m.mesh.is_ok()));
    let e = got[1_000].mesh.as_ref().unwrap_err();
    assert_eq!(
        *e,
        TessellatedError::TooMany {
            entity: 2_000,
            what: Counted::Triangles,
            count: 1,
            left: 0
        }
    );
    assert_eq!(
        (e.kind(), e.name()),
        (ErrorKind::Exhausted, "tessellated_too_many")
    );
}

#[test]
fn one_face_may_have_as_many_triangles_as_the_file() {
    let read = |triangles: usize| {
        let data = format!(
            "#20=COMPLEX_TRIANGULATED_FACE('',#30,4,(),$,(),({}),());{SQUARE}",
            run(triangles + 2)
        );
        only(&loose(MM, "#20", &data)).mesh
    };
    assert_eq!(
        read(MAX_TRIANGLES + 1),
        Err(TessellatedError::TooMany {
            entity: 20,
            what: Counted::Triangles,
            count: 2_000_001,
            left: 2_000_000
        })
    );
    // Read, and not closed: they lie on each other.
    let got = read(MAX_TRIANGLES).unwrap();
    assert_eq!(got.triangles.len(), MAX_TRIANGLES);
    assert!(got.closed.is_err());
}

#[test]
fn the_points_of_all_lists_together_have_a_limit() {
    // Two lists of 500,001 points: the second passes the limit, and is not read.
    let points = vec!["( 0. , 0. , 1. )"; 500_001].join(" , ");
    let mut data = String::new();
    for k in 0..2 {
        data += &format!(
            "#2{k}=TRIANGULATED_FACE('',#3{k},500001,(),$,(),((1,2,3)));\
             #3{k}=COORDINATES_LIST('',500001,({points}));"
        );
    }
    let got = read(&loose(MM, "#20,#21", &data)).meshes;
    assert_eq!(got[0].mesh.as_ref().unwrap().triangles.len(), 1);
    assert_eq!(
        got[1].mesh,
        Err(TessellatedError::TooMany {
            entity: 31,
            what: Counted::Points,
            count: 500_001,
            left: 499_999
        })
    );
}

#[test]
fn a_solid_of_too_many_points_leaves_them_to_the_next() {
    // Two lists of 500,001 points in one solid are too many, and neither is read; the face
    // after it has 500,000 of its own, which are not.
    let mut data = String::from("#10=TESSELLATED_SOLID('',(#20,#21),$);");
    for (k, n) in [500_001, 500_001, 500_000].into_iter().enumerate() {
        let points = vec!["(0. ,0. ,1. )"; n].join(" , ");
        data += &format!(
            "#2{k}=TRIANGULATED_FACE('',#3{k},{n},(),$,(),((1,2,3)));\
             #3{k}=COORDINATES_LIST('',{n},({points}));"
        );
    }
    let got = read(&loose(MM, "#10,#22", &data)).meshes;
    assert_eq!(
        got[0].mesh,
        Err(TessellatedError::TooMany {
            entity: 10,
            what: Counted::Points,
            count: 1_000_002,
            left: 1_000_000
        })
    );
    assert_eq!(got[1].mesh.as_ref().unwrap().triangles.len(), 1);
}

#[test]
fn points_that_do_not_read_leave_the_limit_to_the_next() {
    // The first of the two lists of 600,000 points ends with one of two coordinates.
    let mut data = String::new();
    for (k, last) in ["(0. ,0. )", "(0. ,0. ,1. )"].into_iter().enumerate() {
        let points = vec!["(0. ,0. ,1. )"; 599_999].join(" , ");
        data += &format!(
            "#2{k}=TRIANGULATED_FACE('',#3{k},600000,(),$,(),((1,2,3)));\
             #3{k}=COORDINATES_LIST('',600000,({points},{last}));"
        );
    }
    let got = read(&loose(MM, "#20,#21", &data)).meshes;
    assert_eq!(
        got[0].mesh,
        Err(TessellatedError::Malformed {
            entity: 30,
            what: Malformed::Coordinate
        })
    );
    assert_eq!(got[1].mesh.as_ref().unwrap().triangles.len(), 1);
}

#[test]
fn a_list_too_far_out_in_one_unit_reads_in_a_smaller_one() {
    // One list with a point at 1e8: 1e9 mm in centimetres is refused, 1e8 mm is not. The
    // faces are read by their ids, so the one that is refused is first.
    let centi = "#1=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.CENTI.,.METRE.));";
    let data = loose(centi, "#20", "")
        + "#5=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNIT_ASSIGNED_CONTEXT((#6))\
           REPRESENTATION_CONTEXT('',''));#6=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));\
           #91=TESSELLATED_SHAPE_REPRESENTATION('',(#21),#5);\
           #20=TRIANGULATED_FACE('',#30,3,(),$,(),((1,2,3)));\
           #21=TRIANGULATED_FACE('',#30,3,(),$,(),((1,2,3)));\
           #30=COORDINATES_LIST('',3,((0.,0.,0.),(1.,0.,0.),(0.,-100000000.,0.)));";
    let got = read(&data).meshes;
    assert_eq!(
        got[0].mesh,
        Err(TessellatedError::Malformed {
            entity: 30,
            what: Malformed::Coordinate
        })
    );
    let points = &got[1].mesh.as_ref().unwrap().positions;
    assert_eq!(points[2].to_array(), [0., -1e8, 0.]);
}

#[test]
fn a_point_too_far_out_is_refused_whatever_the_sign_of_the_scale() {
    let ex = exchange(
        "#20=TRIANGULATED_SURFACE_SET('',#30,3,(),(),((1,2,3)));\
         #30=COORDINATES_LIST('',3,((0.,0.,0.),(1.E300,0.,0.),(0.,1.,0.)));",
    );
    let refused = TessellatedError::Malformed {
        entity: 30,
        what: Malformed::Coordinate,
    };
    for scale in [1.0, -1.0, f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        let got = mesh(&ex, 20, scale, &Document::default());
        assert_eq!(got.unwrap_err(), refused, "{scale}");
    }
}

#[test]
fn a_file_of_meshes_only_says_so() {
    let got = read(&loose(MM, "#10", &box_of_faces(|_| [0.; 3])));
    let said = &got.read.report.warnings;
    assert!(
        said.contains(&ImportWarning::OnlyMeshes { meshes: 1 }),
        "{said:?}"
    );
    assert!(!said.contains(&ImportWarning::NoBodies));
    assert_eq!(
        ImportWarning::OnlyMeshes { meshes: 1 }.to_string(),
        "the file lists no body, only tessellated geometry or point clouds (1)"
    );
}

#[test]
fn units_the_file_does_not_name_are_the_callers_or_a_refusal() {
    let data = "#90=TESSELLATED_SHAPE_REPRESENTATION('',(#10),#2);\
        #2=(GEOMETRIC_REPRESENTATION_CONTEXT(3)REPRESENTATION_CONTEXT('',''));";
    let data = format!("{data}{}", box_of_faces(|_| [0.; 3]));
    let refused = only(&data).mesh.unwrap_err();
    assert!(matches!(
        refused,
        TessellatedError::Units {
            representation: 90,
            ..
        }
    ));
    let opts = ReadOptions::default().assuming_units(Units {
        len: 10.0,
        ..Units::default()
    });
    let got = read_with(&data, &opts, &Stop::new());
    near(volume(got.meshes[0].mesh.as_ref().unwrap()), 6_000.0, 1e-9);
    let assumed = &got.read.report.assumed;
    assert_eq!(assumed.len(), 1);
    assert_eq!(assumed[0].representation, Some(90));
    assert!(assumed[0].which.length && !assumed[0].which.angle);
}

#[test]
fn a_set_stop_reads_no_mesh() {
    let stop = Stop::new();
    stop.set();
    let data = loose(MM, "#10", &box_of_faces(|_| [0.; 3]));
    let got = read_with(&data, &ReadOptions::default(), &stop);
    let e = got.meshes[0].mesh.as_ref().unwrap_err();
    assert_eq!(*e, TessellatedError::Cancelled { entity: 10 });
    assert_eq!(e.kind(), ErrorKind::Cancelled);
}

#[test]
fn only_a_surface_set_is_read_on_its_own() {
    // Callers make bodies of what `tessellated` reads: a solid, shell or face is not among it,
    // nor is anything of a representation it did not look in before. The import has them all.
    let set = "#40=TRIANGULATED_SURFACE_SET('Set',#41,4,(),(),((1,3,2),(1,2,4),(2,3,4),(3,1,4)));\
        #41=COORDINATES_LIST('',4,((0.,0.,0.),(1.,0.,0.),(0.,1.,0.),(0.,0.,1.)));\
        #42=TESSELLATED_SHELL('',(#21),$);\
        #95=(REPRESENTATION('',(#43),#2)SHAPE_REPRESENTATION()TESSELLATED_SHAPE_REPRESENTATION());\
        #43=TESSELLATED_SHELL('',(#22),$);";
    let data = loose(MM, "#10,#40,#42,#24", set) + &box_of_faces(|_| [0.; 3]);
    let got = tessellated(
        &exchange(&data),
        &ReadOptions::default(),
        &Document::default(),
    );
    assert_eq!(
        got.iter().map(|t| t.entity).collect::<Vec<_>>(),
        [10, 24, 40, 42]
    );
    for t in &got {
        match &t.mesh {
            Ok(m) => assert_eq!((t.entity, m.triangles().len()), (40, 4)),
            Err(e) => assert!(
                matches!(e, TessellatedError::Unsupported { entity, .. } if *entity == t.entity),
                "{e:?}"
            ),
        }
    }
    assert!(got[2].mesh.is_ok());
    let meshes = read(&data).meshes;
    assert_eq!(
        meshes.iter().map(|m| m.entity).collect::<Vec<_>>(),
        [10, 40, 42, 43]
    );
    assert!(meshes.iter().all(|m| m.mesh.is_ok()));
}

#[test]
fn what_no_mesh_of_the_read_has_is_said_to_be_unused() {
    let unused = |data: &str| {
        let of = |w: ImportWarning| match w {
            ImportWarning::Unused { what, count, first } => Some((what, count, first)),
            _ => None,
        };
        let warnings = read(data).read.report.warnings;
        warnings.into_iter().filter_map(of).collect::<Vec<_>>()
    };
    // The solid is read, with its faces; its edge and vertex are its faces' points again.
    let edges = "#26=TESSELLATED_EDGE('',#30,$,(1,2));#27=TESSELLATED_VERTEX('',#30,$,1);";
    let solid = box_of_faces(|_| [0.; 3]).replace("#25),$)", "#25,#26,#27),$)") + edges;
    let all = loose(MM, "#10", &solid);
    assert_eq!(read(&all).meshes.len(), 1);
    assert_eq!(unused(&all), []);
    // No representation lists the second shell: it is no mesh, and nobody else says so.
    let shell = "#50=TESSELLATED_SHELL('',(#51),$);\
        #51=TRIANGULATED_FACE('',#30,4,(),$,(),((1,2,3)));";
    let lost = ("tessellated shapes".to_owned(), 1, 50);
    assert_eq!(unused(&(all + shell)), [lost]);
}

/// A set of the part listed beside the set a callout is drawn with, and in it as well, is a mesh:
/// the drawn one takes the place of none.
#[test]
fn a_set_in_what_a_callout_is_drawn_with_is_a_mesh_where_it_is_listed() {
    let data = "#9=COORDINATES_LIST('',3,((0.,0.,0.),(3.,0.,0.),(0.,4.,0.)));\
         #20=TRIANGULATED_SURFACE_SET('s',#9,3,(),(),((1,2,3)));\
         #21=TESSELLATED_GEOMETRIC_SET('note',(#20));\
         #50=TESSELLATED_ANNOTATION_OCCURRENCE('',(),#21);";
    for listed in ["#21,#20", "#20,#21", "#50,#20"] {
        let got = read(&loose(MM, listed, data));
        let ids: Vec<_> = got.meshes.iter().map(|m| m.entity).collect();
        assert_eq!(ids, [20], "{listed}");
    }
}

/// The set a callout is drawn with is no mesh of the part where the representation lists the set
/// itself, simple or complex occurrence, as where it lists the occurrence; a set beside it is.
#[test]
fn what_a_callout_is_drawn_with_is_no_mesh() {
    let set = |id: u64| {
        format!(
            "#{id}=COMPLEX_TRIANGULATED_SURFACE_SET('s',#9,3,(),(),((1,2,3)),());\
             #{}=TESSELLATED_GEOMETRIC_SET('note',(#{id}));",
            id + 1
        )
    };
    let simple = "#50=TESSELLATED_ANNOTATION_OCCURRENCE('',(),#21);";
    let complex = "#50=(ANNOTATION_OCCURRENCE()GEOMETRIC_REPRESENTATION_ITEM()REPRESENTATION_ITEM('')\
         STYLED_ITEM((),#21)TESSELLATED_ANNOTATION_OCCURRENCE());";
    for occurrence in [simple, complex] {
        let data = format!(
            "#9=COORDINATES_LIST('',3,((0.,0.,0.),(3.,0.,0.),(0.,4.,0.)));{}{}{occurrence}",
            set(20),
            set(30)
        );
        for listed in ["#21", "#50"] {
            let got = read(&loose(MM, listed, &data));
            assert!(got.meshes.is_empty(), "{listed}: {:?}", got.meshes);
            assert!(!format!("{:?}", got.read.report).contains("OnlyMeshes"));
            let got = read(&loose(MM, &format!("{listed},#30"), &data));
            let ids: Vec<_> = got.meshes.iter().map(|m| m.entity).collect();
            assert_eq!(ids, [30]);
        }
    }
}

/// A solid of the part stays a mesh where an annotation styles it: no callout reads a solid.
#[test]
fn a_solid_an_annotation_names_is_a_mesh_still() {
    let data = loose(MM, "#10", &box_of_faces(|_| [0.; 3]))
        + "#99=TESSELLATED_ANNOTATION_OCCURRENCE('',(),#10);";
    let ids: Vec<_> = read(&data).meshes.iter().map(|m| m.entity).collect();
    assert_eq!(ids, [10]);
}
