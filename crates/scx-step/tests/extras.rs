// Written for solidcorex. Apache-2.0.
//! The STEP import extras (PT29): tessellated geometry, styles and layers, and the
//! import-time heal, each against what the hand-written file states.

#![allow(
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use scx_brep::op::PlainCx;
use std::collections::BTreeSet;

use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_num::budget::Stop;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_p21::{Exchange, parse};
use scx_step::presentation::presentation;
use scx_step::tessellated::{Malformed, TessellatedError, tessellated};
use scx_step::write::{Body, WriteOptions, write_bodies};
use scx_step::{Note, ReadOptions, import};

fn exchange(data: &str) -> Exchange {
    let t = format!(
        "ISO-10303-21;\nHEADER;FILE_DESCRIPTION(('t'),'2;1');FILE_NAME('t','',(''),(''),'','','');\
         FILE_SCHEMA(('AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF'));ENDSEC;\nDATA;\n{data}\nENDSEC;\nEND-ISO-10303-21;\n"
    );
    match parse(&t) {
        Ok(p) => p.exchange,
        Err(e) => panic!("{}\n{t}", e.one_line()),
    }
}

/// A context #100 in metres, and a tessellated representation #90 of `items`.
fn in_metres(items: &str) -> String {
    format!(
        "#1=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT($,.METRE.));\
         #100=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNIT_ASSIGNED_CONTEXT((#1))\
         REPRESENTATION_CONTEXT('',''));\
         #90=TESSELLATED_SHAPE_REPRESENTATION('',({items}),#100);"
    )
}

/// The octahedron's six corners, in metres.
const CORNERS: [[f64; 3]; 6] = [
    [0.01, 0.0, 0.0],
    [-0.01, 0.0, 0.0],
    [0.0, 0.01, 0.0],
    [0.0, -0.01, 0.0],
    [0.0, 0.0, 0.01],
    [0.0, 0.0, -0.01],
];

/// Its eight faces, 1-based, outward.
const FACES: &str = "(1,3,5),(3,2,5),(2,4,5),(4,1,5),(3,1,6),(2,3,6),(4,2,6),(1,4,6)";

fn coords(points: &[[f64; 3]]) -> String {
    points
        .iter()
        .map(|p| format!("({:?},{:?},{:?})", p[0], p[1], p[2]))
        .collect::<Vec<_>>()
        .join(",")
}

fn read(data: &str) -> Vec<scx_step::tessellated::Tessellated> {
    tessellated(
        &exchange(data),
        &ReadOptions::default(),
        &Document::default(),
    )
}

#[test]
fn a_triangulated_set_reads_as_its_closed_mesh_in_millimetres() {
    let data = format!(
        "{}#10=TRIANGULATED_SURFACE_SET('octa',#11,6,(),(),({FACES}));\
         #11=COORDINATES_LIST('',6,({}));",
        in_metres("#10"),
        coords(&CORNERS)
    );
    let t = read(&data);
    assert_eq!(t.len(), 1);
    assert_eq!((t[0].entity, t[0].representation), (10, 90));
    assert_eq!(t[0].name, "octa");
    let m = t[0].mesh.as_ref().unwrap();
    assert_eq!(m.triangles().len(), 8);
    m.check_closed().unwrap();
    // The positions are the file's corners scaled from metres.
    let got: BTreeSet<[u64; 3]> = m
        .positions()
        .iter()
        .map(|p| [p.x.to_bits(), p.y.to_bits(), p.z.to_bits()])
        .collect();
    let want: BTreeSet<[u64; 3]> = CORNERS
        .iter()
        .map(|c| c.map(|x| (x * 1000.0).to_bits()))
        .collect();
    assert_eq!(got, want);
    // Each triangle turns outward: its normal points away from the centre.
    for tri in m.triangles() {
        let [a, b, c] = tri.map(|v| m.positions()[v.index()]);
        let n = (b - a).cross(c - a);
        assert!(n.dot(a - Point3::ORIGIN) > 0.0);
    }
}

#[test]
fn an_index_list_maps_triangle_corners_through_it() {
    // The coordinates list each corner twice; pnindex picks the second copies.
    let mut doubled = CORNERS.to_vec();
    doubled.extend_from_slice(&CORNERS);
    let data = format!(
        "{}#10=TRIANGULATED_SURFACE_SET('',#11,6,(),(7,8,9,10,11,12),({FACES}));\
         #11=COORDINATES_LIST('',12,({}));",
        in_metres("#10"),
        coords(&doubled)
    );
    let t = read(&data);
    let m = t[0].mesh.as_ref().unwrap();
    assert_eq!((m.positions().len(), m.triangles().len()), (6, 8));
    m.check_closed().unwrap();
}

#[test]
fn bad_indices_counts_and_kinds_are_refused() {
    let set = |pnmax: u32, pnindex: &str, faces: &str| {
        format!(
            "{}#10=TRIANGULATED_SURFACE_SET('',#11,{pnmax},(),({pnindex}),({faces}));\
             #11=COORDINATES_LIST('',6,({}));",
            in_metres("#10"),
            coords(&CORNERS)
        )
    };
    let what = |data: &str| match &read(data)[0].mesh {
        Err(TessellatedError::Malformed { what, .. }) => *what,
        other => panic!("{other:?}"),
    };
    assert_eq!(what(&set(6, "", "(1,2,7)")), Malformed::Index);
    assert_eq!(what(&set(6, "", "(0,2,3)")), Malformed::Index);
    assert_eq!(what(&set(6, "", "(1,2)")), Malformed::Triangle);
    assert_eq!(what(&set(6, "", "")), Malformed::TriangleCount);
    assert_eq!(what(&set(5, "", FACES)), Malformed::IndexCount);
    assert_eq!(what(&set(2, "1,9", FACES)), Malformed::Index);
    let face = format!(
        "{}#10=TRIANGULATED_FACE('',#11,6,(),$,(),((1,3,5)));\
         #11=COORDINATES_LIST('',6,({}));",
        in_metres("#10"),
        coords(&CORNERS)
    );
    assert!(matches!(
        &read(&face)[0].mesh,
        Err(TessellatedError::Unsupported { kind, .. }) if kind == "TRIANGULATED_FACE"
    ));
}

#[test]
fn styles_layers_and_invisibility_read_as_the_file_states() {
    let data = "#10=CARTESIAN_POINT('',(0.,0.,0.));#11=CARTESIAN_POINT('',(1.,0.,0.));\
        #12=CARTESIAN_POINT('',(2.,0.,0.));#13=CARTESIAN_POINT('',(3.,0.,0.));\
        #20=STYLED_ITEM('',(#21),#10);\
        #21=PRESENTATION_STYLE_ASSIGNMENT((#30,#22));\
        #30=CURVE_STYLE('',$,$,#31);#31=COLOUR_RGB('',1.,0.,0.);\
        #22=SURFACE_STYLE_USAGE(.BOTH.,#23);#23=SURFACE_SIDE_STYLE('',(#24,#27));\
        #24=SURFACE_STYLE_FILL_AREA(#25);#25=FILL_AREA_STYLE('',(#26));\
        #26=FILL_AREA_STYLE_COLOUR('',#28);#28=COLOUR_RGB('steel',0.2,0.4,0.6);\
        #27=SURFACE_STYLE_RENDERING_WITH_PROPERTIES(.NORMAL_SHADING.,#28,(#29));\
        #29=SURFACE_STYLE_TRANSPARENT(0.25);\
        #40=STYLED_ITEM('',(#41),#11);#41=PRESENTATION_STYLE_ASSIGNMENT((#42));\
        #42=SURFACE_STYLE_USAGE(.BOTH.,#43);#43=SURFACE_SIDE_STYLE('',(#44));\
        #44=SURFACE_STYLE_FILL_AREA(#45);#45=FILL_AREA_STYLE('',(#46));\
        #46=FILL_AREA_STYLE_COLOUR('',#47);#47=DRAUGHTING_PRE_DEFINED_COLOUR('cyan');\
        #50=PRESENTATION_LAYER_ASSIGNMENT('hidden','aux',(#51));#51=STYLED_ITEM('',(),#12);\
        #60=SHAPE_REPRESENTATION('',(#13),#100);#100=REPRESENTATION_CONTEXT('','');\
        #70=INVISIBILITY((#50,#60));";
    let p = presentation(&exchange(data));
    let s = &p.styles[&10];
    assert_eq!(s.colour, [0.2, 0.4, 0.6]);
    assert_eq!(s.name.as_deref(), Some("steel"));
    assert_eq!(s.opacity, Some(0.75));
    let c = &p.styles[&11];
    assert_eq!(c.colour, [0.0, 1.0, 1.0]);
    assert_eq!(c.name.as_deref(), Some("cyan"));
    assert_eq!(c.opacity, None);
    assert_eq!(p.styles.len(), 2);
    assert_eq!(p.layers.len(), 1);
    let l = &p.layers[0];
    assert_eq!(
        (l.entity, l.name.as_str(), l.description.as_str()),
        (50, "hidden", "aux")
    );
    assert_eq!(l.items, vec![12]);
    assert_eq!(p.invisible, BTreeSet::from([12, 13]));
}

#[test]
fn healing_leaves_a_clean_body_as_built() {
    let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let at = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let body = scx_make::block(
        &at,
        [1.0, 2.0, 3.0].map(Length::from_mm),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let w = write_bodies(
        "part",
        &[Body::new("block", &body)],
        &WriteOptions::default(),
        &mut cx,
    )
    .unwrap();
    let ex = parse(&w.into_parts().0.text).unwrap().exchange;
    let plain = import(&ex, &ReadOptions::default(), &mut cx).unwrap();
    let healed = import(&ex, &ReadOptions::default().healing(), &mut cx).unwrap();
    let (p, h) = (&plain.built[0], &healed.built[0]);
    assert!(h.findings.list.is_empty());
    assert!(!h.notes.iter().any(|n| matches!(n, Note::Healed { .. })));
    assert_eq!((h.faces.len(), h.edges.len(), h.vertices.len()), (6, 12, 8));
    assert_eq!(
        (h.faces.clone(), h.edges.clone(), h.vertices.clone()),
        (p.faces.clone(), p.edges.clone(), p.vertices.clone())
    );
}

/// An invisible representation hides its items whatever kind of shape representation it is; a
/// draughting model is a view, and what it shows is not hidden with it.
#[test]
fn an_invisible_representation_of_any_kind_hides_its_items() {
    let hidden = |rep: &str| {
        let data = format!("#60={rep};#70=INVISIBILITY((#60));");
        presentation(&exchange(&data)).invisible
    };
    for rep in [
        "SHAPE_REPRESENTATION('',(#13),#100)",
        "TESSELLATED_SHAPE_REPRESENTATION_WITH_ACCURACY_PARAMETERS('',(#13),#100,(0.1))",
        "(REPRESENTATION('',(#13),#100)SHAPE_REPRESENTATION()TESSELLATED_SHAPE_REPRESENTATION())",
    ] {
        assert_eq!(hidden(rep), BTreeSet::from([13]), "{rep}");
    }
    for rep in [
        "DRAUGHTING_MODEL('',(#13),#100)",
        "(CHARACTERIZED_OBJECT(*,*)CHARACTERIZED_REPRESENTATION()DRAUGHTING_MODEL()REPRESENTATION('',(#13),#100))",
    ] {
        assert_eq!(hidden(rep), BTreeSet::from([60]), "{rep}");
    }
}
