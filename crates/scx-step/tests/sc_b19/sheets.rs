// Written for solidcorex. Apache-2.0.
//! Surface models and shells the file leaves open: SolidCraft's tests of a model with a closed
//! shell beside a sheet, sheets on one edge, and a cube written without its top.

use super::*;
use scx_step::Note;

/// The unit square sheet at z = 5 (one face, #866) as the entities of a surface model's open
/// shell #130, the corners at #800.
fn unit_sheet() -> String {
    let mut t = String::new();
    let corners = [(0, 0), (1, 0), (1, 1), (0, 1)];
    for (i, (x, y)) in corners.iter().enumerate() {
        t += &format!(
            "#{}=CARTESIAN_POINT('',({x}.,{y}.,5.));\n#{}=VERTEX_POINT('',#{});\n",
            800 + i,
            810 + i,
            800 + i
        );
    }
    let mut oes = Vec::new();
    for i in 0..4 {
        let (a, b) = (corners[i], corners[(i + 1) % 4]);
        t += &format!(
            "#{}=DIRECTION('',({}.,{}.,0.));\n#{}=VECTOR('',#{},1.);\n",
            820 + 2 * i,
            b.0 - a.0,
            b.1 - a.1,
            821 + 2 * i,
            820 + 2 * i
        );
        t += &format!("#{}=LINE('',#{},#{});\n", 830 + i, 800 + i, 821 + 2 * i);
        t += &format!(
            "#{}=EDGE_CURVE('',#{},#{},#{},.T.);\n",
            840 + i,
            810 + i,
            810 + (i + 1) % 4,
            830 + i
        );
        t += &format!("#{}=ORIENTED_EDGE('',*,*,#{},.T.);\n", 850 + i, 840 + i);
        oes.push(format!("#{}", 850 + i));
    }
    t += &format!(
        "#860=EDGE_LOOP('',({}));\n#861=FACE_OUTER_BOUND('',#860,.T.);\n",
        oes.join(",")
    );
    t += "#862=CARTESIAN_POINT('',(0.,0.,5.));\n#863=DIRECTION('',(0.,0.,1.));\n#864=AXIS2_PLACEMENT_3D('',#862,#863,$);\n#865=PLANE('',#864);\n";
    t += "#866=ADVANCED_FACE('',(#861),#865,.T.);\n#130=OPEN_SHELL('',(#866));\n";
    t
}

const MM: &str = "(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.))";

/// SolidCraft `a_surface_models_closed_shell_beside_a_sheet_is_a_solid_of_its_own` (Poppy
/// Humanoid's thighs: the part, and a sheet on it): a surface model of a closed shell and an
/// open one beside it comes in as two bodies, the closed shell a solid of its own (volume 1), the
/// open one a one-face sheet.
#[test]
#[ignore = "PF3095: scx reads a surface model's closed shell and its open shell as one sheet body, not a solid and a sheet"]
fn a_surface_models_closed_shell_beside_a_sheet_is_a_solid_of_its_own() {
    let mut t = String::from(HEAD);
    t += &cube_entities();
    t += &unit_sheet();
    t += "#110=SHELL_BASED_SURFACE_MODEL('Thigh',(#100,#130));\n";
    t += &context(20, MM);
    t += "#60=MANIFOLD_SURFACE_SHAPE_REPRESENTATION('',(#110),#20);\n";
    t += TAIL;
    let imp = read_text(&t);
    assert!(imp.unbuilt.is_empty(), "{:?}", imp.unbuilt);
    assert_eq!(
        imp.built.len(),
        2,
        "{:?}",
        imp.built
            .iter()
            .map(|b| (b.kind, b.body.faces().count()))
            .collect::<Vec<_>>()
    );
    let solid = imp
        .built
        .iter()
        .find(|b| b.kind == SolidOrSheet::Solid)
        .unwrap();
    let sheet = imp
        .built
        .iter()
        .find(|b| b.kind == SolidOrSheet::Sheet)
        .unwrap();
    assert_eq!(solid.body.faces().count(), 6);
    assert!(rel(vol(&solid.body), 1.0) < 1e-9);
    sound_solid("the closed shell", &solid.body);
    assert_eq!(sheet.body.faces().count(), 1);
    assert!(rel(surface_area(&sheet.body), 1.0) < 1e-9);
}

/// SolidCraft `a_surface_model_of_open_shells_one_closed_beside_a_turned_sheet_imports`: a surface
/// model whose shells are all OPEN_SHELLs, one of them closed all the same (a unit cube) beside a
/// sheet of two faces, the first used against its plane (as SolidWorks 2011 wrote a vendor part).
/// The model comes in as one body of all its eight faces, each the file's face it was, of area 8.
#[test]
fn a_surface_model_of_open_shells_one_closed_beside_a_turned_sheet_imports() {
    let mut t = String::from(HEAD);
    t += &cube_entities().replace("#100=CLOSED_SHELL", "#100=OPEN_SHELL");
    // Two unit squares at z = 5 sharing the edge x = 1, both facing +z: the first on a plane
    // facing -z used against it, the second on a plane facing +z.
    let corners = [(0, 0), (1, 0), (2, 0), (2, 1), (1, 1), (0, 1)];
    for (i, (x, y)) in corners.iter().enumerate() {
        t += &format!(
            "#{}=CARTESIAN_POINT('',({x}.,{y}.,5.));\n#{}=VERTEX_POINT('',#{});\n",
            800 + i,
            810 + i,
            800 + i
        );
    }
    let edges = [(0, 1), (1, 4), (4, 5), (5, 0), (1, 2), (2, 3), (3, 4)];
    for (k, (a, b)) in edges.iter().enumerate() {
        let (p, q) = (corners[*a], corners[*b]);
        t += &format!(
            "#{}=DIRECTION('',({}.,{}.,0.));\n#{}=VECTOR('',#{},1.);\n",
            900 + 2 * k,
            q.0 - p.0,
            q.1 - p.1,
            901 + 2 * k,
            900 + 2 * k
        );
        t += &format!(
            "#{}=LINE('',#{},#{});\n#{}=EDGE_CURVE('',#{},#{},#{},.T.);\n",
            820 + k,
            800 + a,
            901 + 2 * k,
            830 + k,
            810 + a,
            810 + b,
            820 + k
        );
    }
    let faces: [(&[(usize, bool)], i32, &str); 2] = [
        (&[(0, true), (1, true), (2, true), (3, true)], -1, ".F."),
        (&[(4, true), (5, true), (6, true), (1, false)], 1, ".T."),
    ];
    for (f, (lp, nz, sense)) in faces.iter().enumerate() {
        let base = 940 + 20 * f;
        let oes: Vec<String> = lp
            .iter()
            .enumerate()
            .map(|(j, (e, fwd))| {
                t += &format!(
                    "#{}=ORIENTED_EDGE('',*,*,#{},{});\n",
                    base + j,
                    830 + e,
                    if *fwd { ".T." } else { ".F." }
                );
                format!("#{}", base + j)
            })
            .collect();
        t += &format!(
            "#{}=EDGE_LOOP('',({}));\n#{}=FACE_OUTER_BOUND('',#{},.T.);\n",
            base + 5,
            oes.join(","),
            base + 6,
            base + 5
        );
        t += &format!(
            "#{}=CARTESIAN_POINT('',(0.,0.,5.));\n#{}=DIRECTION('',(0.,0.,{nz}.));\n",
            base + 7,
            base + 8
        );
        t += &format!(
            "#{}=AXIS2_PLACEMENT_3D('',#{},#{},$);\n#{}=PLANE('',#{});\n",
            base + 9,
            base + 7,
            base + 8,
            base + 10,
            base + 9
        );
        t += &format!(
            "#{}=ADVANCED_FACE('',(#{}),#{},{sense});\n",
            base + 11,
            base + 6,
            base + 10
        );
    }
    t += "#130=OPEN_SHELL('',(#951,#971));\n#110=SHELL_BASED_SURFACE_MODEL('Bracket',(#130,#100));\n";
    t += &context(20, MM);
    t += "#60=MANIFOLD_SURFACE_SHAPE_REPRESENTATION('',(#110),#20);\n";
    t += TAIL;
    let imp = read_text(&t);
    let b = the_body(&imp, SolidOrSheet::Sheet, "the model");
    assert_eq!(b.body.faces().count(), 8);
    // Each face is the file's face it was.
    let mut origin: Vec<u64> = b.faces.iter().map(|(e, _)| *e).collect();
    origin.sort_unstable();
    assert_eq!(origin, [411, 431, 451, 471, 491, 511, 951, 971]);
    assert!(
        rel(surface_area(&b.body), 8.0) < 1e-9,
        "area {}",
        surface_area(&b.body)
    );
}

/// SolidCraft `a_surface_model_with_an_edge_of_two_faces_still_imports_as_one_open_body`: two
/// sheets sharing an edge are one open body of two faces.
#[test]
fn a_surface_model_with_an_edge_of_two_faces_still_imports_as_one_open_body() {
    let imp = read_text(&sheets_on_one_edge(&[[1.0, 0.0], [0.0, 1.0]]));
    let b = the_body(&imp, SolidOrSheet::Sheet, "two sheets");
    assert_eq!(b.body.faces().count(), 2);
    assert!(rel(surface_area(&b.body), 200.0) < 1e-9);
    assert!(
        !b.notes
            .iter()
            .any(|n| matches!(n, Note::CopiesJoined { .. })),
        "{:?}",
        b.notes
    );
}

/// SolidCraft `a_surface_model_with_an_edge_of_three_faces_imports_as_one_open_body`: sheets
/// standing on one edge, three of them (a "T"): the edge has three face uses, which an open
/// body may have, so the model is one open body with every face, not refused. The shared edge
/// is kept for two of the uses and the third has a copy of its own, with the same curve and the
/// same vertices: nine outer edges, the shared one and the copy, eleven in all.
#[test]
#[ignore = "PF3094: scx-step refuses an edge of three faces (NonManifold)"]
fn a_surface_model_with_an_edge_of_three_faces_imports_as_one_open_body() {
    let imp = read_text(&sheets_on_one_edge(&[[1.0, 0.0], [-1.0, 0.0], [0.0, 1.0]]));
    let b = the_body(&imp, SolidOrSheet::Sheet, "three sheets");
    assert_eq!(b.body.faces().count(), 3);
    assert!(rel(surface_area(&b.body), 300.0) < 1e-9);
    assert_eq!(b.body.edges().count(), 11);
    // The axial edges: the first two uses keep the edge, the third has the copy to itself.
    let axial: Vec<usize> = b
        .body
        .edges()
        .filter(|e| {
            [e.start(), e.end()].iter().all(|v| {
                let p = v.point();
                p.x.abs() < 1e-9 && p.y.abs() < 1e-9
            })
        })
        .map(|e| e.fins().len())
        .collect();
    let mut counts = axial.clone();
    counts.sort_unstable();
    assert_eq!(counts, [1, 2], "{axial:?}");
}

/// SolidCraft `an_open_shell_the_sewing_leaves_open_is_read_as_a_sheet_with_all_its_faces`: a
/// solid whose shell the file leaves open (a unit cube written without its top face, as a
/// MANIFOLD_SOLID_BREP of a CLOSED_SHELL) is read as one sheet with all five of its faces, area 5
/// (each unit face once), and says it came in as surfaces.
#[test]
fn an_open_shell_the_sewing_leaves_open_is_read_as_a_sheet_with_all_its_faces() {
    let cube = cube_entities();
    assert!(cube.contains("#431,"), "the cube's top face");
    let mut t = String::from(HEAD);
    t += &cube.replacen("#431,", "", 1);
    t += &context(10, MM);
    t += "#9=ADVANCED_BREP_SHAPE_REPRESENTATION('Box',(#101),#10);\n";
    t += TAIL;
    let imp = import_with(&t, &ReadOptions::default().keeping_refused_as_surfaces());
    let b = the_body(&imp, SolidOrSheet::Sheet, "the open box");
    assert_eq!(b.body.faces().count(), 5);
    assert!(
        rel(surface_area(&b.body), 5.0) < 1e-9,
        "{}",
        surface_area(&b.body)
    );
    assert!(b.surfaces.is_some(), "it comes in as surfaces and says so");
}
