// Written for solidcorex. Apache-2.0.
//! Whole files SolidCraft's tests write by hand or with the exporter and edit: a part in
//! inches with a colour, a hidden body, tessellated parts in an assembly, a void written either
//! way, an inside-out shell, a plate finer than the file states.

use super::*;
use scx_brep::Document;
use scx_make::block;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_step::import;
use scx_step::presentation::presentation;
use scx_step::tessellated::tessellated;
use scx_step::write::{Body, WriteOptions, write_bodies};

const MM: &str = "(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.))";

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// A box from `lo` to `hi`.
fn box_solid(lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let frame = Frame::new(
        Point3::new(lo[0], lo[1], lo[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let size = [hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]].map(mm);
    run(|cx| block(&frame, size, cx)).unwrap().body
}

fn step_of(bodies: &[&Brep]) -> String {
    let items: Vec<Body<'_>> = bodies.iter().map(|b| Body::new("body", b)).collect();
    run(|cx| write_bodies("part", &items, &WriteOptions::default(), cx))
        .unwrap()
        .text
}

fn exchange(text: &str) -> scx_p21::Exchange {
    scx_p21::parse(text).unwrap().exchange
}

/// The style entities of a colour (a styled item #70 of `item`, the colour #77 last).
fn styled(id: u64, item: &str, colour: &str, extra: &str) -> String {
    format!(
        "#{id}=STYLED_ITEM('',(#{}),{item});\n#{}=PRESENTATION_STYLE_ASSIGNMENT((#{}));\n#{}=SURFACE_STYLE_USAGE(.BOTH.,#{});\n#{}=SURFACE_SIDE_STYLE('',(#{}{extra}));\n#{}=SURFACE_STYLE_FILL_AREA(#{});\n#{}=FILL_AREA_STYLE('',(#{}));\n#{}=FILL_AREA_STYLE_COLOUR('',#{});\n#{}={colour};\n",
        id + 1,
        id + 1,
        id + 2,
        id + 2,
        id + 3,
        id + 3,
        id + 4,
        id + 4,
        id + 5,
        id + 5,
        id + 6,
        id + 6,
        id + 7,
        id + 7,
    )
}

/// The cube in a representation #60 of context #20, with `extra` entities after it.
fn cube_file(extra: &str) -> String {
    let mut t = String::from(HEAD);
    t += &cube_entities();
    t += &context(20, MM);
    t += "#60=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#101),#20);\n";
    t += extra;
    t += TAIL;
    t
}

/// SolidCraft `hand_written_part_in_inches_with_colour`: a part written by hand in inches (a
/// CONVERSION_BASED_UNIT of 25.4 mm) with a colour is one body, a cube of volume 25.4^3 mm^3, six
/// faces, named "Cube" in the part "Widget" at the root of the tree, in the colour (1, 0.5, 0),
/// the import warning of nothing.
#[test]
fn hand_written_part_in_inches_with_colour() {
    let mut t = String::from(HEAD);
    t += "#8=PRODUCT_DEFINITION_CONTEXT('part definition',#9,'design');\n#9=APPLICATION_CONTEXT('');\n";
    t += &cube_entities();
    t += &context(
        20,
        "(CONVERSION_BASED_UNIT('INCH',#30)LENGTH_UNIT()NAMED_UNIT(*));\n#30=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#31);\n#31=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.))",
    );
    t += &product(50, "Widget");
    t += "#60=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#101),#20);\n#61=SHAPE_DEFINITION_REPRESENTATION(#54,#62);\n#62=SHAPE_REPRESENTATION('',(),#20);\n#63=SHAPE_REPRESENTATION_RELATIONSHIP('','',#62,#60);\n";
    t += &styled(70, "#101", "COLOUR_RGB('',1.,0.5,0.)", "");
    t += TAIL;
    let ex = exchange(&t);
    let imp = run(|cx| import(&ex, &ReadOptions::default(), cx)).unwrap();
    assert!(
        imp.read.report.warnings.is_empty(),
        "{:?}",
        imp.read.report.warnings
    );
    let b = the_body(&imp, SolidOrSheet::Solid, "cube");
    assert_eq!(b.name, "Cube");
    assert_eq!(b.body.faces().count(), 6);
    assert!(
        rel(vol(&b.body), scx_num::fmath::powi(25.4, 3)) < 1e-9,
        "{}",
        vol(&b.body)
    );
    sound_solid("cube", &b.body);
    let tree = &imp.read.products;
    assert_eq!(tree.parts.len(), 1);
    assert_eq!(tree.parts[0].name, "Widget");
    assert!(
        tree.instances.len() == 1 && tree.instances[0].by.is_none(),
        "a root part is no occurrence"
    );
    assert_eq!(tree.placements_of(101).count(), 1);
    assert_eq!(presentation(&ex).styles[&101].colour, [1.0, 0.5, 0.0]);
}

/// SolidCraft `an_invisibility_record_hides_its_styled_item_and_representation`: a body an
/// INVISIBILITY record names, through its styled item, its representation or a presentation
/// layer it is assigned to, is read hidden; the body is still built, so it can be shown again.
#[test]
fn an_invisibility_record_hides_its_styled_item_and_representation() {
    let hidden = |extra: &str| {
        let t = cube_file(extra);
        let ex = exchange(&t);
        let p = presentation(&ex);
        let imp = run(|cx| import(&ex, &ReadOptions::default(), cx)).unwrap();
        let b = the_body(&imp, SolidOrSheet::Solid, "cube");
        assert!(vol(&b.body) > 0.0, "the hidden body is still modelled");
        p.invisible.contains(&101)
    };
    // A styled item: the record names the item, not the solid it styles.
    assert!(hidden(
        "#70=STYLED_ITEM('',(),#101);\n#459=INVISIBILITY((#70));\n"
    ));
    // A representation: every item it lists is hidden.
    assert!(hidden("#459=INVISIBILITY((#60));\n"));
    // A layer: every item assigned to it is hidden, whether the layer lists the solid or its
    // representation.
    assert!(hidden(
        "#80=PRESENTATION_LAYER_ASSIGNMENT('Hidden parts','',(#101));\n#459=INVISIBILITY((#80));\n"
    ));
    assert!(hidden(
        "#80=PRESENTATION_LAYER_ASSIGNMENT('Hidden parts','',(#60));\n#459=INVISIBILITY((#80));\n"
    ));
    // A layer no INVISIBILITY record names leaves its items shown, and so does a file with none.
    assert!(!hidden(
        "#80=PRESENTATION_LAYER_ASSIGNMENT('Parts','',(#101));\n"
    ));
    assert!(!hidden(""));
}

/// SolidCraft `colour_names_come_in_with_their_colours_and_go_out_again`, the reading half: a
/// colour comes in with its name in the file (a COLOUR_RGB's own, or a pre-defined colour's); an
/// empty name is none; a face's over-riding style names the face's colour; a see-through style
/// keeps its name and gives its opacity. (Making a name safe as a design keeps names, and the
/// export, are the application's.)
#[test]
fn colour_names_come_in_with_their_colours() {
    let style = |items: &str| {
        let ex = exchange(&cube_file(items));
        presentation(&ex)
    };
    let named = |name: &str| {
        style(&styled(
            70,
            "#101",
            &format!("COLOUR_RGB('{name}',1.,0.5,0.)"),
            "",
        ))
        .styles[&101]
            .name
            .clone()
    };
    assert_eq!(named("Steel - Satin").as_deref(), Some("Steel - Satin"));
    assert_eq!(
        named("Opaque(97,69,55)").as_deref(),
        Some("Opaque(97,69,55)")
    );
    assert_eq!(named(""), None);
    // A pre-defined colour is called by its name.
    let red = style(&styled(
        70,
        "#101",
        "DRAUGHTING_PRE_DEFINED_COLOUR('red')",
        "",
    ));
    assert_eq!(
        (red.styles[&101].colour, red.styles[&101].name.as_deref()),
        ([1.0, 0.0, 0.0], Some("red"))
    );
    // A see-through colour keeps its name.
    let glass = style(
        &(styled(70, "#101", "COLOUR_RGB('Smoked',0.4,0.4,0.4)", ",#90")
            + "#90=SURFACE_STYLE_TRANSPARENT(0.5);\n"),
    );
    let s = &glass.styles[&101];
    assert_eq!((s.opacity, s.name.as_deref()), (Some(0.5), Some("Smoked")));
    // A face over-ridden by a style of its own: its colour is named as the file names it.
    let cube = cube_entities();
    let face: u64 = cube
        .split('\n')
        .find(|l| l.contains("=ADVANCED_FACE("))
        .and_then(|l| l.split('=').next())
        .unwrap()
        .trim_start_matches('#')
        .parse()
        .unwrap();
    let both = style(
        &(styled(70, "#101", "COLOUR_RGB('Body grey',0.5,0.5,0.5)", "")
            + &styled(80, &format!("#{face}"), "COLOUR_RGB('Accent',0.,0.,1.)", "")),
    );
    assert_eq!(both.styles[&101].name.as_deref(), Some("Body grey"));
    assert_eq!(
        (
            both.styles[&face].colour,
            both.styles[&face].name.as_deref()
        ),
        ([0.0, 0.0, 1.0], Some("Accent"))
    );
}

/// The two-instance assembly with a tetrahedron (item `item`) in place of the second block, at
/// 100 mm rotated, its mesh read and placed by its instance.
fn tetrahedron_placed(item: &str) -> (scx_mesh::TriMesh, scx_step::Instance) {
    let ex = exchange(&tessellated_assembly(item));
    let mut found = tessellated(&ex, &ReadOptions::default(), &Document::default());
    assert_eq!(found.len(), 1);
    let t = found.remove(0);
    assert_eq!(t.name, "");
    let imp = run(|cx| import(&ex, &ReadOptions::default(), cx)).unwrap();
    let tree = &imp.read.products;
    let part = tree
        .parts
        .iter()
        .position(|p| p.name == "Tetrahedron")
        .unwrap();
    let inst = tree
        .instances
        .iter()
        .find(|i| i.part == part)
        .unwrap()
        .clone();
    (t.mesh.unwrap(), inst)
}

/// SolidCraft `ap242_tessellated_part_keeps_assembly_placement`: an AP242 tessellated tetrahedron
/// (a centimetre one) used by an assembly occurrence reads as a closed mesh of four triangles
/// that its instance's placement carries to the box [90, 100] x [0, 10] x [0, 10] mm.
#[test]
fn ap242_tessellated_part_keeps_assembly_placement() {
    let (mesh, inst) = tetrahedron_placed(TETRAHEDRON);
    assert_eq!(mesh.triangles().len(), 4);
    mesh.check_closed().unwrap();
    let world = inst
        .world
        .placed()
        .expect("the occurrence places the tetrahedron");
    let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for p in mesh.positions() {
        let q = world.apply(*p);
        for (k, c) in [q.x, q.y, q.z].into_iter().enumerate() {
            lo[k] = lo[k].min(c);
            hi[k] = hi[k].max(c);
        }
    }
    for k in 0..3 {
        assert!(
            (lo[k] - [90.0, 0.0, 0.0][k]).abs() < 1e-9
                && (hi[k] - [100.0, 10.0, 10.0][k]).abs() < 1e-9,
            "{lo:?} {hi:?}"
        );
    }
}

/// SolidCraft `ap242_tessellated_part_maps_coordinate_indices`: with a `pnindex` of (2, 3, 4, 5) into
/// a five-point list whose first point is a stray (50, 50, 50), the triangles read through the
/// index: a tetrahedron of volume 1000/6 mm^3 in the same box.
#[test]
fn ap242_tessellated_part_maps_coordinate_indices() {
    let item = TETRAHEDRON.replace("4,(),()", "4,(),(2,3,4,5)");
    let text = tessellated_assembly(&item).replace(
        "COORDINATES_LIST('',4,(",
        "COORDINATES_LIST('',5,((50.,50.,50.),",
    );
    let ex = exchange(&text);
    let found = tessellated(&ex, &ReadOptions::default(), &Document::default());
    assert_eq!(found.len(), 1);
    let mesh = found[0].mesh.as_ref().unwrap();
    assert_eq!(mesh.triangles().len(), 4);
    mesh.check_closed().unwrap();
    let mut volume = 0.0;
    for tri in mesh.triangles() {
        let [a, b, c] = tri.map(|v| mesh.positions()[v.index()]);
        volume += (a - Point3::ORIGIN).dot((b - Point3::ORIGIN).cross(c - Point3::ORIGIN)) / 6.0;
    }
    assert!(rel(volume, 1000.0 / 6.0) < 1e-8, "{volume}");
    assert!(
        mesh.positions()
            .iter()
            .all(|p| p.x.max(p.y).max(p.z) <= 10.0 + 1e-9),
        "the stray point is not used"
    );
}

/// SolidCraft `ap242_unreadable_tessellation_warns_with_product_name`: a tessellation that cannot
/// be read (a triangle index of 0 or past the points, a point count past the cap, a pnindex that
/// names no point, a complex set, a coordinate past the cap) gives no mesh and names its cause,
/// and the rest of the file (the block) still imports.
#[test]
fn ap242_unreadable_tessellation_is_refused_by_name() {
    let text = tessellated_assembly(TETRAHEDRON);
    for text in [
        text.replace("(1,3,2)", "(0,3,2)"),
        text.replace("(1,3,2)", "(999999999999,3,2)"),
        text.replace("4,(),()", "1000001,(),()"),
        text.replace("4,(),()", "4,(),(1,2,3,9)"),
        text.replace(
            "TRIANGULATED_SURFACE_SET",
            "COMPLEX_TRIANGULATED_SURFACE_SET",
        ),
        text.replace("COORDINATES_LIST('',4", "COORDINATES_LIST('',1000001"),
        text.replace("(0.,0.,1.)));", "(0.,0.,1.E100)));"),
    ] {
        let ex = exchange(&text);
        let found = tessellated(&ex, &ReadOptions::default(), &Document::default());
        assert_eq!(found.len(), 1, "{text}");
        assert!(found[0].mesh.is_err(), "{:?}", found[0].mesh);
        let imp = run(|cx| import(&ex, &ReadOptions::default(), cx)).unwrap();
        assert_eq!(imp.built.len(), 1, "the block still imports");
    }
}

/// SolidCraft `a_void_reads_as_a_cavity_whichever_way_its_shell_flag_points`: a block with a
/// closed cavity, written as BREP_WITH_VOIDS. scx writes the void's shell facing into the cavity
/// with ORIENTED_CLOSED_SHELL `.T.`; some exporters write the same faces with `.F.` (#3730), which
/// would turn the void inside out and add its volume. Either way the cavity is taken out.
#[test]
fn a_void_reads_as_a_cavity_whichever_way_its_shell_flag_points() {
    let block = box_solid([0.0; 3], [40.0, 30.0, 12.5]);
    let cavity = box_solid([10.0, 12.0, 4.0], [30.0, 18.0, 9.0]);
    let hollow =
        run(|cx| scx_boolean::boolean(&block, &cavity, scx_boolean::BooleanOp::Subtract, cx))
            .unwrap()
            .body;
    let want = 40.0 * 30.0 * 12.5 - 20.0 * 6.0 * 5.0;
    assert!(rel(vol(&hollow), want) < 1e-9);
    let text = step_of(&[&hollow]);
    let flag = |t: &str| {
        t.lines()
            .filter(|l| l.contains("ORIENTED_CLOSED_SHELL"))
            .map(str::to_owned)
            .collect::<Vec<_>>()
    };
    let written = flag(&text);
    assert!(
        written.len() == 1 && written[0].ends_with(".T.);"),
        "{written:?}"
    );
    let flipped = text.replace(&written[0], &written[0].replace(".T.);", ".F.);"));
    for t in [text, flipped] {
        let imp = read_text(&t);
        let b = the_body(&imp, SolidOrSheet::Solid, &format!("{:?}", flag(&t)));
        assert!(
            rel(vol(&b.body), want) < 1e-6,
            "{:?}: volume {} vs {want}",
            flag(&t),
            vol(&b.body)
        );
        sound_solid("hollow block", &b.body);
    }
}

/// SolidCraft `an_inside_out_closed_solid_is_imported_facing_out` (#21738): a closed shell written
/// consistently, but facing inward (every face's sense and its bound's orientation reversed, so
/// the loops stay counter-clockwise on the faces and none is turned over), is an inside-out
/// solid. The import turns the shell outward: volume 6000 mm^3, a point inside the box inside.
#[test]
fn an_inside_out_closed_solid_is_imported_facing_out() {
    let block = box_solid([0.0; 3], [10.0, 20.0, 30.0]);
    let text = step_of(&[&block]);
    let mut turned = 0;
    let swap = |line: &str, from: &str, to: &str| {
        line.strip_suffix(from).map(|head| format!("{head}{to}"))
    };
    let mut inverted: Vec<String> = Vec::new();
    for line in text.lines() {
        let faces = line.contains("ADVANCED_FACE")
            || line.contains("FACE_OUTER_BOUND")
            || line.contains("FACE_BOUND(");
        let swapped = if faces {
            swap(line, ".T.);", ".F.);").or_else(|| swap(line, ".F.);", ".T.);"))
        } else {
            None
        };
        turned += usize::from(swapped.is_some());
        inverted.push(swapped.unwrap_or_else(|| line.to_owned()));
    }
    assert_eq!(turned, 12, "every face's sense and its bound were turned");
    let inverted = inverted.join("\n") + "\n";
    for t in [&text, &inverted] {
        let imp = read_text(t);
        let b = the_body(&imp, SolidOrSheet::Solid, "box");
        assert!(rel(vol(&b.body), 6000.0) < 1e-6, "volume {}", vol(&b.body));
        sound_solid("box", &b.body);
        let class = |p: [f64; 3]| {
            scx_bodyq::classify_point(
                &b.body,
                Point3::new(p[0], p[1], p[2]),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
        };
        assert_ne!(
            class([5.0, 10.0, 15.0]),
            scx_bodyq::PointClass::In(scx_brep::RegionId::OUTSIDE),
            "inside the box"
        );
        assert_eq!(
            class([50.0, 10.0, 15.0]),
            scx_bodyq::PointClass::In(scx_brep::RegionId::OUTSIDE)
        );
    }
}
