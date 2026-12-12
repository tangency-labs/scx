// Written for solidcorex. Apache-2.0.
//! A face written as a 7 mm high, 6 mm wide strip on a large cylinder (SolidCraft's shallow
//! cylinder patches): its outer bound, not the surface's sense, says which side the face is, and
//! it meshes to the strip's 42 mm^2 within a few millimetres of where the file puts it.

use super::*;

/// The strip of the file as one sheet face; its mesh at `chord`, with and without the display
/// angle, holds the strip's area (6 * 7 mm^2), its box (under 10 mm across) and its normals
/// (towards +x: the loop says which side the face looks from, whatever the file's sense).
#[track_caller]
fn assert_strip(text: &str, what: &str, normals_out: bool, tol: f64) -> (Import, Vec<Mesh>) {
    let imp = read_text(text);
    let b = the_body(&imp, SolidOrSheet::Sheet, what);
    assert_eq!(b.body.faces().count(), 1, "{what}");
    let mut meshes = Vec::new();
    for angle in [None, Some(DISPLAY_ANGLE), Some(DISPLAY_ANGLE), None] {
        let m = mesh_of(&b.body, 0.01, angle);
        assert!(!m.triangles.is_empty(), "{what}");
        assert!(mesh_diagonal(&m) < 10.0, "{what}: {}", mesh_diagonal(&m));
        assert!(
            (mesh_area(&m) - 42.0).abs() < tol,
            "{what}: area {}",
            mesh_area(&m)
        );
        if normals_out {
            assert!(
                m.normals.iter().flatten().all(|n| n.x > 0.99),
                "{what}: the loop determines the face normal"
            );
        }
        meshes.push(m);
    }
    (imp, meshes)
}

/// SolidCraft `explicit_outer_bound_keeps_shallow_cylinder_patch_trimmed` (#1974): a strip on a
/// 3 m or a 189 m radius cylinder, its one bound explicitly the outer one and the face's sense
/// either way, is one open face of 42 mm^2.
#[test]
fn explicit_outer_bound_keeps_shallow_cylinder_patch_trimmed() {
    for (sense, radius) in [
        (true, 3000.),
        (false, 3000.),
        (true, 188_980.),
        (false, 188_980.),
    ] {
        let what = format!("sense {sense}, radius {radius}");
        assert_strip(
            &shallow_cylinder_patch_at_radius(sense, true, radius),
            &what,
            true,
            0.01,
        );
    }
}

/// SolidCraft `implicit_bound_against_its_face_sense_turns_the_face_over`: the strip's one bound,
/// not marked outer, on a face whose same_sense runs against it: the loop bounds the face and the
/// face is turned over (its normal follows the loop, +x). Its complement is no face: the cylinder
/// is unbounded along its axis, so the loop as a hole would leave a face with no outer boundary.
#[test]
fn implicit_bound_against_its_face_sense_turns_the_face_over() {
    assert_strip(
        &shallow_cylinder_patch(false, false),
        "implicit bound",
        true,
        0.01,
    );
}

/// SolidCraft `explicit_outer_bound_crossing_a_closed_nurbs_seam_stays_trimmed`: the same strip
/// with its cylinder (radius 3000) written as a closed rational B-spline of four quarter circles,
/// the parameter seam put halfway through the strip independently of its edges (the circle
/// turned by 0.001 rad), the face's sense either way: it meshes to the strip, 42 mm^2 within a
/// few millimetres of where the file puts it.
#[test]
fn explicit_outer_bound_crossing_a_closed_nurbs_seam_stays_trimmed() {
    let mut points = String::new();
    let mut rows = Vec::new();
    let mut weights = Vec::new();
    let w = std::f64::consts::FRAC_1_SQRT_2;
    let circle = [
        (1., 0., 1.),
        (1., 1., w),
        (0., 1., 1.),
        (-1., 1., w),
        (-1., 0., 1.),
        (-1., -1., w),
        (0., -1., 1.),
        (1., -1., w),
        (1., 0., 1.),
    ];
    let (sin, cos) = 0.001_f64.det_sin_cos();
    for (i, (x, y, weight)) in circle.into_iter().enumerate() {
        let id = 1000 + i * 2;
        let (x, y) = (
            10.0 - 3000.0 + 3000.0 * (x * cos - y * sin),
            3000.0 * (x * sin + y * cos),
        );
        points += &format!(
            "#{id}=CARTESIAN_POINT('',({x:.16},{y:.16},0.));\n#{}=CARTESIAN_POINT('',({x:.16},{y:.16},7.));\n",
            id + 1
        );
        rows.push(format!("(#{id},#{})", id + 1));
        weights.push(format!("({weight:.16},{weight:.16})"));
    }
    let surface = format!(
        "#5=(BOUNDED_SURFACE() B_SPLINE_SURFACE(2,1,({}),.UNSPECIFIED.,.T.,.F.,.F.) B_SPLINE_SURFACE_WITH_KNOTS((3,2,2,2,3),(2,2),(0.,1.,2.,3.,4.),(0.,1.),.UNSPECIFIED.) GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_SURFACE(({})) REPRESENTATION_ITEM('') SURFACE());",
        rows.join(","),
        weights.join(",")
    );
    for sense in [true, false] {
        let text = shallow_cylinder_patch(sense, true);
        let old = "#5=CYLINDRICAL_SURFACE('',#4,3000);";
        assert!(text.contains(old));
        let text = text
            .replacen(old, &surface, 1)
            .replace(TAIL, &format!("{points}{TAIL}"));
        assert_strip(&text, &format!("sense {sense}"), false, 0.01);
    }
}

/// SolidCraft `extruded_ellipse_patch_crossing_profile_seam_stays_trimmed`: the strip written on a
/// SURFACE_OF_LINEAR_EXTRUSION of a circle written as an ellipse (radius 9 or 3000, its major
/// axis turned by the strip's half-angle so the profile's seam is crossed), the face's sense
/// either way and its bound outer or not: one open face of 42 mm^2, under 10 mm across.
#[test]
fn extruded_ellipse_patch_crossing_profile_seam_stays_trimmed() {
    for (sense, outer) in [(true, true), (false, true), (true, false)] {
        for radius in [9.0, 3000.0] {
            let text = shallow_cylinder_patch_at_radius(sense, outer, radius);
            let old = format!("#5=CYLINDRICAL_SURFACE('',#4,{radius});");
            let angle = 3.0 / radius;
            let surface = format!(
                "#5=SURFACE_OF_LINEAR_EXTRUSION('',#35,#18);\n#35=ELLIPSE('',#36,{radius},{radius});\n#36=AXIS2_PLACEMENT_3D('',#1,#2,#37);\n#37=DIRECTION('',({},{},0.));",
                angle.det_cos(),
                angle.det_sin()
            );
            assert!(text.contains(&old));
            let text = text.replacen(&old, &surface, 1);
            assert_strip(
                &text,
                &format!("radius={radius}, sense={sense}, outer={outer}"),
                false,
                0.1,
            );
        }
    }
}

/// SolidCraft `faces_with_too_many_bounds_are_refused`: one ADVANCED_FACE may list any number of
/// bounds, and each one clones its edge handles into a new wire that a face extent then samples;
/// a face naming the same loop a hundred thousand times held 1e11 handles. The cube's file with
/// one more face on its shell (the top's plane) listing the top's outer bound 100,000 times is
/// refused in a bounded time, as a typed error. scx has no cap on a face's bounds (the pin's
/// `MAX_BOUNDS` is 10,000); it refuses here as a body with an edge of three faces (the second
/// copy of the top face), in under a second, without the handles ever being cloned.
#[test]
#[allow(clippy::disallowed_types)]
fn faces_with_too_many_bounds_are_refused() {
    let cube = cube_file();
    // The top face is #431, its outer bound #426 and its plane #430.
    assert!(cube.contains("#431=ADVANCED_FACE('',(#426),#430,.T.);"));
    let bounds = std::iter::repeat_n("#426", 100_000)
        .collect::<Vec<_>>()
        .join(",");
    let extra = format!("#900000=ADVANCED_FACE('',({bounds}),#430,.T.);\n");
    let text = stating(
        &cube.replacen("CLOSED_SHELL('',(", "CLOSED_SHELL('',(#900000,", 1),
        &extra,
    );
    let start = std::time::Instant::now();
    let ex = scx_p21::parse(&text).unwrap().exchange;
    let result = run(|cx| {
        import(
            &ex,
            &ReadOptions::default().assuming_units(Units::default()),
            cx,
        )
    });
    assert!(
        start.elapsed() < std::time::Duration::from_secs(10),
        "took {:?}",
        start.elapsed()
    );
    match result {
        Err(e) => assert!(format!("{e:?}").contains("900000"), "{e:?}"),
        Ok(imp) => assert!(
            imp.built.is_empty() && imp.unbuilt.len() == 1,
            "{:?}",
            imp.unbuilt
        ),
    }
}

/// The unit cube as a file (the cube's shape representation in millimetres).
fn cube_file() -> String {
    let mut t = String::from(HEAD);
    t += &cube_entities();
    t += &context(20, "(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.))");
    t += "#60=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#101),#20);\n";
    t += TAIL;
    t
}
