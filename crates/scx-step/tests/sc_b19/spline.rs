// Written for solidcorex. Apache-2.0.
//! Spline-faced parts read whole: SolidCraft's short-edge, flat-cone and Bezier-prism tests.

use super::*;

use std::f64::consts::PI;

/// SolidCraft `a_short_edge_on_a_spline_face_imports_closed_on_any_knot_range` (`kernel-solidcore/
/// src/step_in/tests.rs`; #20530). A short edge on a spline face is kept whatever knot range its
/// curve is written on. The raised interior control points add 2 mm * 0.9 * 0.91667 * 100 mm^2 to
/// the 1000 mm^3 cube.
#[test]
fn a_short_edge_on_a_spline_face_imports_closed_on_any_knot_range() {
    // The import's own check finds nothing. (A full check does report the short edge's cubic,
    // 2e-3 mm of lift over 2e-4 mm of length, as a curve whose radius is too small: the file's
    // own geometry, so it is not asked clean here.)
    let volume = 1000.0 + 2.0 * 0.9 * 0.916_666_666_7 * 100.0;
    for knots in [(0.0, 1.0), (8.17, 8.172_65), (0.0, 0.5)] {
        assert_closed_solid(&cube_with_short_edge_on_spline_top(knots), 6, volume);
    }
}

/// SolidCraft `a_shoulder_cone_flatter_than_smlib_names_a_cone_imports_closed` (#20530). A shoulder
/// whose cone is almost flat (a drop of 5e-7 mm over 0.01 mm) is kept: the shaft closes with its
/// volume of revolution (the two cylinders; the shoulder's sliver is below the check's accuracy).
#[test]
fn a_shoulder_cone_flatter_than_smlib_names_a_cone_imports_closed() {
    let volume = PI * (36.0 * 10.0 + 5.99 * 5.99 * 10.0);
    for eps in [1e-3, 5e-5] {
        let imp = assert_closed_solid(&shaft_with_flat_cone_shoulder(eps), 5, volume);
        sound_solid(&format!("shaft {eps}"), &imp.built[0].body);
    }
}

/// SolidCraft `a_spline_edge_starting_just_past_its_first_knot_near_zero_keeps_the_solid`. A
/// spline edge whose knots run from 5e-12 to 2.5e-4 and whose start vertex lies 4e-12 past the
/// first knot, between a plane that uses it against its direction and a B-spline face, imports
/// as the closed prism it is: section 171/5 mm^2 (the integral of x dy along the Bezier), 4 mm
/// high, four faces.
#[test]
fn a_spline_edge_starting_just_past_its_first_knot_near_zero_keeps_the_solid() {
    let (k0, k1) = (5e-12, 2.5e-4);
    assert!((k0 + k1) - k1 < k0, "the rounding this case is about");
    let imp = read_text(&bezier_prism([k0, k1], 4e-12));
    let b = the_body(&imp, SolidOrSheet::Solid, "bezier prism");
    assert_eq!(b.body.faces().count(), 4);
    assert!(
        rel(vol(&b.body), 4.0 * 171.0 / 5.0) < 1e-9,
        "{}",
        vol(&b.body)
    );
    sound_solid("bezier prism", &b.body);
}

/// SolidCraft `a_spline_face_whose_control_net_steps_back_within_the_tolerance_imports_checked`
/// (`tests/step-regressions/net_steps_back_within_tolerance.step`): a tetrahedron whose spline
/// face's control net steps back 0.5 um along each of its sides reads as the closed solid it is,
/// volume 1000/6 mm^3, and passes the full check.
#[test]
fn a_spline_face_whose_control_net_steps_back_within_the_tolerance_imports_checked() {
    let imp = read_text(include_str!(
        "../data/b19_net_steps_back_within_tolerance.step"
    ));
    let b = the_body(&imp, SolidOrSheet::Solid, "tetrahedron");
    assert!(rel(vol(&b.body), 1000.0 / 6.0) < 1e-6, "{}", vol(&b.body));
    sound_solid("tetrahedron", &b.body);
}

/// SolidCraft `a_spline_top_split_by_a_rational_edge_past_4096_points_imports_closed` (#28105): a
/// solid whose B-spline top is split by a rational cubic B-spline edge of 5,185 control points
/// imports whole and closed: seven faces, volume 100,000 mm^3.
#[test]
fn a_spline_top_split_by_a_rational_edge_past_4096_points_imports_closed() {
    let mut w = Synthetic::default();
    let block = w.rational_split_top_block(1_728);
    let imp = read_text(&w.file(&[block]));
    let b = the_body(&imp, SolidOrSheet::Solid, "split top");
    assert_eq!(b.body.faces().count(), 7);
    assert!(rel(vol(&b.body), 100_000.0) < 1e-9, "{}", vol(&b.body));
    sound_solid("split top", &b.body);
}

/// SolidCraft `a_spline_top_split_by_an_edge_with_a_trim_past_4096_points_imports_closed`: a block
/// under a B-spline top split by a cubic B-spline edge of 1,368 or 5,000 control points lying on
/// it imports closed. Its volume does not depend on the split: 50 * integral over [0, 100] of
/// (10 + 0.003 x^2) dx = 50 * (1,000 + 1,000) = 100,000 mm^3. A full check finds no defect (the
/// check's undecided pair of faces is PF3097, asked in the test below).
#[test]
fn a_spline_top_split_by_an_edge_with_a_trim_past_4096_points_imports_closed() {
    for poles in [1_368, 5_000] {
        let mut w = Synthetic::default();
        let block = w.split_top_block(poles);
        let imp = read_text(&w.file(&[block]));
        let b = the_body(&imp, SolidOrSheet::Solid, &format!("{poles} poles"));
        assert!(
            rel(vol(&b.body), 100_000.0) < 1e-9,
            "{poles}: {}",
            vol(&b.body)
        );
        no_defect_solid(&format!("{poles} poles"), &b.body);
    }
}

/// The same block, held to a full check that decides every pair of faces (clean).
#[test]
fn a_spline_top_split_by_an_edge_with_a_trim_past_4096_points_full_check_decides() {
    for poles in [1_368, 5_000] {
        let mut w = Synthetic::default();
        let block = w.split_top_block(poles);
        let imp = read_text(&w.file(&[block]));
        let b = the_body(&imp, SolidOrSheet::Solid, &format!("{poles} poles"));
        sound_solid(&format!("{poles} poles"), &b.body);
    }
}

/// SolidCraft's `a_spline_top_split_by_a_plain_edge_that_needs_its_5000_points_imports_closed`
/// and `a_part_with_a_long_plain_edge_saved_open_by_0_69_0_opens_as_the_solid` (#36731, #36728;
/// PF8096): the same block, its splitting edge rippled by 1 um at every other control point so
/// that no fewer hold it. All seven faces come in and close, at the volume that no split
/// changes, a full check finds nothing, and the body written out reads back the same.
#[test]
fn a_spline_top_split_by_an_edge_that_needs_its_points_imports_closed() {
    for poles in [700, 5_000] {
        rippled_split_top_is_whole(poles);
    }
}

/// The same with 20,000 control points: past any one search's cap several times over.
#[test]
fn a_spline_top_split_by_an_edge_that_needs_its_20000_points_imports_closed() {
    rippled_split_top_is_whole(20_000);
}

#[track_caller]
fn rippled_split_top_is_whole(poles: usize) {
    let what = format!("{poles} poles, rippled");
    let mut w = Synthetic::default();
    let block = w.rippled_split_top_block(poles, 1e-3);
    let sound = |imp: &Import, what: &str| {
        let b = the_body(imp, SolidOrSheet::Solid, what);
        assert_eq!(b.body.faces().count(), 7, "{what}");
        let v = vol(&b.body);
        assert!(rel(v, 100_000.0) < 1e-9, "{what}: {v}");
        sound_solid(what, &b.body);
    };
    let imp = read_text(&w.file(&[block]));
    sound(&imp, &what);
    let body = scx_step::write::Body::new("body", &imp.built[0].body);
    let opts = scx_step::write::WriteOptions::default();
    let file = run(|cx| scx_step::write::write_bodies("part", &[body], &opts, cx)).unwrap();
    let text = file.into_parts().0.text;
    sound(&read_text(&text), &format!("{what}, read back"));
}
