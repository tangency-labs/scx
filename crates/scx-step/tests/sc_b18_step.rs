// Written for solidcorex. Apache-2.0.
//! SolidCraft's kernel STEP import tests (`crates/kernel-solidcore/src/step_in/tests.rs` at
//! SolidCraft 3ca17ff6e4, PF3018 batch B18), restated over `scx_step`'s read and build. Each
//! file is written by SolidCraft's own writer (ported in `sc_b18`) or is one of its regression
//! files (`tests/data`, see NOTICE). Each test is held to a closed form (a volume, an area, a
//! box), an exact count, the full check, or a typed refusal; SolidCraft's warning wording is the
//! app's and is not restated. Each test names the SolidCraft test it restates.

#![allow(
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::disallowed_methods
)]

mod sc_b18;

use std::f64::consts::PI;

use sc_b18::*;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_p21::units::Units;
use scx_step::{
    Built, Import, ImportWarning, MappedFault, Note, ReadOptions, SolidOrSheet, World, import,
};

// ---------------------------------------------------------------------------------------------
// The scx side: read, build, measure, check.

/// SolidCraft reads a file whose representation names no units in millimetres and radians; scx
/// assumes nothing unless asked, so these tests ask (the assumption is recorded in the report).
fn opts() -> ReadOptions {
    ReadOptions::default().assuming_units(Units::default())
}

fn run<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// `text` read and every body built.
#[track_caller]
fn imported(text: &str) -> Import {
    let ex = match scx_p21::parse(text) {
        Ok(p) => p.exchange,
        Err(e) => panic!("{}", e.one_line()),
    };
    run(|cx| import(&ex, &opts(), cx)).unwrap_or_else(|e| panic!("{e}"))
}

/// The file's one body, built with no findings: a solid that closes, or a sheet.
#[track_caller]
fn one(text: &str, what: &str) -> Built {
    let imp = imported(text);
    let unbuilt: Vec<String> = imp
        .unbuilt
        .iter()
        .map(|u| format!("#{}: {} ({})", u.entity, u.why, u.why.name()))
        .collect();
    assert!(unbuilt.is_empty(), "{what}: {unbuilt:?}");
    assert_eq!(imp.built.len(), 1, "{what}");
    let b = imp.built.into_iter().next().unwrap();
    assert!(
        b.findings.list.is_empty() && b.findings.undecided.is_empty(),
        "{what}: {:?} {:?}",
        b.findings.list,
        b.findings.undecided
    );
    b
}

/// The file's one body, a closed solid.
#[track_caller]
fn solid(text: &str, what: &str) -> Built {
    let b = one(text, what);
    assert_eq!(b.kind, SolidOrSheet::Solid, "{what}");
    assert!(b.surfaces.is_none(), "{what}: built as surfaces");
    b
}

fn vol(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::default(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn area(b: &Brep) -> f64 {
    scx_mass::area(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::default(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The full check passes the body, a solid.
#[track_caller]
fn full_solid(b: &Brep, what: &str) {
    let r = run(|cx| scx_check::check(b, cx, Scope::Full)).unwrap();
    assert!(r.is_clean() && r.class == Class::Solid, "{what}: {r:?}");
}

/// The volumes of the two sides of `b` split by the plane through `origin` normal to `normal`.
#[track_caller]
fn split_volumes(b: &Brep, origin: [f64; 3], normal: [f64; 3], what: &str) -> Vec<f64> {
    use scx_num::frame::Frame;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_surface::{Plane, Surface};
    let n = Vec3::new(normal[0], normal[1], normal[2]);
    let x = if normal[0].abs() < 0.5 {
        Vec3::new(1.0, 0.0, 0.0)
    } else {
        Vec3::new(0.0, 1.0, 0.0)
    };
    let f = Frame::new(Point3::new(origin[0], origin[1], origin[2]), n, x).unwrap();
    let plane = Surface::Plane(Plane::new(f));
    let sides = run(|cx| scx_boolean::split(b, &scx_boolean::Tool::Surface(&plane), cx))
        .unwrap_or_else(|e| panic!("{what}: {e}"));
    let body = &sides.done.body;
    let region = |r| {
        let region = body.region(r).unwrap();
        region
            .shells()
            .map(|s| {
                let e = scx_mass::enclose_shell(
                    body,
                    s.id(),
                    1e-10,
                    &mut Budget::unlimited(),
                    &Stop::new(),
                )
                .unwrap();
                0.5 * (e.lo + e.hi)
            })
            .sum::<f64>()
    };
    let side = |rs: &[scx_brep::RegionId]| rs.iter().map(|&r| region(r)).sum::<f64>();
    vec![side(&sides.front), side(&sides.back)]
}

fn faces(b: &Brep) -> usize {
    b.faces().len()
}

fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs().max(1e-9)
}

#[track_caller]
fn near(got: f64, want: f64, tol: f64, what: &str) {
    assert!(rel(got, want) < tol, "{what}: {got} against {want}");
}

// ---------------------------------------------------------------------------------------------
// Bands, seams and closed splines

/// `a_band_round_a_closed_spline_with_its_seam_off_the_knots_start_reads_whole`: a cylinder
/// (radius 5, height 4) whose wall is a rational spline closed round u with the knots' start
/// off the file's own seam (#18779). Three faces, V = 100π, A = 90π.
#[test]
fn a_band_round_a_closed_spline_with_its_seam_off_the_knots_start_reads_whole() {
    use std::f64::consts::TAU;
    for start in [0.0, 0.037_592_7, 0.3, 1.0, 3.0, TAU - 0.05] {
        let what = format!("start {start}");
        let b = solid(&spline_band_step(start), &what);
        assert_eq!(faces(&b.body), 3, "{what}");
        near(vol(&b.body), 100.0 * PI, 1e-6, &what);
        near(area(&b.body), 90.0 * PI, 1e-6, &what);
    }
}

/// `a_band_whose_loop_winds_round_its_cylinder_more_than_once_gets_its_seam`
/// (`thread_crest_band.step`): one cylinder face of radius 3 whose loop round a two-turn
/// helical groove reaches every angle more than once. A = 3(2π·3 − (π/2)·2) = 15π.
#[test]
fn a_band_whose_loop_winds_round_its_cylinder_more_than_once_gets_its_seam() {
    let b = one(include_str!("data/thread_crest_band.step"), "crest");
    assert_eq!(faces(&b.body), 1);
    near(area(&b.body), 15.0 * PI, 1e-3, "crest");
}

/// `a_closed_spline_wall_with_a_curved_seam_keeps_all_faces`: the cylinder of
/// [`spline_band_step`] with its seam a cubic bowed along the tangent: three faces, V = 100π,
/// and the full check passes it.
#[test]
fn a_closed_spline_wall_with_a_curved_seam_keeps_all_faces() {
    for start in [0.0, 0.3] {
        let what = format!("start {start}");
        let b = solid(&spline_band_step_with_seam(start, 0.02), &what);
        assert_eq!(faces(&b.body), 3, "{what}");
        near(vol(&b.body), 100.0 * PI, 1e-6, &what);
        full_solid(&b.body, &what);
    }
}

/// `a_closed_spline_tube_split_on_or_near_its_seam_imports_closed_at_its_volume`: a tapered
/// closed B-spline tube split along a line on or near the surface's seam, at both ends. Each
/// split is the closed tube of [`seam_split_tube_volume`] (the four-arc Bezier section's area by
/// Green's theorem, times the frustum's integral), both wall faces kept (4 faces, or 5 where
/// the seam cuts one).
#[test]
fn a_closed_spline_tube_split_on_or_near_its_seam_imports_closed_at_its_volume() {
    let expected = seam_split_tube_volume();
    assert!(rel(expected, 307.962_288_600_337_7) < 1e-12, "{expected}");
    for (bottom, top) in [
        (0.0, -1e-4),
        (-1e-4, 0.0),
        (0.0, -1e-3),
        (0.0, -1e-6),
        (-1e-6, 0.0),
        (0.0, 1e-6),
        (1e-6, 0.0),
        (0.0, 1e-4),
        (-1e-6, -1e-6),
        (1e-6, 1e-6),
        (-1e-4, -1e-4),
        (0.0, 0.0),
    ] {
        let what = format!("{bottom} {top}");
        let b = solid(&seam_split_tube_file(bottom, top), &what);
        assert!((4..=5).contains(&faces(&b.body)), "{what}");
        near(vol(&b.body), expected, 1e-6, &what);
    }
}

/// `a_seam_vertex_on_a_fitted_edge_across_a_closed_spline_start_stays_on_its_piece`
/// (`tube_fitted_edge_seam_vertex.step`, #22638): a tube of radius 4 and height 6 on one closed
/// cubic spline wall in three faces. The file's five faces (SolidCraft's seven are its closed
/// faces split at their seams); the section's area by Green's theorem over its eight Bezier
/// arcs, times 6.
#[test]
fn a_seam_vertex_on_a_fitted_edge_across_a_closed_spline_start_stays_on_its_piece() {
    let b = solid(
        include_str!("data/tube_fitted_edge_seam_vertex.step"),
        "tube",
    );
    assert_eq!(faces(&b.body), 5);
    near(vol(&b.body), 301.594_211_655_780_95, 1e-6, "tube");
}

/// The same test's last assertion: the tube passes the full check (SolidCraft: SMLib's check).
/// Its two fitted uses (edges 1 and 4) lie at their own proved bound: the import records each
/// lift at most 5.091586137675491e-5 and the check brackets it at [5.09158613297e-5,
/// 5.09158613824e-5], so the use's own certificate decides it (rows `PF3205`, `PF3098`).
#[test]
fn a_seam_vertex_on_a_fitted_edge_across_a_closed_spline_start_passes_the_full_check() {
    let b = solid(
        include_str!("data/tube_fitted_edge_seam_vertex.step"),
        "tube",
    );
    full_solid(&b.body, "tube");
}

/// The same tube in every proof mode (rows `PF3509`, `PF3098`): the two pcurve gaps at their
/// own proved bound are decided by the certified search and the use's record alike, so no mode
/// samples them; before `PF3098` Prove and Defer left them undecided and Sample decided them by
/// the pin's sampled edge/face gap, owing `EdgeFaceGap`. Since row `PF4440` Sample reads each
/// fitted use first by the pin's trim samples (its `sampled_trim_gap`), as the pin does, so it
/// owes `PcurveTrimSampled` on the uses it so cleared. Since row `PF4439` Sample reads curve
/// tests 12 and 14 on a fitted edge the whole-curve enclosure does not clear by the pin's
/// sampled minimiser (its `global_property_analysis`), so it also owes `SampledCurveMinimum`
/// on those edges (0, 2, 5, 7 and 8), and nothing else.
#[test]
fn a_seam_vertex_on_a_fitted_edge_across_a_closed_spline_start_passes_the_sampled_full_check() {
    use scx_num::cert::{Owed, Proofs};
    let b = solid(
        include_str!("data/tube_fitted_edge_seam_vertex.step"),
        "tube",
    );
    for proofs in [Proofs::Prove, Proofs::Defer, Proofs::Sample] {
        let (doc, stop) = (Document::default(), Stop::new());
        let settings = Settings::new().with_proofs(proofs);
        let mut scratch = Scratch::default();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let r = scx_check::check(&b.body, &mut cx, Scope::Full).unwrap();
        assert!(
            r.is_clean() && r.class == Class::Solid,
            "tube {proofs:?}: {r:?}"
        );
        let owed_ok = if proofs == Proofs::Sample {
            r.unchecked
                .iter()
                .all(|&(_, o)| matches!(o, Owed::PcurveTrimSampled | Owed::SampledCurveMinimum))
        } else {
            r.unchecked.is_empty()
        };
        assert!(r.undecided.is_empty() && owed_ok, "tube {proofs:?}: {r:?}");
    }
}

/// `a_closed_edge_whose_vertex_is_half_way_round_its_spline_imports_whole` (#16930): a
/// cylinder (radius 5, height 10) whose bottom rim is a closed rational spline circle from
/// (5, 0, 0), its one vertex half way round. V = 250π, A = 150π.
#[test]
fn a_closed_edge_whose_vertex_is_half_way_round_its_spline_imports_whole() {
    use std::fmt::Write as _;
    let w = std::f64::consts::FRAC_1_SQRT_2;
    let mut t = String::from(HEAD);
    t += "#1=CARTESIAN_POINT('',(0.,0.,0.));\n#2=DIRECTION('',(0.,0.,1.));\n#3=DIRECTION('',(1.,0.,0.));\n#4=AXIS2_PLACEMENT_3D('',#1,#2,#3);\n";
    t += "#5=CYLINDRICAL_SURFACE('',#4,5.);\n#6=CARTESIAN_POINT('',(0.,0.,10.));\n#7=AXIS2_PLACEMENT_3D('',#6,#2,#3);\n#8=PLANE('',#7);\n";
    t +=
        "#9=DIRECTION('',(0.,0.,-1.));\n#10=AXIS2_PLACEMENT_3D('',#1,#9,#3);\n#11=PLANE('',#10);\n";
    let points = [
        (5., 0.),
        (5., 5.),
        (0., 5.),
        (-5., 5.),
        (-5., 0.),
        (-5., -5.),
        (0., -5.),
        (5., -5.),
        (5., 0.),
    ];
    for (i, (x, y)) in points.iter().enumerate() {
        let _ = writeln!(t, "#{}=CARTESIAN_POINT('',({x:.1},{y:.1},0.));", 101 + i);
    }
    t += "#100=(BOUNDED_CURVE()B_SPLINE_CURVE(2,(#101,#102,#103,#104,#105,#106,#107,#108,#109),.UNSPECIFIED.,.T.,.U.)B_SPLINE_CURVE_WITH_KNOTS((3,2,2,2,3),(0.,0.25,0.5,0.75,1.),.UNSPECIFIED.)CURVE()GEOMETRIC_REPRESENTATION_ITEM()";
    let _ = writeln!(
        t,
        "RATIONAL_B_SPLINE_CURVE((1.,{w:.16},1.,{w:.16},1.,{w:.16},1.,{w:.16},1.))REPRESENTATION_ITEM(''));"
    );
    t += "#20=CARTESIAN_POINT('',(5.,0.,10.));\n#21=VERTEX_POINT('',#20);\n#22=VERTEX_POINT('',#105);\n";
    t += "#23=CIRCLE('',#7,5.);\n#24=EDGE_CURVE('',#21,#21,#23,.T.);\n#25=EDGE_CURVE('',#22,#22,#100,.T.);\n";
    t += "#30=ORIENTED_EDGE('',*,*,#24,.F.);\n#31=EDGE_LOOP('',(#30));\n#32=FACE_BOUND('',#31,.T.);\n";
    t += "#33=ORIENTED_EDGE('',*,*,#25,.T.);\n#34=EDGE_LOOP('',(#33));\n#35=FACE_BOUND('',#34,.T.);\n#36=ADVANCED_FACE('',(#32,#35),#5,.T.);\n";
    t += "#40=ORIENTED_EDGE('',*,*,#24,.T.);\n#41=EDGE_LOOP('',(#40));\n#42=FACE_OUTER_BOUND('',#41,.T.);\n#43=ADVANCED_FACE('',(#42),#8,.T.);\n";
    t += "#50=ORIENTED_EDGE('',*,*,#25,.F.);\n#51=EDGE_LOOP('',(#50));\n#52=FACE_OUTER_BOUND('',#51,.T.);\n#53=ADVANCED_FACE('',(#52),#11,.T.);\n";
    t += "#60=CLOSED_SHELL('',(#36,#43,#53));\n#61=MANIFOLD_SOLID_BREP('Rod',#60);\n#62=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#61),#70);\n";
    t += &context(70, "(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.))");
    t += TAIL;
    let b = solid(&t, "rod");
    assert_eq!(faces(&b.body), 3);
    near(vol(&b.body), 250.0 * PI, 1e-3, "rod");
    near(area(&b.body), 150.0 * PI, 1e-3, "rod");
}

/// `a_closed_edge_off_its_curves_start_keeps_the_solids_volume` (#20551,
/// `rod_cross_hole_rim_off_curve_start.step` and `rounded_disc_cut_vertices_off.step`): each
/// solid's closed edge on a C1 cubic spline through an exact intersection, its vertex away from
/// the curve's start (or 1e-7 mm off it). The rod: πR²·2L less the cross hole's
/// 4∫ a² cos²t √(R² − a² sin²t) dt; the disc: its round's slices less their segments past
/// x = 8.5, by the midpoint rule.
#[test]
fn a_closed_edge_off_its_curves_start_keeps_the_solids_volume() {
    use std::f64::consts::FRAC_PI_2;
    let (r, a, l) = (15.0_f64, 10.0_f64, 50.0_f64);
    let hole = 4.0
        * midpoint(
            |t| a * a * t.det_cos().det_powi(2) * (r * r - a * a * t.det_sin().det_powi(2)).sqrt(),
            -FRAC_PI_2,
            FRAC_PI_2,
            2000,
        );
    let rod = PI * r * r * 2.0 * l - hole;
    let (d, rt, rr, h) = (8.5_f64, 7.0_f64, 3.0_f64, 3.0_f64);
    let segment = |q: f64| {
        if q > d {
            q * q * (d / q).det_acos() - d * (q * q - d * d).sqrt()
        } else {
            0.0
        }
    };
    let slice = |phi: f64| {
        let q = rt + rr * phi.det_cos();
        (PI * q * q - segment(q)) * rr * phi.det_cos()
    };
    let ends = ((d - rt) / rr).det_acos();
    let disc = (PI * (rt + rr).det_powi(2) - segment(rt + rr)) * h
        + midpoint(slice, 0.0, ends, 20000)
        + midpoint(slice, ends, FRAC_PI_2, 20000);
    for (what, text, volume) in [
        (
            "rod",
            include_str!("data/rod_cross_hole_rim_off_curve_start.step"),
            rod,
        ),
        (
            "disc",
            include_str!("data/rounded_disc_cut_vertices_off.step"),
            disc,
        ),
    ] {
        let b = solid(text, what);
        near(vol(&b.body), volume, 1e-8, what);
    }
}

/// `a_cylinder_whose_circles_start_a_hair_apart_gets_a_seam_that_passes_the_check`: a cylinder
/// (radius 2, height 3) whose bottom circle starts 0 or 3.5e-8 rad round from the top's. The
/// full check passes it, V = 12π.
#[test]
fn a_cylinder_whose_circles_start_a_hair_apart_gets_a_seam_that_passes_the_check() {
    for shift in [0.0, 3.5e-8] {
        let what = format!("shift {shift}");
        let b = solid(&cylinder_with_bottom_vertices_shifted(shift), &what);
        full_solid(&b.body, &what);
        near(vol(&b.body), 12.0 * PI, 1e-6, &what);
    }
}

/// `a_cylinder_whose_rim_lies_a_little_off_its_wall_keeps_its_wall`
/// (`cylinder_rim_off_its_wall.step`): radius 10, height 5, the upper rim 0.2 µm outside the
/// wall in a file stating 0.01 µm. Three faces, the volume between the cylinder's and that of
/// one as wide as the upper rim.
#[test]
fn a_cylinder_whose_rim_lies_a_little_off_its_wall_keeps_its_wall() {
    let b = solid(
        include_str!("data/cylinder_rim_off_its_wall.step"),
        "rim off",
    );
    assert_eq!(faces(&b.body), 3);
    let (low, high) = (PI * 10.0 * 10.0 * 5.0, PI * 10.0002 * 10.0002 * 5.0);
    let v = vol(&b.body);
    assert!(
        v > low * (1.0 - 1e-6) && v < high * (1.0 + 1e-6),
        "volume {v} outside {low}..{high}"
    );
}

/// `a_cylinder_whose_rims_are_splines_of_two_half_circles_keeps_its_wall`
/// (`cylinder_spline_rims.step`): radius 10, height 5, its rims closed rational cubic splines of
/// two exact half circles and no seam edge. Three faces, V = 500π.
#[test]
fn a_cylinder_whose_rims_are_splines_of_two_half_circles_keeps_its_wall() {
    let b = solid(
        include_str!("data/cylinder_spline_rims.step"),
        "spline rims",
    );
    assert_eq!(faces(&b.body), 3);
    near(vol(&b.body), PI * 10.0 * 10.0 * 5.0, 1e-6, "spline rims");
}

/// `a_face_winding_two_turns_round_its_cylinder_imports_whole` (#17706): a wire of rectangular
/// section (radius 2 to 3, 0.5 high) wound two turns, its walls cylinder strips two turns long
/// between cubic helices, its top and bottom ruled splines. V = h(R² − r²)/2·4π; A the walls,
/// the ends and the ruled faces 4π∫√(c² + ρ²)dρ. SolidCraft's SMLib check failed the part as its
/// reader made it; the body is valid, and scx's full check is held to that.
#[test]
fn a_face_winding_two_turns_round_its_cylinder_imports_whole() {
    use std::f64::consts::TAU;
    let (outer, inner, pitch, height, turns) = (3.0f64, 2.0f64, 1.0f64, 0.5f64, 2usize);
    let t = two_turn_wire(outer, inner, pitch, height, turns);
    let angle = TAU * turns as f64;
    let c = pitch / TAU;
    let ruled_area =
        |r: f64| 0.5 * (r * (r * r + c * c).sqrt() + c * c * (r + (r * r + c * c).sqrt()).det_ln());
    let volume = height * (outer * outer - inner * inner) / 2.0 * angle;
    let surface = (outer + inner) * height * angle
        + 2.0 * (outer - inner) * height
        + 2.0 * angle * (ruled_area(outer) - ruled_area(inner));
    let b = solid(&t, "wire");
    assert_eq!(faces(&b.body), 6);
    near(vol(&b.body), volume, 1e-3, "wire");
    near(area(&b.body), surface, 1e-3, "wire");
    full_solid(&b.body, "wire");
}

/// `a_grooved_shaft_with_two_lands_in_one_cylinder_face_imports_closed`
/// (`grooved_shaft_one_cylinder_face.step`, #25900): a shaft (radius 10, z 0..20) with a groove
/// (radius 6, z 8..12) whose two lands are one face of four seamless circle loops. 7 faces, 9
/// edges, 6 vertices; V = 1744π, A = 696π.
#[test]
fn a_grooved_shaft_with_two_lands_in_one_cylinder_face_imports_closed() {
    let b = solid(
        include_str!("data/grooved_shaft_one_cylinder_face.step"),
        "shaft",
    );
    let body = &b.body;
    assert_eq!(
        (
            body.faces().len(),
            body.edges().len(),
            body.vertices().len()
        ),
        (7, 9, 6)
    );
    near(vol(body), 1744.0 * PI, 1e-6, "shaft");
    near(area(body), 696.0 * PI, 1e-6, "shaft");
}

/// `a_multi_band_cylinder_face_without_an_outer_bound_imports_closed`
/// (`grooved_shaft_without_outer_bound.step`): both lands on one cylinder face of four
/// `FACE_BOUND` circles, no outer bound. 7 faces; V = π(8²·6 + 5²·3) = 459π, A = 332π.
#[test]
fn a_multi_band_cylinder_face_without_an_outer_bound_imports_closed() {
    let b = solid(
        include_str!("data/grooved_shaft_without_outer_bound.step"),
        "shaft",
    );
    assert_eq!(faces(&b.body), 7);
    near(vol(&b.body), 459.0 * PI, 1e-6, "shaft");
    near(area(&b.body), 332.0 * PI, 1e-6, "shaft");
}

/// `a_coil_spring_wire_bounded_by_two_closed_edges_and_no_seam_imports_closed` (#20575): a coil
/// spring wire as one face bounded by its cap's circle and its cut, each one closed edge round the
/// wire, no seam edge, its surface on the tube or a little off it. Each is one closed body of the
/// volume of the wire below its end plane (to 1 %: the surface is a fit).
#[test]
fn a_coil_spring_wire_bounded_by_two_closed_edges_and_no_seam_imports_closed() {
    for (pitch, spans, scale, z_cut) in [
        (3.0, 16, 1.0, 4.98),
        (3.0, 16, 0.998, 4.98),
        (3.0, 22, 0.998, 4.98),
        (1.125, 22, 0.996, 1.62),
        (1.125, 22, 1.002, 1.62),
    ] {
        let what = format!("pitch {pitch}, {spans} spans, scale {scale}");
        let expected = coil_wire_volume_below(pitch, z_cut) * scale * scale;
        let b = solid(&two_bound_coil_wire_file(pitch, spans, scale, z_cut), &what);
        near(vol(&b.body), expected, 0.01, &what);
    }
}

/// `a_coil_spring_wire_cut_by_a_plane_tangent_to_its_tube_imports_closed` (#20575): the closely
/// wound wire cut where its flat end all but touches the turn above. One closed body of the
/// wire's volume below the plane (to 1 %), the surface on the tube and 0.2 % inside and outside.
#[test]
fn a_coil_spring_wire_cut_by_a_plane_tangent_to_its_tube_imports_closed() {
    let (pitch, cut) = (1.125_f64, 8.995_466_109_045_587_f64);
    let expected = coil_wire_volume_below(pitch, pitch / (2.0 * PI) * cut);
    for scale in [1.0, 0.998, 1.002] {
        let what = format!("scale {scale}");
        let b = solid(&coil_wire_file(pitch, 22, scale, cut), &what);
        near(vol(&b.body), expected, 0.01, &what);
    }
}

// ---------------------------------------------------------------------------------------------
// Rims, caps and curved faces

/// `a_cap_whose_rim_is_one_closed_edge_measures_its_whole_volume` (#18539): a hemisphere
/// (radius 100) whose rim is one closed circle edge with no pcurves. Two faces, 2πR³/3.
#[test]
fn a_cap_whose_rim_is_one_closed_edge_measures_its_whole_volume() {
    let mut e = Entities::default();
    let sphere_axis = e.axis([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let sphere = e.add(format!("SPHERICAL_SURFACE('',#{sphere_axis},100.0)"));
    let rim_axis = e.axis([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let rim = e.add(format!("CIRCLE('',#{rim_axis},100.0)"));
    let v = e.vertex([6.12323e-15, 100.0, 0.0]);
    let edge = e.add(format!("EDGE_CURVE('',#{v},#{v},#{rim},.T.)"));
    let cap = e.face(&[(edge, true)], sphere);
    let bottom_axis = e.axis([0.0, 0.0, 0.0], [0.0, 0.0, -1.0], [1.0, 0.0, 0.0]);
    let bottom = e.add(format!("PLANE('',#{bottom_axis})"));
    let base = e.face(&[(edge, false)], bottom);
    let b = solid(&e.solid(&[cap, base]), "cap");
    assert_eq!(faces(&b.body), 2);
    near(
        vol(&b.body),
        2.0 * PI * 100.0_f64.det_powi(3) / 3.0,
        1e-6,
        "cap",
    );
}

/// `a_circle_edge_between_two_vertices_closer_than_the_tolerance_is_the_arc_between_them`: a
/// can (radius 5, height 10) whose wall is split by two rulings 0.6 µm apart, under the file's
/// 1 µm default. The edges between them are the short arcs, not turns: V = πr²h, A = 2πr² + 2πrh.
#[test]
fn a_circle_edge_between_two_vertices_closer_than_the_tolerance_is_the_arc_between_them() {
    let (r, h) = (5.0f64, 10.0f64);
    let b = solid(&sliver_can(r, h), "can");
    near(vol(&b.body), PI * r * r * h, 1e-6, "can");
    near(
        area(&b.body),
        2.0 * PI * r * r + 2.0 * PI * r * h,
        1e-6,
        "can",
    );
}

/// `a_degenerate_toroidal_band_imports_as_a_closed_body` (#8270): the outer part of a spindle
/// torus (major 2, minor 3) between z = ±1 as a `DEGENERATE_TOROIDAL_SURFACE`, closed by two
/// flat caps. Three faces; V = π(2(13 − 1/3) + 4(√8 + 9 asin(1/3))),
/// A = 6π(4 asin(1/3) + 2) + 2π(2 + √8)².
#[test]
fn a_degenerate_toroidal_band_imports_as_a_closed_body() {
    let a = (1.0f64 / 3.0).det_asin();
    let rim = 2.0 + 8f64.sqrt();
    let volume = PI * (2.0 * (13.0 - 1.0 / 3.0) + 4.0 * (8f64.sqrt() + 9.0 * a));
    let surface = 6.0 * PI * (4.0 * a + 2.0) + 2.0 * PI * rim * rim;
    let b = solid(&degenerate_toroidal_band(), "band");
    assert_eq!(faces(&b.body), 3);
    near(vol(&b.body), volume, 1e-4, "band");
    near(area(&b.body), surface, 1e-4, "band");
}

/// SolidCraft's `a_plane_that_does_not_confirm_a_sphere_faces_loop_leaves_it_the_patch`
/// (#25090), split by whether the flat is right in itself (row PF8246): a sphere of radius 5
/// cut at z = 3 and its flat, each with one loop on the cut's circle. Read alike wherever the
/// sphere's poles are: off the sphere face, on it, or one on the circle.
///
/// - A flat that is right says which side of it the body is, and a sphere face that runs the
///   circle the same way as the flat is turned: under -z the dome above, V = 52 pi / 3 and
///   A = 36 pi; under +z the rest, V = 448 pi / 3 and A = 96 pi.
/// - A flat whose loop disagrees with its normal says neither. One mistake explains the file,
///   and it is the flat's: the body is the side of the circle the sphere face's loop says.
///
/// The one face that is wrong is noted.
#[test]
fn a_flat_that_is_right_says_which_side_of_it_a_ball_is() {
    let (dome, rest) = ((52.0, 36.0), (448.0, 96.0));
    let mut failed = Vec::new();
    for (normal, flat, sphere, (volume, surface), turned) in [
        ("0.,0.,-1.", ".F.", ".T.", dome, None),
        ("0.,0.,-1.", ".F.", ".F.", dome, Some(22)),
        ("0.,0.,1.", ".T.", ".F.", rest, None),
        ("0.,0.,1.", ".T.", ".T.", rest, Some(22)),
        ("0.,0.,-1.", ".T.", ".F.", rest, Some(13)),
        ("0.,0.,-1.", ".T.", ".T.", dome, Some(13)),
        ("0.,0.,1.", ".F.", ".T.", dome, Some(13)),
        ("0.,0.,1.", ".F.", ".F.", rest, Some(13)),
    ] {
        for (axis, reference) in [
            ("1.,0.,0.", "0.,0.,1."),
            ("0.,0.,1.", "1.,0.,0."),
            ("0.,0.,-1.", "1.,0.,0."),
            ("0.48,0.6,0.64", "1.,0.,0."),
            ("0.8,0.,0.6", "0.,1.,0."),
        ] {
            let what = format!("flat {normal} {flat}, sphere {sphere}, axis {axis}");
            let b = solid(&ball_cut_flat(normal, flat, sphere, axis, reference), &what);
            // The full check too: the two faces run the circle against each other.
            full_solid(&b.body, &what);
            let want_v = volume * PI / 3.0;
            let want_a = surface * PI;
            let (v, a) = (vol(&b.body), area(&b.body));
            let faces: Vec<u64> = b
                .notes
                .iter()
                .filter_map(|n| match n {
                    Note::TurnedFace { face } => Some(*face),
                    _ => None,
                })
                .collect();
            if (v - want_v).abs() > 1e-6 * want_v
                || (a - want_a).abs() > 1e-6 * want_a
                || faces != Vec::from_iter(turned)
            {
                failed.push(format!(
                    "{what}: {v} for {want_v}, {a} for {want_a}, turned {faces:?}"
                ));
            }
        }
    }
    assert!(failed.is_empty(), "{failed:#?}");
}

/// `a_rational_net_ending_just_short_of_its_edge_within_the_tolerance_imports_closed` (#20530):
/// a quarter cylinder (radius 10, length 20) whose rational net ends 0 or 8e-6 mm short of its
/// edge, within the file's 1e-5. Five faces, V = π·100·20/4.
#[test]
fn a_rational_net_ending_just_short_of_its_edge_within_the_tolerance_imports_closed() {
    let volume = PI * 100.0 * 20.0 / 4.0;
    for short in [0.0, 8e-6] {
        let what = format!("short {short}");
        let b = solid(&quarter_cylinder_with_short_net(short), &what);
        assert_eq!(faces(&b.body), 5, "{what}");
        near(vol(&b.body), volume, 1e-6, &what);
    }
}

/// `a_round_face_off_its_frames_quarter_lines_is_formed_within_one_turn`: a sector of a cylinder
/// (radius 5, height 10) of 300° from 75°, 300° from 37° and 350° from 200°. V = sweep·25·10/2,
/// A = 2·sweep·25/2 + sweep·5·10 + 2·5·10. (SolidCraft also holds SMLib's NURBS form of the wall
/// to one turn; scx keeps the cylinder, so that part has nothing to say here.)
#[test]
fn a_round_face_off_its_frames_quarter_lines_is_formed_within_one_turn() {
    for (start, sweep) in [(75f64, 300f64), (37.0, 300.0), (200.0, 350.0)] {
        let (start, sweep) = (start.to_radians(), sweep.to_radians());
        let what = format!("{start} {sweep}");
        let b = solid(&cylinder_sector(start, sweep), &what);
        let volume = 0.5 * sweep * 25.0 * 10.0;
        let surface = sweep * 25.0 + sweep * 5.0 * 10.0 + 2.0 * 5.0 * 10.0;
        near(vol(&b.body), volume, 1e-6, &what);
        near(area(&b.body), surface, 1e-6, &what);
    }
}

/// `a_round_on_a_revolved_rational_circle_imports_as_a_torus` (`hole_round_revolved.step`,
/// #17929): a 30 × 30 × 10 block less a Ø14 hole, its top hole edge rounded at 1 on a
/// `SURFACE_OF_REVOLUTION` of a rational circle. V = 9000 − 490π less the round's corner turned
/// about the axis at its centroid's radius 7 + (10 − 3π)/(12 − 3π) (Pappus).
#[test]
fn a_round_on_a_revolved_rational_circle_imports_as_a_torus() {
    let b = solid(include_str!("data/hole_round_revolved.step"), "block");
    let corner = 1.0 - PI / 4.0;
    let centroid = 7.0 + (10.0 - 3.0 * PI) / (12.0 - 3.0 * PI);
    near(
        vol(&b.body),
        9000.0 - 490.0 * PI - 2.0 * PI * centroid * corner,
        1e-6,
        "block",
    );
}

/// PF4407: the same round's display plan under `Proofs::Sample` and `Proofs::Defer` meshes the
/// torus as the pin does: its rims stay at the 16 segments a half circle their edges are sampled
/// at (the pin's `edge_h`), no boundary side cut from the face, the torus 512 triangles and the
/// body 784 (the pin's counts at a chord of the size / 1000 and an angle of 20°); every curved
/// face is named as held by measured sag, its measured sag within the chord. The proved plan
/// holds the torus to its closed-form bound and is finer.
#[test]
fn a_revolved_round_displays_at_the_pins_rim_count() {
    use scx_num::cert::Proofs;
    let b = solid(include_str!("data/hole_round_revolved.step"), "block");
    let size = scx_tess::extent(&b.body);
    let chord = size / 1000.0;
    let spec = scx_tess::MeshTolerance {
        chord,
        angle: Some(PI / 9.0),
    }
    .spec(size, b.body.resolution())
    .unwrap();
    let run = |proofs| {
        scx_tess::display_plan(
            &b.body,
            &spec,
            proofs,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
    };
    let torus = b
        .body
        .faces()
        .find(|f| matches!(f.surface(), scx_surface::Surface::Torus(_)))
        .map(|f| scx_tess::face_index(f.id()))
        .expect("a torus");
    let (sampled, stats) = run(Proofs::Sample);
    let mesh = sampled.mesh();
    assert!(stats.unmeshed.is_empty(), "{:?}", stats.unmeshed);
    assert_eq!(mesh.face_of.iter().filter(|&&f| f == torus).count(), 512);
    assert_eq!(mesh.triangles.len(), 784);
    assert!(stats.deferred_sag.contains(&torus));
    for (f, sag) in &mesh.chord_bound {
        assert!(sag.mm() <= chord, "{f:?}: {sag:?}");
    }
    let (deferred, _) = run(Proofs::Defer);
    assert_eq!(deferred.mesh().triangles.len(), 784);
    let (proved, pstats) = run(Proofs::Prove);
    assert!(pstats.deferred_sag.is_empty());
    assert!(proved.mesh().triangles.len() > 784);
}

/// `a_block_whose_bore_rim_edge_has_no_curve_reads_closed`
/// (`block_bore_rim_edge_without_curve.step`): a 30 × 30 × 10 block with a bore of radius 5,
/// the middle arc of its top rim an `EDGE_CURVE` with no curve (`$`). Seven faces,
/// V = 30²·10 − π5²·10 (to 1e-7: the traced rim moves the volume by under that).
#[test]
fn a_block_whose_bore_rim_edge_has_no_curve_reads_closed() {
    let b = solid(
        include_str!("data/block_bore_rim_edge_without_curve.step"),
        "block",
    );
    assert_eq!(faces(&b.body), 7);
    near(vol(&b.body), 9000.0 - PI * 250.0, 1e-7, "block");
}

/// `a_block_with_a_4400_point_spline_lid_imports_whole_facing_out` (#25446): a block whose top
/// is one cubic B-spline of 4400 × 2 control points. Six faces, its volume the closed form of
/// its poles' outline 10 + sin(x/40) over 0..4399, 10 deep (to 1e-5: the curve's distance from
/// its poles).
#[test]
fn a_block_with_a_4400_point_spline_lid_imports_whole_facing_out() {
    let mut w = Synthetic::default();
    let block = w.spline_lid_block(4_400, 3, |x| 10.0 + (x / 40.0).det_sin());
    let b = solid(&w.file(&[block]), "lid");
    assert_eq!(faces(&b.body), 6);
    let length = 4_399.0_f64;
    let want = 10.0 * (10.0 * length + 40.0 * (1.0 - (length / 40.0).det_cos()));
    near(vol(&b.body), want, 1e-5, "lid");
}

/// `a_patch_side_shrunk_within_its_vertexs_tolerance_is_a_pole_of_the_loop`: a planar bicubic
/// patch whose v = 0 side is shrunk to 4 µm, within its vertex's tolerance and past the face's.
/// The face is the trapezoid 30 high, 30 and 4e-3 µm wide.
#[test]
fn a_patch_side_shrunk_within_its_vertexs_tolerance_is_a_pole_of_the_loop() {
    let side = 4e-3 * 1e-3;
    let b = one(&patch_with_a_side_shrunk(side), "patch");
    near(area(&b.body), 0.5 * (30.0 + side) * 30.0, 1e-6, "patch");
}

/// `a_ruled_spline_face_whose_side_shrinks_to_a_point_imports` (#14406): a ruled (2 × 1)
/// B-spline face between two quadratics from the origin, three edges, its side of no length
/// not written. One open sheet of one face, its area by Gauss-Legendre quadrature of |S_u × S_v|.
/// The loop closes at the origin by the surface's record: its u = 0 side's control points are
/// one point, so the two vertices written there (#4 ending the third use, #3 starting the
/// first) are one (PF3204).
#[test]
fn a_ruled_spline_face_whose_side_shrinks_to_a_point_imports() {
    let (a, c) = (
        [[0.0, 0.0, 0.0], [40.0, 35.0, 5.0], [100.0, 40.0, 10.0]],
        [[0.0, 0.0, 0.0], [50.0, -10.0, -20.0], [100.0, -20.0, -20.0]],
    );
    let b = one(&ruled_panel(a, c), "panel");
    assert!(
        b.notes.contains(&Note::JoinedAtPole {
            face: 41,
            vertices: [4, 3]
        }),
        "{:?}",
        b.notes
    );
    assert_eq!(b.kind, SolidOrSheet::Sheet);
    assert_eq!(faces(&b.body), 1);
    let bez = |p: &[[f64; 3]; 3], u: f64, k: usize| {
        (1.0 - u) * (1.0 - u) * p[0][k] + 2.0 * u * (1.0 - u) * p[1][k] + u * u * p[2][k]
    };
    let dbez = |p: &[[f64; 3]; 3], u: f64, k: usize| {
        2.0 * (1.0 - u) * (p[1][k] - p[0][k]) + 2.0 * u * (p[2][k] - p[1][k])
    };
    let (nodes, weights) = gauss_legendre_16();
    let mut expected = 0.0;
    for half in [0.0, 0.5] {
        for (&xu, &wu) in nodes.iter().zip(&weights) {
            let u = half + 0.25 * (xu + 1.0);
            for (&xv, &wv) in nodes.iter().zip(&weights) {
                let v = 0.5 * (xv + 1.0);
                let su: [f64; 3] =
                    std::array::from_fn(|k| (1.0 - v) * dbez(&a, u, k) + v * dbez(&c, u, k));
                let sv: [f64; 3] = std::array::from_fn(|k| bez(&c, u, k) - bez(&a, u, k));
                let n = [
                    su[1] * sv[2] - su[2] * sv[1],
                    su[2] * sv[0] - su[0] * sv[2],
                    su[0] * sv[1] - su[1] * sv[0],
                ];
                expected += 0.25 * 0.5 * wu * wv * (n[0] * n[0] + n[1] * n[1] + n[2] * n[2]).sqrt();
            }
        }
    }
    near(area(&b.body), expected, 1e-4, "panel");
}

/// `a_face_across_a_seam_moved_beside_a_knot_is_kept`: a ruled face of a near-circular elliptic
/// cylinder (radii 1 and 0.99, height 0.5) on a rational spline closed along u with a knot half
/// way round, the face across the u seam, its arcs without pcurves, from −40° to 40° and from
/// −45° to 45° of the ellipse. One face of area 0.5 ∫ √(sin²t + 0.99² cos²t) dt.
#[test]
fn a_face_across_a_seam_moved_beside_a_knot_is_kept() {
    let cases = [
        (
            "-0.09170093752437841,-0.9916495033150252",
            "-0.9916495033150252,-0.09170093752437858",
            0.6921828811322728,
        ),
        (
            "-0.004999999999999949,-0.9950000000000001",
            "-0.9950000000000001,-0.005000000000000171",
            0.7789761165154028,
        ),
    ];
    for (p0, p1, want) in cases {
        let b = one(&elliptic_patch_across_the_seam(p0, p1), p0);
        assert_eq!(faces(&b.body), 1, "{p0}");
        near(area(&b.body), want, 1e-6, p0);
    }
}

// ---------------------------------------------------------------------------------------------
// Planar faces and edges

/// `a_bore_tangent_to_a_floor_imports_whichever_way_its_line_edges_are_paired` (#20534): a bore
/// touching a flat face along a line, so four faces meet there; the line written as one edge
/// out and back, or as two coincident edges, one per floor. Both are the same closed solid: the
/// block less the bore and the slot's section inside it. The bore keeps the line as a slit
/// out and back inside it (PF3202).
#[test]
fn a_bore_tangent_to_a_floor_imports_whichever_way_its_line_edges_are_paired() {
    let (zc, big, small) = (0.5_f64, 8.0_f64, 5.0_f64);
    let expected = 30.0 * 30.0 * 12.0
        - PI * small * small * 30.0
        - 10.0 * {
            let seg =
                |t: f64| 0.5 * (t * (big * big - t * t).sqrt() + big * big * (t / big).det_asin());
            2.0 * (seg(6.0 - zc) - seg(-6.0 - zc))
        };
    for per_side in [true, false] {
        let what = format!("per side {per_side}");
        let b = solid(&bore_tangent_to_floor(per_side), &what);
        near(vol(&b.body), expected, 1e-4, &what);
        full_solid(&b.body, &what);
    }
}

/// `a_planar_face_with_a_slit_for_an_inner_bound_keeps_the_solid_closed`: the unit cube whose
/// top face has a second bound, one edge run out and back (a slit of no area), either way
/// round. Six faces, V = 1, A = 6.
#[test]
fn a_planar_face_with_a_slit_for_an_inner_bound_keeps_the_solid_closed() {
    for (what, first, second) in [
        ("out then back", ".F.", ".T."),
        ("back then out", ".T.", ".F."),
    ] {
        let b = solid(&cube_with_slit(first, second), what);
        assert_eq!(faces(&b.body), 6, "{what}");
        near(vol(&b.body), 1.0, 1e-6, what);
        near(area(&b.body), 6.0, 1e-6, what);
    }
}

/// `a_face_no_shell_lists_is_a_one_face_sheet` (step-brep's `issue_2581_faceted_brep.rs`): a
/// bare `FACE_SURFACE` of a `POLY_LOOP` triangle (9 × 7) that no shell lists is a one-face
/// sheet of area 31.5; styled and on a layer, it still is.
#[test]
fn a_face_no_shell_lists_is_a_one_face_sheet() {
    let text = bare_triangle_face();
    let b = one(&text, "bare");
    assert_eq!(b.kind, SolidOrSheet::Sheet);
    assert_eq!(faces(&b.body), 1);
    near(area(&b.body), 31.5, 1e-9, "bare");
    let styled = text.replace(
        "#12=FACE_SURFACE('',(#7),#11,.T.);",
        "#12=FACE_SURFACE('',(#7),#11,.T.);
#13=PRESENTATION_STYLE_ASSIGNMENT(());
#14=STYLED_ITEM('',(#13),#12);
#15=PRESENTATION_LAYER_ASSIGNMENT('1','',(#12));",
    );
    let b = one(&styled, "styled");
    assert_eq!(faces(&b.body), 1);
}

/// `a_part_read_finer_than_its_file_states_keeps_its_vertices_within_their_tolerances`
/// (`bent_strip_micrometre_cuts.step`, #22579): SolidCraft's export of a bent strip whose cuts
/// leave edges 6.955e-5 mm long in a file stating 9.17e-5 mm. It reads closed, 9 faces, and the
/// full check passes it.
#[test]
fn a_part_read_finer_than_its_file_states_keeps_its_vertices_within_their_tolerances() {
    let b = solid(
        include_str!("data/bent_strip_micrometre_cuts.step"),
        "strip",
    );
    assert_eq!(faces(&b.body), 9);
    full_solid(&b.body, "strip");
}

/// `a_face_between_two_coincident_edges_imports_as_the_plain_block_and_splits` (#25731): the
/// stepped block (section (0,0) (10,0) (10,2) (5,2) (5,1) (0,1), 10 long: 150 mm³), plain and
/// with a sliver face between a line and an arc bulging 1.54e-9 mm, within the file's 1e-5. Both
/// are the plain block, 8 faces, and the full check passes them; split by a plane they part into
/// the closed-form halves. The arc bulging 2e-5 bounds a face of its own: 9 faces, as the file
/// writes them, and the check passes that too.
#[test]
fn a_face_between_two_coincident_edges_imports_as_the_plain_block_and_splits() {
    let (x, y, z) = ([1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]);
    let splits: [([f64; 3], [f64; 3], [f64; 2]); 5] = [
        ([0.0, 5.0, 0.0], y, [50.0, 100.0]),
        ([0.0, 2.5, 0.0], y, [25.0, 125.0]),
        ([2.0, 0.0, 0.0], x, [30.0, 120.0]),
        ([0.0, 0.0, 1.5], z, [25.0, 125.0]),
        ([4.99995, 0.0, 0.0], x, [74.99925, 75.00075]),
    ];
    for (what, text) in [("plain", STEPPED_BLOCK_PLAIN), ("lens", STEPPED_BLOCK_LENS)] {
        let b = solid(text, what);
        assert_eq!(faces(&b.body), 8, "{what}");
        assert!(
            (vol(&b.body) - 150.0).abs() < 1e-9,
            "{what}: {}",
            vol(&b.body)
        );
        full_solid(&b.body, what);
        for (origin, normal, expected) in &splits {
            let at = format!("{what} at {origin:?}");
            let mut parts = split_volumes(&b.body, *origin, *normal, &at);
            parts.sort_by(f64::total_cmp);
            assert_eq!(parts.len(), 2, "{at}");
            for (got, want) in parts.iter().zip(expected) {
                assert!(
                    (got - want).abs() < 1e-9,
                    "{at}: {parts:?} against {expected:?}"
                );
            }
        }
    }
    let wide = solid(STEPPED_BLOCK_WIDE_LENS, "wide");
    assert_eq!(faces(&wide.body), 9);
    full_solid(&wide.body, "wide");
}

// ---------------------------------------------------------------------------------------------
// Mapped items and placements

/// The boxes of the file's bodies where its placements put them (the corners of each body's
/// vertices mapped), one per distinct place, ordered by their low x. A placement that cannot be
/// formed places nothing.
#[track_caller]
fn placed_boxes(text: &str) -> Vec<([f64; 3], [f64; 3])> {
    let imp = imported(text);
    assert!(imp.unbuilt.is_empty(), "{:?}", imp.unbuilt);
    let mut boxes: Vec<([f64; 3], [f64; 3])> = Vec::new();
    for p in &imp.read.products.placed {
        let Some(map) = p.world.placed() else {
            continue;
        };
        let b = imp.built.iter().find(|b| b.entity == p.body).unwrap();
        let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
        for v in b.body.vertices() {
            let q = map.apply(v.point());
            for (k, c) in [q.x, q.y, q.z].into_iter().enumerate() {
                lo[k] = lo[k].min(c);
                hi[k] = hi[k].max(c);
            }
        }
        let same = |a: &([f64; 3], [f64; 3])| {
            (0..3).all(|k| (a.0[k] - lo[k]).abs() < 1e-9 && (a.1[k] - hi[k]).abs() < 1e-9)
        };
        if !boxes.iter().any(same) {
            boxes.push((lo, hi));
        }
    }
    boxes.sort_by(|a, b| a.0[0].total_cmp(&b.0[0]));
    boxes
}

#[track_caller]
fn near3(got: [f64; 3], want: [f64; 3], what: &str) {
    assert!(
        (0..3).all(|k| (got[k] - want[k]).abs() < 1e-6),
        "{what}: {got:?} against {want:?}"
    );
}

/// `a_mapped_item_placed_by_an_operator_without_its_description_comes_in` (#2340): an operator
/// whose description is left out still places the cube at its origin: the row's cubes at x = 0,
/// 30 and 60.
#[test]
fn a_mapped_item_placed_by_an_operator_without_its_description_comes_in() {
    for op in [
        "('','',$,$,#5020,1.,$)",
        "('',$,$,#5020,1.,$)",
        "('','',#5090,$,#5020,1.,$)",
        "('',#5090,$,#5020,1.,$)",
    ] {
        let text = mapped_cube_row("#5090=DIRECTION('',(1.,0.,0.));\n").replace(
            "#5021=AXIS2_PLACEMENT_3D('',#5020,$,$)",
            &format!("#5021=CARTESIAN_TRANSFORMATION_OPERATOR_3D{op}"),
        );
        let boxes = placed_boxes(&text);
        assert_eq!(boxes.len(), 3, "{op}: {boxes:?}");
        for (b, x) in boxes.iter().zip([0.0, 30.0, 60.0]) {
            assert!((b.0[0] - x).abs() < 1e-6, "{op}: {boxes:?}");
        }
    }
}

/// `a_mapped_item_placed_by_an_operator_without_axis2_takes_the_standard_y`: an operator with no
/// `axis2` takes +Y made orthogonal to `axis3` and `axis1` (ISO 10303-42 `second_proj_axis`):
/// `axis1` = -X with `axis3` = +Z (a mirror, both description forms) places the cube at x
/// 59..60, y 0..1, as `axis1` = +Y with `axis2` = -X (a quarter turn about Z) does.
#[test]
fn a_mapped_item_placed_by_an_operator_without_axis2_takes_the_standard_y() {
    let ops = [
        "('','',#5093,$,#5020,1.,#5092)",
        "('',#5093,$,#5020,1.,#5092)",
        "('','',#5091,#5093,#5020,1.,#5092)",
    ];
    placed_by_y_operators(&ops);
}

/// The same test's fourth operator: `axis1` = +Y and no `axis2`, where the standard's +Y made
/// orthogonal to `axis1` vanishes; SolidCraft takes `axis3` x `axis1`, the same quarter turn.
#[test]
fn a_mapped_item_placed_by_an_operator_without_axis2_with_axis1_along_y() {
    placed_by_y_operators(&["('','',#5091,$,#5020,1.,#5092)"]);
}

#[track_caller]
fn placed_by_y_operators(ops: &[&str]) {
    let axes = "#5091=DIRECTION('',(0.,1.,0.));\n#5092=DIRECTION('',(0.,0.,1.));\n#5093=DIRECTION('',(-1.,0.,0.));\n";
    for op in ops {
        let text = mapped_cube_row(axes).replace(
            "#5021=AXIS2_PLACEMENT_3D('',#5020,$,$)",
            &format!("#5021=CARTESIAN_TRANSFORMATION_OPERATOR_3D{op}"),
        );
        let boxes = placed_boxes(&text);
        assert_eq!(boxes.len(), 3, "{op}: {boxes:?}");
        near3(boxes[2].0, [59.0, 0.0, 0.0], op);
        near3(boxes[2].1, [60.0, 1.0, 1.0], op);
    }
}

/// `a_mapped_item_placed_by_an_operator_with_skew_axes_is_placed_on_their_orthonormal_frame`:
/// `axis1` and `axis2` off the right angle derive the global axes (ISO 10303-42 `base_axis`),
/// never a shear: the cube at x = 60 unturned, 1 × 1 × 1, or 2 × 3 × 4 by a non-uniform operator.
#[test]
fn a_mapped_item_placed_by_an_operator_with_skew_axes_is_placed_on_their_orthonormal_frame() {
    let axes = "#5091=DIRECTION('',(1.,0.,1.));\n#5092=DIRECTION('',(1.,1.,0.));\n#5093=DIRECTION('',(0.,0.,1.));\n";
    for (op, size) in [
        ("_3D('','',#5091,#5092,#5020,1.,#5093)", [1.0, 1.0, 1.0]),
        (
            "_3D_NON_UNIFORM('','',#5091,#5092,#5020,2.,#5093,3.,4.)",
            [2.0, 3.0, 4.0],
        ),
    ] {
        let text = mapped_cube_row(axes).replace(
            "#5021=AXIS2_PLACEMENT_3D('',#5020,$,$)",
            &format!("#5021=CARTESIAN_TRANSFORMATION_OPERATOR{op}"),
        );
        let boxes = placed_boxes(&text);
        assert_eq!(boxes.len(), 3, "{op}: {boxes:?}");
        near3(boxes[2].0, [60.0, 0.0, 0.0], op);
        near3(boxes[2].1, [60.0 + size[0], size[1], size[2]], op);
    }
}

/// `a_later_placement_can_reach_the_cube_when_the_first_overflows`: a nested mapped item whose
/// first outer scale and nested scale multiply past the finite range places nothing: it is
/// left out and said, naming the nested mapped item (#5103), as the pin's walk does
/// ("mapped item #5103: non-finite composed placement", PF3203, PF5012); the second outer
/// scale, the nested one's inverse, places the unit cube.
#[test]
fn a_later_placement_can_reach_the_cube_when_the_first_overflows() {
    let text = nested_scaled_cube("#5003,#5013");
    let imp = imported(&text);
    let worlds: Vec<_> = imp.read.products.placed.iter().map(|p| p.world).collect();
    assert!(worlds.iter().all(|w| w.placed().is_some()), "{worlds:?}");
    assert_eq!(
        imp.read.report.warnings,
        [ImportWarning::MappedItemLeftOut {
            item: 5103,
            why: MappedFault::NotFinite
        }]
    );
    let boxes = placed_boxes(&text);
    assert_eq!(boxes.len(), 1, "{boxes:?}");
    let (lo, hi) = boxes[0];
    near3(
        [hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]],
        [1.0; 3],
        "the unit cube",
    );
}

// ---------------------------------------------------------------------------------------------
// A product structure the walk cannot follow leaves out what it cannot reach, never the file
// (row PF5012, the pin's kernel walk `node` and `rep_bodies`, SolidCraft `step_in/tests.rs`).

/// `assembly_cycles_are_bounded`: A contains B contains A. Every product is somebody's
/// component, so no root: the solid is still read, placed by no instance.
#[test]
fn assembly_cycles_are_bounded() {
    let mut t = String::from(HEAD);
    t += "#8=PRODUCT_DEFINITION_CONTEXT('part definition',#9,'design');\n#9=APPLICATION_CONTEXT('');\n";
    t += &cube_entities();
    t += &context(20, "(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.))");
    t += &product(50, "A");
    t += &product(70, "B");
    t += "#60=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#101),#20);\n#61=SHAPE_DEFINITION_REPRESENTATION(#54,#60);\n";
    t += "#90=NEXT_ASSEMBLY_USAGE_OCCURRENCE('1','','',#50,#70,$);\n#91=NEXT_ASSEMBLY_USAGE_OCCURRENCE('2','','',#70,#50,$);\n";
    t += TAIL;
    let imp = imported(&t);
    assert_eq!((imp.built.len(), imp.unbuilt.len()), (1, 0));
    assert!(imp.read.products.instances.is_empty());
    assert!(imp.read.products.placed.is_empty());
}

/// The pin's `unreached_file`: a cube in product A (#50), B (#70), Top (#90) and `usages`;
/// what the read warns of.
fn unreached(usages: &str) -> Vec<String> {
    unreached_import(usages)
        .read
        .report
        .warnings
        .iter()
        .map(ToString::to_string)
        .collect()
}

/// The file of [`unreached`] read, its cube built.
fn unreached_import(usages: &str) -> Import {
    let mut t = String::from(HEAD);
    t += "#8=PRODUCT_DEFINITION_CONTEXT('part definition',#9,'design');\n#9=APPLICATION_CONTEXT('');\n";
    t += &cube_entities();
    t += &context(20, "(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.))");
    t += &product(50, "A");
    t += &product(70, "B");
    t += &product(90, "Top");
    t += "#60=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#101),#20);\n#61=SHAPE_DEFINITION_REPRESENTATION(#54,#60);\n";
    t += usages;
    t += TAIL;
    let imp = imported(&t);
    assert_eq!((imp.built.len(), imp.unbuilt.len()), (1, 0));
    imp
}

/// A link that places a component never joins two products' shapes, whatever became of the
/// occurrence it was for (row PF7478). A's cube is in #60 and Top's own representation #192 is
/// empty; #194 links the two without a transformation. With nothing said of it, #194 makes the
/// cube Top's own. Named by a `CONTEXT_DEPENDENT_SHAPE_REPRESENTATION` it only places A: the
/// cube is then never Top's, whether A's usage has its parent, names one the file has not, or
/// is not to be found.
#[test]
fn a_placement_link_of_a_broken_usage_joins_no_shapes() {
    let link = "#192=SHAPE_REPRESENTATION('',(),#20);\n#193=SHAPE_DEFINITION_REPRESENTATION(#94,#192);\n#194=REPRESENTATION_RELATIONSHIP('','',#60,#192);\n";
    let usage = |id: u64, parent: u64| {
        format!("#{id}=NEXT_ASSEMBLY_USAGE_OCCURRENCE('1','','',#{parent},#50,$);\n")
    };
    let shape = |id: u64, of: u64| format!("#{id}=PRODUCT_DEFINITION_SHAPE('','',#{of});\n");
    let places = |id: u64, shape: &str| {
        format!("#{id}=CONTEXT_DEPENDENT_SHAPE_REPRESENTATION(#194,{shape});\n")
    };
    let broken = usage(190, 999) + &shape(191, 190) + &places(195, "#191");
    let valid = usage(196, 90) + &shape(197, 196) + &places(198, "#197");
    // For each placement of the cube: the product it is in, and whether it has a place.
    for (what, records, expected) in [
        ("a plain link", usage(190, 999), vec![("Top", true)]),
        (
            "a link given for A's own shape",
            usage(190, 999) + &places(195, "#54"),
            vec![("Top", true)],
        ),
        ("a usage without its parent", broken.clone(), vec![]),
        ("a usage in Top", valid.clone(), vec![("A", false)]),
        ("both", format!("{broken}{valid}"), vec![("A", false)]),
        (
            "a placement of a shape not in the file",
            usage(190, 999) + &places(195, "#998"),
            vec![],
        ),
        (
            "a placement that names no shape",
            usage(190, 999) + &places(195, "$"),
            vec![],
        ),
    ] {
        let imp = unreached_import(&format!("{link}{records}"));
        let tree = &imp.read.products;
        let found: Vec<(&str, bool)> = tree
            .placements_of(101)
            .map(|p| {
                let part = tree.instances[p.instance].part;
                (
                    tree.parts[part].name.as_str(),
                    matches!(p.world, World::Placed(_)),
                )
            })
            .collect();
        assert_eq!(found, expected, "{what}");
    }
}

/// `an_orphan_chain_is_not_called_a_cycle` (row PF7478): a usage whose parent is not in the
/// file is left out and named, the solid comes in, and the products under it are said to be
/// reached by no top-level product.
#[test]
fn an_orphan_chain_is_not_called_a_cycle() {
    let said = unreached(
        "#190=NEXT_ASSEMBLY_USAGE_OCCURRENCE('1','','',#999,#50,$);\n#191=NEXT_ASSEMBLY_USAGE_OCCURRENCE('2','','',#50,#70,$);\n",
    );
    assert_eq!(said.len(), 2, "{said:?}");
    assert!(
        said[0].starts_with("left out: ") && said[0].contains("#190") && said[0].contains("#999"),
        "{said:?}"
    );
    assert!(
        said[1].starts_with("2 product definition(s) are not reachable from any top-level product (first #50, \"A\")"),
        "{said:?}"
    );
}

/// `an_assembly_cycle_with_no_top_level_product_is_said` and
/// `a_product_under_a_rootless_cycle_is_counted_and_the_cycle_named`.
#[test]
fn a_cycle_no_top_level_product_reaches_is_said() {
    let two = "#190=NEXT_ASSEMBLY_USAGE_OCCURRENCE('1','','',#50,#70,$);\n#191=NEXT_ASSEMBLY_USAGE_OCCURRENCE('2','','',#70,#50,$);\n";
    let under = "#192=NEXT_ASSEMBLY_USAGE_OCCURRENCE('3','','',#70,#90,$);\n";
    for (usages, n) in [(two.to_owned(), 2), (format!("{two}{under}"), 3)] {
        let said = unreached(&usages);
        assert_eq!(said.len(), 1, "{said:?}");
        assert!(
            said[0].starts_with(&format!("{n} product definition(s) are not reachable from any top-level product, and some of them are components of one another (first #50, \"A\")")),
            "{said:?}"
        );
    }
}

/// `a_cycle_under_a_top_level_product_is_not_called_unreachable`: it is walked and has its own
/// warning.
#[test]
fn a_cycle_under_a_top_level_product_is_not_called_unreachable() {
    let said = unreached(
        "#190=NEXT_ASSEMBLY_USAGE_OCCURRENCE('1','','',#50,#70,$);\n#191=NEXT_ASSEMBLY_USAGE_OCCURRENCE('2','','',#70,#50,$);\n#192=NEXT_ASSEMBLY_USAGE_OCCURRENCE('3','','',#90,#50,$);\n",
    );
    assert_eq!(said.len(), 1, "{said:?}");
    assert!(said[0].starts_with("assembly: "), "{said:?}");
}

/// `exponential_assemblies_are_bounded`: P0 uses P1 twice, P1 uses P2 twice, … 30 levels,
/// 2^30 uses if followed blindly. The walk stops at `MAX_VISITS` instances and
/// [`scx_step::MAX_PLACED`] bodies, says so, and the cube is read once.
#[test]
fn exponential_assemblies_are_bounded() {
    let mut t = String::from(HEAD);
    t += "#8=PRODUCT_DEFINITION_CONTEXT('part definition',#9,'design');\n#9=APPLICATION_CONTEXT('');\n";
    t += &cube_entities();
    t += &context(20, "(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.))");
    let levels = 30u64;
    for l in 0..=levels {
        t += &product(1000 + l * 10, &format!("P{l}"));
        if l < levels {
            for k in 0..2 {
                t += &format!(
                    "#{}=NEXT_ASSEMBLY_USAGE_OCCURRENCE('','','',#{},#{},$);\n",
                    2000 + l * 10 + k,
                    1000 + l * 10,
                    1000 + (l + 1) * 10
                );
            }
        }
    }
    t += &format!(
        "#60=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#101),#20);\n#61=SHAPE_DEFINITION_REPRESENTATION(#{},#60);\n",
        1000 + levels * 10 + 4
    );
    t += TAIL;
    let imp = imported(&t);
    assert_eq!((imp.built.len(), imp.unbuilt.len()), (1, 0));
    let placed = imp.read.products.placed.len();
    assert!(placed > 0 && placed <= scx_step::MAX_PLACED, "{placed}");
    let said: Vec<String> = imp
        .read
        .report
        .warnings
        .iter()
        .map(ToString::to_string)
        .collect();
    assert!(said.iter().any(|w| w.contains("left out")), "{said:?}");
    assert!(
        imp.read
            .report
            .warnings
            .contains(&ImportWarning::BodiesLeftOut {
                limit: scx_step::MAX_PLACED
            })
    );
}

/// `failed_mappings_keep_the_source_product`: a mapped item whose map's origin is missing, and
/// one whose placement is not finite, place nothing and are said; the cube they would have
/// copied is not a template then, and comes in once as its own product's.
#[test]
fn failed_mappings_keep_the_source_product() {
    let missing = mapped_cube_row(MAPPED_CUBE_PRODUCT).replace(
        "REPRESENTATION_MAP(#4000,#60)",
        "REPRESENTATION_MAP(#99999,#60)",
    );
    for (text, item) in [(missing, 5003), (nested_scaled_cube("#5003"), 5103)] {
        let imp = imported(&text);
        let products = &imp.read.products;
        let placed: Vec<_> = products
            .placed
            .iter()
            .filter(|p| p.world.placed().is_some())
            .collect();
        assert_eq!(placed.len(), 1, "{:?}", products.placed);
        let part = products.instances[placed[0].instance].part;
        assert_eq!(products.parts[part].name, "cube");
        let said: Vec<String> = imp
            .read
            .report
            .warnings
            .iter()
            .map(ToString::to_string)
            .collect();
        assert!(
            said.iter()
                .any(|w| w.starts_with(&format!("mapped item #{item}: left out"))),
            "{said:?}"
        );
    }
}

// ---------------------------------------------------------------------------------------------
// Refusals

/// `a_failed_step_import_names_each_rejected_solid_despite_a_property_warning`: two solids each
/// of an empty shell, beside a property the reader does not use. Nothing is built, and each
/// solid is named with why. (SolidCraft's `body_index` selection of one solid is the app's.)
#[test]
fn a_failed_step_import_names_each_rejected_solid_despite_a_property_warning() {
    let text = format!(
        "{HEAD}#1=MANIFOLD_SOLID_BREP('First',#2);\n\
         #2=CLOSED_SHELL('',());\n\
         #3=PROPERTY_DEFINITION('finish','',#1);\n\
         #4=PROPERTY_DEFINITION_REPRESENTATION(#3,#5);\n\
         #5=REPRESENTATION('',(),$);\n\
         #6=MANIFOLD_SOLID_BREP('Second',#7);\n\
         #7=CLOSED_SHELL('',());\n\
         #8=SHAPE_REPRESENTATION('',(#1,#6),$);\n{TAIL}"
    );
    let imp = imported(&text);
    assert!(imp.built.is_empty(), "{:?}", imp.built.len());
    let named: Vec<u64> = imp.unbuilt.iter().map(|u| u.entity).collect();
    assert_eq!(named, [1, 6], "{:?}", imp.unbuilt);
    for u in &imp.unbuilt {
        let why = format!("{:?}", u.why);
        assert!(why.contains("EmptyShell"), "#{}: {why}", u.entity);
    }
}

/// `a_file_whose_only_face_cannot_be_made_names_it_and_how_far_off`: a sheet whose one face's
/// circle lies 1.5 mm off its plane is not built, and the refusal says how far.
#[test]
fn a_file_whose_only_face_cannot_be_made_names_it_and_how_far_off() {
    let text = format!(
        "{HEAD}
#1=CARTESIAN_POINT('',(0.,0.,10.));
#2=DIRECTION('',(0.,0.,1.));
#3=DIRECTION('',(1.,0.,0.));
#4=AXIS2_PLACEMENT_3D('',#1,#2,#3);
#5=CARTESIAN_POINT('',(5.,0.,10.));
#6=VERTEX_POINT('',#5);
#7=CIRCLE('',#4,5.);
#8=EDGE_CURVE('',#6,#6,#7,.T.);
#9=ORIENTED_EDGE('',*,*,#8,.T.);
#10=EDGE_LOOP('',(#9));
#11=FACE_OUTER_BOUND('',#10,.T.);
#12=CARTESIAN_POINT('',(0.,0.,11.5));
#13=AXIS2_PLACEMENT_3D('',#12,#2,#3);
#14=PLANE('',#13);
#15=ADVANCED_FACE('Lid',(#11),#14,.T.);
#16=OPEN_SHELL('',(#15));
#17=SHELL_BASED_SURFACE_MODEL('Sheet',(#16));
#18=SHAPE_REPRESENTATION('',(#17),$);
{TAIL}"
    );
    let imp = imported(&text);
    assert!(imp.built.is_empty());
    assert_eq!(imp.unbuilt.len(), 1, "{:?}", imp.unbuilt);
    let u = &imp.unbuilt[0];
    assert_eq!(u.entity, 17);
    match &u.why {
        scx_step::BuildError::GapPastBody { entity, gap, .. } => {
            assert_eq!(*entity, 8);
            assert!((1.5..1.5 + 1e-6).contains(gap), "{gap}");
        }
        other => panic!("{other:?}"),
    }
}

// ---------------------------------------------------------------------------------------------
// The lifted Bezier block

/// `a_part_smlibs_check_fails_is_reported_at_import_by_name` (#17689,
/// `block_edge_off_its_face.step`): the block whose edge is lifted 2 µm off its Bezier face, as
/// SolidCraft's writer gives it, is the regression file. As written (the edge on its face) the
/// block reads with the file's topology (6, 13, 9), nothing raised, and passes the full check.
/// Lifted, scx raises the lifted edge's accuracies to the 2 µm it is off its face and records
/// it; the edge #320 between the lifted vertices is then shorter than that accuracy and is
/// collapsed (recorded), so the block reads (6, 12, 8) where SolidCraft keeps the file's edge
/// and SMLib's check fails it. (SolidCraft's wording of that check is the app's.)
#[test]
fn a_part_smlibs_check_fails_is_reported_at_import_by_name() {
    let text = lifted_bezier_block(2e-3);
    assert_eq!(text, include_str!("data/block_edge_off_its_face.step"));
    let counts = |b: &Brep| (b.faces().len(), b.edges().len(), b.vertices().len());
    let lifted = imported(&text);
    assert!(lifted.unbuilt.is_empty(), "{:?}", lifted.unbuilt);
    assert_eq!(lifted.built.len(), 1);
    let b = &lifted.built[0];
    assert_eq!(counts(&b.body), (6, 12, 8));
    assert!(
        b.raised
            .iter()
            .any(|r| r.entity == 332 && (r.after - 2e-3).abs() < 1e-5),
        "{:?}",
        b.raised
    );
    assert!(
        b.notes
            .iter()
            .any(|n| format!("{n:?}").starts_with("CollapsedWithinAccuracy { edge: 320,")),
        "{:?}",
        b.notes
    );
    let clean = one(&lifted_bezier_block(0.0), "on its face");
    assert_eq!(counts(&clean.body), (6, 13, 9));
    assert!(clean.raised.is_empty(), "{:?}", clean.raised);
    full_solid(&clean.body, "on its face");
}

/// The options SolidCraft reads a STEP file with (its `step_in` `Reading::options`): units
/// assumed, gaps closed, a refused solid kept as surfaces, gaps proved to the source; healed
/// or not.
fn solidcraft_opts(heal: bool) -> ReadOptions {
    let opts = ReadOptions::default()
        .assuming_units(Units::default())
        .closing_gaps()
        .keeping_refused_as_surfaces()
        .proving_to(scx_step::ProvedTo::Source);
    if heal { opts.healing() } else { opts }
}

/// The file's one body read with `opts` under `proofs`, built with no refusal, and the Full
/// check's verdict on it under the same proofs.
#[track_caller]
fn read_one_under(
    text: &str,
    opts: &ReadOptions,
    proofs: scx_brep::op::Proofs,
    what: &str,
) -> (Built, scx_check::Findings) {
    let ex = scx_p21::parse(text).unwrap().exchange;
    let (doc, stop) = (Document::default(), Stop::new());
    let settings = Settings::new().with_proofs(proofs);
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let imp = import(&ex, opts, &mut cx).unwrap_or_else(|e| panic!("{what}: {e}"));
    assert!(imp.unbuilt.is_empty(), "{what}: {:?}", imp.unbuilt);
    assert_eq!(imp.built.len(), 1, "{what}");
    let b = imp.built.into_iter().next().unwrap();
    assert!(b.surfaces.is_none(), "{what}: built as surfaces");
    let r = scx_check::check(&b.body, &mut cx, Scope::Full).unwrap();
    (b, r)
}

/// Row PF5011 (SolidCraft `a_block_with_an_edge_lifted_off_its_face_reads_as_written` and
/// `a_read_without_the_check_keeps_the_part_its_check_fails_as_read`): the lifted block read
/// as SolidCraft reads it, checked or not, healed or not, under Sample and Prove, is the one
/// valid solid [`a_part_smlibs_check_fails_is_reported_at_import_by_name`] reads: the 1 µm
/// edge #320, no longer than the 2 µm its curve lies off the bottom face, collapsed and
/// noted, (6, 12, 8), the Full check clean, 6000 mm³. Nothing is refused. The pin keeps the
/// edge, (6, 13, 9), and its own check fails the part (docs/12
/// `step-edge-shorter-than-its-gap-kept`).
#[test]
fn the_lifted_block_read_as_solidcraft_reads_it_is_one_valid_solid() {
    use scx_brep::op::Proofs;
    let text = lifted_bezier_block(2e-3);
    let counts = |b: &Brep| (b.faces().len(), b.edges().len(), b.vertices().len());
    for heal in [false, true] {
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let what = format!("heal {heal}, {proofs:?}");
            let (b, r) = read_one_under(&text, &solidcraft_opts(heal), proofs, &what);
            assert_eq!(b.kind, SolidOrSheet::Solid, "{what}");
            assert_eq!(counts(&b.body), (6, 12, 8), "{what}");
            assert!(
                b.notes.iter().any(|n| matches!(
                    n,
                    Note::CollapsedWithinAccuracy { edge: 320, accuracy, .. }
                        if (accuracy - 2e-3).abs() < 1e-5
                )),
                "{what}: {:?}",
                b.notes
            );
            assert!(
                r.list.is_empty() && r.class == Class::Solid,
                "{what}: {r:?}"
            );
            near(vol(&b.body), 6000.0, 1e-6, &what);
        }
    }
}

/// Row PF5011 (SolidCraft `nearly_round_spindle_torus_pin_end_in_halves_imports_whole`): the
/// nearly round spindle pin end ([`a_nearly_round_spindle_pin_end_in_halves_imports_whole`]
/// in `tp_kernel`) read as SolidCraft reads it, under Sample and Prove: one closed solid of
/// four faces, the Full check clean, the apex vertex #18 raised to the 3.62e-5 mm it lies
/// off its meridians (√(0.005² + 0.345²) − 0.345) and nothing collapsed; volume and area the
/// closed forms (the pin's `pin_end` with the cylinder and its disc).
#[test]
fn the_spindle_pin_end_read_as_solidcraft_reads_it_is_one_valid_solid() {
    use scx_brep::op::Proofs;
    let text = include_str!("data/spindle_pin_end_in_halves.step");
    let (major, minor) = (0.005_f64, 0.345_f64);
    let outer = major + minor;
    let c = (minor * minor - major * major).sqrt();
    let s = |a: f64| {
        0.5 * (a * (minor * minor - a * a).max(0.0).sqrt() + minor * minor * (a / minor).asin())
    };
    let volume = PI
        * (major * major * c + minor * minor * c - c * c * c / 3.0 + 2.0 * major * s(c))
        + 4.0 * PI * major * (s(minor) - s(c))
        + 2.0 * PI * outer * outer;
    let want_area = 2.0 * PI * minor * (major * (-major / minor).acos() + c)
        + 4.0 * PI * outer
        + PI * outer * outer;
    let gap = major.hypot(minor) - minor;
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let what = format!("{proofs:?}");
        let (b, r) = read_one_under(text, &solidcraft_opts(false), proofs, &what);
        assert_eq!(b.kind, SolidOrSheet::Solid, "{what}");
        assert_eq!(b.body.faces().len(), 4, "{what}");
        assert!(
            r.list.is_empty() && r.class == Class::Solid,
            "{what}: {r:?}"
        );
        assert!(
            !b.notes.iter().any(|n| matches!(
                n,
                Note::EdgeCollapsed { .. } | Note::CollapsedWithinAccuracy { .. }
            )),
            "{what}: {:?}",
            b.notes
        );
        assert!(
            b.raised
                .iter()
                .any(|x| x.entity == 18 && x.after >= gap && x.after < 1.01 * gap),
            "{what}: {:?}",
            b.raised
        );
        near(vol(&b.body), volume, 1e-6, &what);
        near(area(&b.body), want_area, 1e-6, &what);
    }
}

/// `a_block_with_a_slit_is_read_with_the_slit_and_the_check_fails_it` (PF4969): the faulty
/// STEP fixture SolidCraft's tests may read in place of `block_edge_off_its_face.step`, whose
/// fault import takes up (above). [`scx_check::faulty::STEP_BLOCK_WITH_A_SLIT`], the block
/// `[0, 10]^3` with a line edge from `(0, 0, 10)` to `(3, 3, 10)` its top face runs out along
/// and back, reads as written (6, 13, 9), nothing raised or found at import, and the check
/// reports the slit, one `Finding::Slit` for that face and edge, under `Scope::Feature` (the
/// scope SolidCraft's kept check runs) and `Scope::Full`; `Import` and `Stitched` pass it.
#[test]
fn a_block_with_a_slit_is_read_with_the_slit_and_the_check_fails_it() {
    use scx_check::Finding;
    let imp = imported(scx_check::faulty::STEP_BLOCK_WITH_A_SLIT);
    assert!(imp.unbuilt.is_empty(), "{:?}", imp.unbuilt);
    assert_eq!(imp.built.len(), 1);
    let b = &imp.built[0];
    assert!(matches!(b.kind, SolidOrSheet::Solid), "{:?}", b.kind);
    let body = &b.body;
    assert_eq!(
        (
            body.faces().len(),
            body.edges().len(),
            body.vertices().len()
        ),
        (6, 13, 9)
    );
    assert!(b.raised.is_empty(), "{:?}", b.raised);
    assert!(
        b.findings.list.is_empty() && b.findings.undecided.is_empty(),
        "{:?}",
        b.findings
    );
    for scope in [Scope::Import, Scope::Stitched] {
        let r = run(|cx| scx_check::check(body, cx, scope)).unwrap();
        assert!(r.is_clean(), "{scope:?}: {r:?}");
    }
    for scope in [Scope::Feature, Scope::Full] {
        let r = run(|cx| scx_check::check(body, cx, scope)).unwrap();
        assert!(r.undecided.is_empty(), "{scope:?}: {r:?}");
        let [Finding::Slit { face, edge, .. }] = r.list.as_slice() else {
            panic!("{scope:?}: one slit wanted: {r:?}");
        };
        let ends = body.edge(*edge).unwrap().ends().map(|v| {
            let p = body.vertex(v).unwrap().point();
            [p.x, p.y, p.z]
        });
        assert!(
            ends == [[0.0, 0.0, 10.0], [3.0, 3.0, 10.0]]
                || ends == [[3.0, 3.0, 10.0], [0.0, 0.0, 10.0]],
            "{scope:?}: {ends:?}"
        );
        let face = body.face(*face).unwrap();
        assert!(
            face.loops()
                .flat_map(|l| l.uses())
                .all(|u| u.start().point().z == 10.0),
            "{scope:?}: the slit's face is not the top"
        );
    }
}

/// `a_placement_that_scales_a_part_is_checked_as_placed`: the block lifted 0.2 µm, placed again
/// stretched 100 times along z: the part reads (6, 13, 9) and 10 high, the second placement
/// maps it 1000 high. (Which placements SolidCraft runs SMLib's check on is the app's.)
#[test]
fn a_placement_that_scales_a_part_is_checked_as_placed() {
    let imp = imported(&with_scaled_instance(
        &lifted_bezier_block(2e-4),
        (1.0, 1.0, 100.0),
    ));
    assert!(imp.unbuilt.is_empty(), "{:?}", imp.unbuilt);
    assert_eq!(imp.built.len(), 1);
    let b = &imp.built[0];
    assert_eq!(
        (
            b.body.faces().len(),
            b.body.edges().len(),
            b.body.vertices().len()
        ),
        (6, 13, 9)
    );
    let heights: Vec<f64> = imp
        .read
        .products
        .placed
        .iter()
        .map(|p| {
            let map = p.world.placed().unwrap();
            let zs: Vec<f64> = b.body.vertices().map(|v| map.apply(v.point()).z).collect();
            zs.iter().copied().fold(f64::NEG_INFINITY, f64::max)
                - zs.iter().copied().fold(f64::INFINITY, f64::min)
        })
        .collect();
    assert_eq!(heights.len(), 2, "{heights:?}");
    assert!(
        (heights[0] - 10.0).abs() < 1e-9 && (heights[1] - 1000.0).abs() < 1e-6,
        "{heights:?}"
    );
}

// ---------------------------------------------------------------------------------------------
// The figures a file states

/// The import's mismatches with the figures `text` states, in the pin's wording, sorted: the
/// built bodies measured in their own coordinates, each part's items those its instances' own
/// representations list (refused solids built as surfaces, which are open).
fn stated_issues(text: &str) -> Vec<String> {
    use scx_step::validation::{self, Measured, PartBodies, PartItem};
    use std::collections::BTreeMap;
    let ex = scx_p21::parse(text).unwrap().exchange;
    let opts = opts().keeping_refused_as_surfaces();
    let imp = run(|cx| import(&ex, &opts, cx)).unwrap();
    let t = &imp.read.products;
    let index = |entity: u64| imp.built.iter().position(|b| b.entity == entity);
    let parts: Vec<PartBodies> = t
        .instances
        .iter()
        .enumerate()
        .map(|(i, inst)| {
            let part = &t.parts[inst.part];
            let mut items: Vec<PartItem> = Vec::new();
            for p in t
                .placed
                .iter()
                .filter(|p| p.instance == i && p.mapped_by.is_empty())
            {
                if !items.iter().any(|x| x.item == p.body) {
                    items.push(PartItem {
                        item: p.body,
                        body: index(p.body),
                    });
                }
            }
            for u in &imp.unbuilt {
                if !items.iter().any(|x| x.item == u.entity)
                    && t.placed
                        .iter()
                        .any(|p| p.instance == i && p.body == u.entity)
                {
                    items.push(PartItem {
                        item: u.entity,
                        body: None,
                    });
                }
            }
            PartBodies {
                definition: part.definition,
                name: part.name.clone(),
                assembly: t.instances.iter().any(|c| c.parent == Some(i)),
                items,
            }
        })
        .collect();
    let stated = validation::read(&ex);
    let mut measured = BTreeMap::new();
    for i in validation::covered(&stated, &parts) {
        let b = &imp.built[i];
        let m = scx_mass::mass(
            &b.body,
            &scx_mass::MassSpec::new(RelAccuracy::new(1e-10).unwrap()),
            &mut Scratch::default(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        let c = m.centroid().map_or([0.0; 3], |c| [c.x, c.y, c.z]);
        measured.insert(
            i,
            Measured {
                volume: m.volume,
                area: m.area,
                // The outside region has a shell for each of the material's.
                shells: b
                    .body
                    .regions()
                    .filter(|r| r.is_solid())
                    .map(|r| r.shells().count())
                    .sum(),
                centroid: c,
                closed: b.kind == SolidOrSheet::Solid && b.surfaces.is_none(),
            },
        );
    }
    let mut out: Vec<String> = validation::check(&ex, &stated, &parts, &measured)
        .iter()
        .map(ToString::to_string)
        .collect();
    out.sort();
    out
}

/// `a_part_that_measures_other_than_its_file_says_is_named` (`washer.step`): the washer as its
/// file states it has no mismatch; a volume 10 % over is 9.091 % off, a centre 5 mm away is
/// named so, and its area in cm² is read as such, that of its outer shell too.
#[test]
fn a_part_that_measures_other_than_its_file_says_is_named() {
    let (v, c) = (1125.0 * PI, [0.0, 0.0, 1.5]);
    assert_eq!(
        stated_issues(&stating(WASHER, &volume_and_centre(13, v, c))),
        Vec::<String>::new()
    );
    let volume = stated_issues(&stating(WASHER, &volume_and_centre(13, v * 1.1, c)));
    assert!(
        volume.len() == 1
            && volume[0].contains("part 'washer'")
            && volume[0].contains("volume")
            && volume[0].contains("9.091% off"),
        "{volume:?}"
    );
    let centre = stated_issues(&stating(WASHER, &volume_and_centre(13, v, [5.0, 0.0, 1.5])));
    assert!(
        centre.len() == 1
            && centre[0].contains("part 'washer'")
            && centre[0].contains("centre")
            && centre[0].contains("5.0000 mm away"),
        "{centre:?}"
    );
    let area = |name: &str, cm2: f64| {
        format!(
            "#300=PROPERTY_DEFINITION('geometric validation property','surface area',#13);\n\
             #301=REPRESENTATION('',(#302),#5);\n\
             #302=MEASURE_REPRESENTATION_ITEM('{name}',AREA_MEASURE({cm2:?}),#304);\n\
             #304=DERIVED_UNIT((#305));\n#305=DERIVED_UNIT_ELEMENT(#307,2.);\n\
             #306=PROPERTY_DEFINITION_REPRESENTATION(#300,#301);\n\
             #307=( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.CENTI.,.METRE.) );\n"
        )
    };
    for (name, called) in [
        ("surface area measure", "its surface area"),
        ("wetted area measure", "its outer surface area"),
    ] {
        assert_eq!(
            stated_issues(&stating(WASHER, &area(name, 9.0 * PI))),
            Vec::<String>::new()
        );
        let off = stated_issues(&stating(WASHER, &area(name, 9.9 * PI)));
        assert!(
            off.len() == 1 && off[0].contains(called) && off[0].contains("9.091% off"),
            "{off:?}"
        );
    }
}

/// `a_part_whose_solid_came_in_open_is_said_not_checked`: the washer's bottom plane moved 5 mm
/// off its edges: its volume and centre are said not checked, its solid having come in open.
#[test]
fn a_part_whose_solid_came_in_open_is_said_not_checked() {
    let text = stating(WASHER, &volume_and_centre(13, 1125.0 * PI, [0.0, 0.0, 1.5])).replace(
        "#50=CARTESIAN_POINT('',(0.0,0.0,0.0));",
        "#50=CARTESIAN_POINT('',(0.0,0.0,-5.0));",
    );
    assert_eq!(
        stated_issues(&text),
        [
            "part 'washer': its centre the file states was not checked: some of its solids came in as open surfaces",
            "part 'washer': its volume the file states was not checked: some of its solids came in as open surfaces"
        ]
    );
}

/// `a_part_with_a_solid_not_imported_is_said_not_checked`: a second solid whose shell is a plane
/// is not built; the washer is, and the part's figures are said not checked.
#[test]
fn a_part_with_a_solid_not_imported_is_said_not_checked() {
    let text = stating(WASHER, &volume_and_centre(13, 1125.0 * PI, [0.0, 0.0, 1.5])).replace(
        "#100=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#17,#99),#5);",
        "#100=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#17,#99,#320),#5);\n#320=MANIFOLD_SOLID_BREP('',#54);",
    );
    assert_eq!(imported(&text).built.len(), 1, "the washer itself comes in");
    assert_eq!(
        stated_issues(&text),
        [
            "part 'washer': its centre the file states was not checked: some of its bodies were not imported",
            "part 'washer': its volume the file states was not checked: some of its bodies were not imported"
        ]
    );
}

/// `a_placed_parts_centre_is_checked_in_its_own_coordinates` (`cylinder_placed.step`): a part's
/// centre is checked in its own coordinates, not where the assembly puts it; a figure on the
/// assembly is not compared with the assembly's own bodies.
#[test]
fn a_placed_parts_centre_is_checked_in_its_own_coordinates() {
    let centre = |target: u64, c: [f64; 3]| {
        let [x, y, z] = c;
        format!(
            "#300=PROPERTY_DEFINITION('geometric validation property','centre',#{target});\n\
             #301=REPRESENTATION('',(#303),#5);\n\
             #303=CARTESIAN_POINT('centre point',({x:?},{y:?},{z:?}));\n\
             #306=PROPERTY_DEFINITION_REPRESENTATION(#300,#301);\n"
        )
    };
    assert_eq!(
        stated_issues(&stating(CYLINDER_PLACED, &centre(21, [0.0, 0.0, 15.0]))),
        Vec::<String>::new()
    );
    let up = 15.0 / 3f64.sqrt();
    let at_world = stated_issues(&stating(
        CYLINDER_PLACED,
        &centre(21, [40.0 + up, -25.0 + up, 10.0 + up]),
    ));
    assert!(
        at_world.len() == 1
            && at_world[0].contains("part 'cylinder_placed'")
            && at_world[0].contains("mm away"),
        "{at_world:?}"
    );
    let total = "#300=PROPERTY_DEFINITION('geometric validation property','volume',#13);\n\
         #301=REPRESENTATION('',(#302),#5);\n\
         #302=MEASURE_REPRESENTATION_ITEM('volume measure',VOLUME_MEASURE(1.),#304);\n\
         #304=DERIVED_UNIT((#305));\n#305=DERIVED_UNIT_ELEMENT(#1,3.);\n\
         #306=PROPERTY_DEFINITION_REPRESENTATION(#300,#301);\n";
    assert_eq!(
        stated_issues(&stating(CYLINDER_PLACED, total)),
        Vec::<String>::new()
    );
}

/// `a_part_placed_scaled_is_measured_in_its_own_coordinates` (`cylinder_placed.step`): the
/// cylinder placed by an operator that doubles it is placed 8 × 3000π, and measured in its own
/// coordinates: 3000π matches, 8 × 3000π is 87.5 % off.
#[test]
fn a_part_placed_scaled_is_measured_in_its_own_coordinates() {
    let text = CYLINDER_PLACED.replace(
        "#88=ITEM_DEFINED_TRANSFORMATION('','',#25,#83);",
        "#88=CARTESIAN_TRANSFORMATION_OPERATOR_3D('','',#82,$,#80,2.,#81);",
    );
    let imp = imported(&text);
    let map = imp.read.products.placed[0].world.placed().unwrap();
    let det = {
        let [x, y, z] = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]
            .map(|d| map.apply_vec(scx_num::vector3d::Vec3::new(d[0], d[1], d[2])));
        x.dot(y.cross(z))
    };
    near(
        vol(&imp.built[0].body) * det,
        8.0 * 3000.0 * PI,
        1e-6,
        "placed twice as large",
    );
    let figures = |volume: f64| {
        format!(
            "#300=PROPERTY_DEFINITION('geometric validation property','volume and centre',#21);\n\
             #301=REPRESENTATION('',(#302,#303),#5);\n\
             #302=MEASURE_REPRESENTATION_ITEM('volume measure',VOLUME_MEASURE({volume:?}),#304);\n\
             #303=CARTESIAN_POINT('centre point',(0.,0.,15.));\n\
             #304=DERIVED_UNIT((#305));\n#305=DERIVED_UNIT_ELEMENT(#1,3.);\n\
             #306=PROPERTY_DEFINITION_REPRESENTATION(#300,#301);\n"
        )
    };
    assert_eq!(
        stated_issues(&stating(&text, &figures(3000.0 * PI))),
        Vec::<String>::new()
    );
    let placed = stated_issues(&stating(&text, &figures(8.0 * 3000.0 * PI)));
    assert!(
        placed.len() == 1 && placed[0].contains("volume") && placed[0].contains("87.500% off"),
        "{placed:?}"
    );
}

// ---------------------------------------------------------------------------------------------
// A round read at a coarse tolerance

/// `a_round_whose_edges_the_stated_tolerance_cannot_tell_apart_joins_after_import` (#3212): a
/// bar whose end's top edge is rounded 0.01 mm, written, its stated uncertainty made 0.01 mm,
/// read again and united with a box its rounded end touches, level with the box's top. One
/// solid of 1.6·2.4·0.65 + 0.4·0.15 less the round's corner (1 − π/4)r²·0.4.
#[test]
fn a_round_whose_edges_the_stated_tolerance_cannot_tell_apart_joins_after_import() {
    use scx_blend::{BlendAsk, BlendOptions, Size};
    use scx_brep::op::PlainCx;
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_step::write::{Body, WriteOptions, write_bodies};
    let r = 0.01;
    let block = |o: [f64; 3], d: [f64; 3]| {
        let f = Frame::new(
            Point3::new(o[0], o[1], o[2]),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        scx_make::block(
            &f,
            d.map(Length::from_mm),
            &mut PlainCx::new().cx(&Document::default()),
        )
        .unwrap()
        .body
    };
    let bar = block([-1.0, 0.0, 0.0], [1.0, 0.4, 0.15]);
    let edge = bar
        .edges()
        .find(|e| {
            let (a, b) = (e.start().point(), e.end().point());
            a.x.abs() < 1e-9
                && b.x.abs() < 1e-9
                && (a.z - 0.15).abs() < 1e-9
                && (b.z - 0.15).abs() < 1e-9
        })
        .unwrap()
        .id();
    let ask = BlendAsk {
        edges: vec![edge],
        size: Size::Radius(Length::from_mm(r)),
        section: scx_surface::blend::Section::Circle,
    };
    let bar = run(|cx| scx_blend::blend_with(&bar, &[ask], &BlendOptions::default(), cx))
        .unwrap()
        .done
        .body;
    let text = run(|cx| {
        write_bodies(
            "test",
            &[Body::new("bar", &bar)],
            &WriteOptions::default(),
            cx,
        )
    })
    .unwrap()
    .into_parts()
    .0
    .text;
    let line = text
        .lines()
        .find(|l| l.contains("UNCERTAINTY_MEASURE_WITH_UNIT"))
        .unwrap();
    let (head, rest) = line.split_once("LENGTH_MEASURE(").unwrap();
    let (_, tail) = rest.split_once(')').unwrap();
    let coarse = text.replace(line, &format!("{head}LENGTH_MEASURE(0.01){tail}"));
    let read = solid(&coarse, "bar");
    let base = block([0.0, -1.0, -0.5], [1.6, 2.4, 0.65]);
    let joined =
        run(|cx| scx_boolean::boolean(&read.body, &base, scx_boolean::BooleanOp::Union, cx))
            .unwrap_or_else(|e| panic!("{e}"))
            .body;
    let want = 1.6 * 2.4 * 0.65 + 0.4 * 0.15 - (1.0 - PI / 4.0) * r * r * 0.4;
    near(vol(&joined), want, 1e-9, "joined");
}
