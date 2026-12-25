// Written for solidcorex. Apache-2.0.
//! Tori, tubes and spheres read from files that write them as SolidCraft's tests do: a ring
//! bounded by its seams, a torus as a patch and the rest, a tube in windows, a wall of fitted
//! splines, a spherical triangle over a pole; and bodies of revolution written and read back.

use super::*;
use scx_brep::Document;
use scx_make::{Turn, cone, cylinder, revolve};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_step::write::{Body, WriteOptions, write_bodies};
use std::f64::consts::PI;

const MM: &str = "(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.))";

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// A ring-torus solid read, closed and clean, its volume and area (to `tol`) those of the part.
#[track_caller]
fn assert_torus_solid(what: &str, imp: &Import, volume: f64, area: f64, tol: f64) {
    let b = the_body(imp, SolidOrSheet::Solid, what);
    assert!(
        rel(vol(&b.body), volume) < tol,
        "{what}: volume {} vs {volume}",
        vol(&b.body)
    );
    assert!(
        rel(surface_area(&b.body), area) < tol,
        "{what}: area {} vs {area}",
        surface_area(&b.body)
    );
    sound_solid(what, &b.body);
}

/// SolidCraft `a_torus_bounded_by_seam_edges_imports_as_a_whole_ring`: a whole ring torus (major
/// radius 5, minor 2, about Z) whose one face is bounded by its two seams, each a SEAM_CURVE with
/// a pcurve on either side, used out and back in one loop as SEAM_EDGEs (ISO 10303-42), the way
/// AP214 and AP242 writers write a closed face. Read like ORIENTED_EDGEs, in either order round
/// the loop or with one use of each seam written as an ORIENTED_EDGE: one closed body, volume
/// 2 pi^2 R r^2 (394.784 mm^3) and area 4 pi^2 R r.
#[test]
fn a_torus_bounded_by_seam_edges_imports_as_a_whole_ring() {
    let (major, minor) = (5.0_f64, 2.0_f64);
    let outer = major + minor;
    let tau = 2.0 * PI;
    // Geometry: the torus, its tube circle at u = 0 and its ring circle at v = 0, each the 3D
    // curve of a SEAM_CURVE with its two pcurves, lines in (u, v) at u = 0, 2 pi and v = 0, 2 pi.
    let mut geometry = String::from(
        "#1=CARTESIAN_POINT('',(0.,0.,0.));\n#2=DIRECTION('',(0.,0.,1.));\n#3=DIRECTION('',(1.,0.,0.));\n#4=AXIS2_PLACEMENT_3D('',#1,#2,#3);\n",
    );
    geometry += &format!(
        "#5=TOROIDAL_SURFACE('',#4,{major:.16},{minor:.16});\n#10=CARTESIAN_POINT('',({outer:.16},0.,0.));\n#11=VERTEX_POINT('',#10);\n"
    );
    geometry += &format!(
        "#14=CARTESIAN_POINT('',({major:.16},0.,0.));\n#15=DIRECTION('',(0.,-1.,0.));\n#16=AXIS2_PLACEMENT_3D('',#14,#15,#3);\n#17=CIRCLE('',#16,{minor:.16});\n#18=CIRCLE('',#4,{outer:.16});\n"
    );
    geometry += "#40=(GEOMETRIC_REPRESENTATION_CONTEXT(2)PARAMETRIC_REPRESENTATION_CONTEXT()REPRESENTATION_CONTEXT('2D SPACE',''));\n";
    geometry += "#41=DIRECTION('',(0.,1.));\n#42=VECTOR('',#41,1.);\n#43=DIRECTION('',(1.,0.));\n#44=VECTOR('',#43,1.);\n";
    // (id of the pcurve, its line's origin in (u, v), the vector along it)
    for (pc, (u, v), along) in [
        (50, (0.0, 0.0), 42),
        (51, (tau, 0.0), 42),
        (52, (0.0, 0.0), 44),
        (53, (0.0, tau), 44),
    ] {
        let (pt, line, rep) = (pc + 10, pc + 20, pc + 30);
        geometry += &format!(
            "#{pt}=CARTESIAN_POINT('',({u:.16},{v:.16}));\n#{line}=LINE('',#{pt},#{along});\n#{rep}=DEFINITIONAL_REPRESENTATION('',(#{line}),#40);\n#{pc}=PCURVE('',#5,#{rep});\n"
        );
    }
    geometry += "#24=SEAM_CURVE('',#17,(#50,#51),.PCURVE_S1.);\n#25=SEAM_CURVE('',#18,(#52,#53),.PCURVE_S1.);\n";
    geometry += "#20=EDGE_CURVE('',#11,#11,#24,.T.);\n#19=EDGE_CURVE('',#11,#11,#25,.T.);\n";
    // Each use of a seam names the pcurve on its side of the face.
    let seam = |id: u64, edge: u64, along: bool, pcurve: u64| {
        format!(
            "#{id}=SEAM_EDGE('',*,*,#{edge},{},#{pcurve});\n",
            if along { ".T." } else { ".F." }
        )
    };
    let all_seams = format!(
        "{}{}{}{}",
        seam(21, 20, true, 50),
        seam(22, 19, true, 52),
        seam(23, 20, false, 51),
        seam(26, 19, false, 53)
    );
    let mixed = format!(
        "{}{}#23=ORIENTED_EDGE('',*,*,#20,.F.);\n#26=ORIENTED_EDGE('',*,*,#19,.F.);\n",
        seam(21, 20, true, 50),
        seam(22, 19, true, 52)
    );
    let cases = [
        (
            "tube then ring",
            all_seams.clone(),
            "#30=EDGE_LOOP('',(#21,#22,#23,#26));\n",
        ),
        (
            "ring then tube",
            all_seams,
            "#30=EDGE_LOOP('',(#22,#21,#26,#23));\n",
        ),
        (
            "seam and oriented edges",
            mixed,
            "#30=EDGE_LOOP('',(#21,#22,#23,#26));\n",
        ),
    ];
    for (what, uses, edge_loop) in cases {
        let mut t = String::from(HEAD);
        t += &geometry;
        t += &uses;
        t += edge_loop;
        t += "#31=FACE_OUTER_BOUND('',#30,.T.);\n#32=ADVANCED_FACE('',(#31),#5,.T.);\n#33=CLOSED_SHELL('',(#32));\n#34=MANIFOLD_SOLID_BREP('Ring',#33);\n";
        t += "#35=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#34),#170);\n";
        t += &context(170, MM);
        t += TAIL;
        let imp = read_text(&t);
        let (volume, area) = (
            2.0 * PI * PI * major * minor * minor,
            4.0 * PI * PI * major * minor,
        );
        assert!((volume - 394.784).abs() < 1e-3, "analytic volume {volume}");
        assert_torus_solid(what, &imp, volume, area, 1e-6);
    }
}

/// SolidCraft `a_torus_written_as_a_patch_and_the_rest_round_it_imports_whole` (#17930): a torus
/// (R 12, r 2) as two faces sharing one loop, a patch a third of the way round and half way round
/// the tube, and the rest of the torus round it, each on its own TOROIDAL_SURFACE (and again on
/// SURFACE_OF_REVOLUTIONs of a rational circle, #17929). The rest runs clockwise round the patch:
/// it is the outside of its loop. Both read as the closed torus: volume 2 pi^2 R r^2, area
/// 4 pi^2 R r.
#[test]
fn a_torus_written_as_a_patch_and_the_rest_round_it_imports_whole() {
    let (major, minor) = (12.0_f64, 2.0_f64);
    let (volume, area) = (
        2.0 * PI * PI * major * minor * minor,
        4.0 * PI * PI * major * minor,
    );
    for (what, text) in [
        (
            "toroidal",
            include_str!("../data/b19_torus_patch_and_rest.step"),
        ),
        (
            "revolved",
            include_str!("../data/b19_torus_patch_and_rest_revolved.step"),
        ),
    ] {
        assert_torus_solid(what, &read_text(text), volume, area, 1e-6);
    }
}

/// SolidCraft `a_torus_face_round_most_of_its_tube_is_formed_within_one_turn_of_it`: a torus face
/// round most of its tube off the tube's quarter lines (326 degrees of the tube from -113.8
/// degrees, as an exhaust collector has it) with a cone closing it, and a face round the whole
/// tube (300 degrees about the axis from 75 degrees, which turns its frame instead), each a closed
/// solid of its exact volume and area.
#[test]
fn a_torus_face_round_most_of_its_tube_is_formed_within_one_turn_of_it() {
    let (big, small) = (10.0f64, 3.0f64);
    let (v0, dv) = ((-113.8f64).to_radians(), 326f64.to_radians());
    for (tube, about) in [
        (Some((v0, dv)), (0.0, 2.0 * PI)),
        (None, (75f64.to_radians(), 300f64.to_radians())),
    ] {
        let imp = read_text(&torus_part(tube, about));
        let (volume, area) = match tube {
            Some((v0, dv)) => {
                // The whole torus less the segment of the tube the cone cuts off, revolved
                // (Pappus); the tube's face and the cone's.
                let gap = 2.0 * PI - dv;
                let segment = 0.5 * small * small * (gap - gap.det_sin());
                let centroid =
                    4.0 * small * (0.5 * gap).det_sin().det_powi(3) / (3.0 * (gap - gap.det_sin()));
                let middle = v0 + dv + 0.5 * gap;
                let volume = 2.0 * PI * PI * big * small * small
                    - segment * 2.0 * PI * (big + centroid * middle.det_cos());
                let ring = |v: f64| big + small * v.det_cos();
                let chord = 2.0 * small * (0.5 * gap).det_sin();
                let area =
                    2.0 * PI * small * (big * dv + small * ((v0 + dv).det_sin() - v0.det_sin()))
                        + PI * (ring(v0) + ring(v0 + dv)) * chord;
                (volume, area)
            }
            None => {
                let sweep = about.1;
                (
                    PI * small * small * big * sweep,
                    sweep * 2.0 * PI * small * big + 2.0 * PI * small * small,
                )
            }
        };
        assert_torus_solid(&format!("{tube:?}"), &imp, volume, area, 1e-6);
    }
}

/// SolidCraft `a_tube_whose_windows_together_cover_every_angle_imports_closed` (#25089): a tube of
/// radii 10 and 8, 10 high about z, with two windows through its wall (-100 to 100 degrees at z 2
/// to 4, 80 to 280 degrees at z 6 to 8), their sides in planes through the axis. Each wall is
/// one cylinder face bounded by its two rims and the two windows, with no seam. The windows
/// overlap in angle, so no ruling from rim to rim misses both. It reads as one closed body of the
/// file's 12 faces, volume pi (10^2 - 8^2) 10 less each window's, a 200 degree sector of the ring 2
/// high, (200/360) 36 pi 2 = 40 pi: 280 pi.
#[test]
fn a_tube_whose_windows_together_cover_every_angle_imports_closed() {
    let imp = read_text(include_str!(
        "../data/b19_tube_windows_covering_every_angle.step"
    ));
    let b = the_body(&imp, SolidOrSheet::Solid, "tube");
    assert_eq!(b.body.faces().count(), 12);
    assert!(rel(vol(&b.body), 280.0 * PI) < 1e-6, "{}", vol(&b.body));
    sound_solid("tube", &b.body);
}

/// SolidCraft `a_tube_with_a_fitted_edge_across_its_closed_splines_start_reads_closed` (#22462):
/// a tube 6 high whose wall is one polynomial cubic spline closed round it (eight Bezier arcs
/// approximating a circle of radius 4), in three faces: two cover arcs `first` to `first + 4`
/// either side of a wavy fitted edge at about half height, the third the other three arcs. With
/// the two faces across the start of the wall's knots (arcs 6 to 10) and turned so that they are
/// not (arcs 0 to 4), both read closed with the section's volume.
#[test]
fn a_tube_with_a_fitted_edge_across_its_closed_splines_start_reads_closed() {
    for first in [6, 0] {
        let (text, volume) = tube_with_fitted_edge_step(first);
        let imp = read_text(&text);
        let b = the_body(&imp, SolidOrSheet::Solid, &format!("first {first}"));
        // The faces meet the fitted edge within its 5e-3 mm tolerance (the file states 1e-2): its
        // 25 mm length could move the volume by 0.1 mm^3; the body's is within 1e-6 (3e-4 mm^3).
        assert!(
            rel(vol(&b.body), volume) < 1e-6,
            "first {first}: volume {}, {volume} expected",
            vol(&b.body)
        );
        no_defect_solid(&format!("first {first}"), &b.body);
    }
}

/// The same tubes, held to a full check that decides every gap (clean), in every proof mode
/// (row `PF3098`). On the tube whose faces lie off the knots' start (first 0) the fitted edge's
/// two uses (edges 1 and 4) are at their own proved bound: the import's fit records each lift
/// at most 5.091586137769697e-5 and the check's search brackets it at
/// [5.0915861334e-5, 5.0915861380e-5], straddling it, so the use's own certificate decides it
/// (`scx_check` `at_own_record`). Before, Prove and Defer left both undecided (AtAllowance),
/// and Sample decided them by the pin's sampled edge/face gap (row `PF3509`), owing
/// `EdgeFaceGap`; now Prove and Defer sample none. Since row `PF4440` Sample reads its fitted
/// uses and faces as the pin does, first by the pin's samples (its `sampled_trim_gap` and test
/// 13), so it owes `PcurveTrimSampled` and `EdgeFaceGap` on what they cleared. Since row
/// `PF4439` Sample reads curve tests 12 and 14 on an edge the whole-curve enclosure does not
/// clear by the pin's sampled minimiser (its `global_property_analysis`), owing
/// `SampledCurveMinimum` there, and nothing else.
#[test]
fn a_tube_with_a_fitted_edge_across_its_closed_splines_start_full_check_decides() {
    use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
    use scx_num::cert::{Owed, Proofs};
    for first in [6, 0] {
        let (text, _) = tube_with_fitted_edge_step(first);
        let imp = read_text(&text);
        let b = the_body(&imp, SolidOrSheet::Solid, &format!("first {first}"));
        sound_solid(&format!("first {first}"), &b.body);
        for proofs in [Proofs::Prove, Proofs::Defer, Proofs::Sample] {
            let what = format!("first {first} {proofs:?}");
            let (doc, stop) = (Document::default(), Stop::new());
            let settings = Settings::new().with_proofs(proofs);
            let mut scratch = Scratch::default();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let r = scx_check::check(&b.body, &mut cx, Scope::Full).unwrap();
            assert!(r.is_clean() && r.class == Class::Solid, "{what}: {r:?}");
            assert!(r.undecided.is_empty(), "{what}: {:?}", r.undecided);
            let sampled = |o: Owed| {
                matches!(
                    o,
                    Owed::PcurveTrimSampled | Owed::EdgeFaceGap | Owed::SampledCurveMinimum
                )
            };
            let owed_ok = if proofs == Proofs::Sample {
                r.unchecked.iter().all(|&(_, o)| sampled(o))
            } else {
                r.unchecked.is_empty()
            };
            assert!(owed_ok, "{what}: {:?}", r.unchecked);
        }
    }
}

/// SolidCraft `an_edge_over_a_spheres_pole_is_split_there`: a spherical triangle (radius 0.5)
/// whose edge runs from the equator over the sphere's pole to a vertex 1.8 degrees past it, as a
/// corner ball meets its rounds. On the sphere's parameters the pole is a line where that edge's
/// pcurve would jump half a turn. The face reads with its area by the spherical excess.
#[test]
fn an_edge_over_a_spheres_pole_is_split_there() {
    let r = 0.5f64;
    let over = (91.8f64).to_radians();
    let a = [r, 0.0, 0.0];
    let b = [0.0, r, 0.0];
    let p = [r * over.det_cos(), 0.0, r * over.det_sin()];
    let f = |x: f64| format!("{x:.17E}");
    let pt = |id: u64, q: [f64; 3]| {
        format!(
            "#{id}=CARTESIAN_POINT('',({},{},{}));\n",
            f(q[0]),
            f(q[1]),
            f(q[2])
        )
    };
    let dir = |id: u64, q: [f64; 3]| {
        format!(
            "#{id}=DIRECTION('',({},{},{}));\n",
            f(q[0]),
            f(q[1]),
            f(q[2])
        )
    };
    let mut t = String::from(HEAD);
    t += &pt(1, [0.0; 3]);
    t += &dir(2, [0.0, 0.0, 1.0]);
    t += &dir(3, [1.0, 0.0, 0.0]);
    t += "#4=AXIS2_PLACEMENT_3D('',#1,#2,#3);\n#5=SPHERICAL_SURFACE('',#4,0.5);\n";
    t += &pt(10, a);
    t += &pt(11, b);
    t += &pt(12, p);
    t += "#13=VERTEX_POINT('',#10);\n#14=VERTEX_POINT('',#11);\n#15=VERTEX_POINT('',#12);\n";
    // A to P in the x-z plane over the pole (normal -y, from x towards z); P to B (normal P x B,
    // from P); B to A on the equator (normal -z, from y towards x).
    let n = |u: [f64; 3], v: [f64; 3]| {
        let c = [
            u[1] * v[2] - u[2] * v[1],
            u[2] * v[0] - u[0] * v[2],
            u[0] * v[1] - u[1] * v[0],
        ];
        let l = (c[0] * c[0] + c[1] * c[1] + c[2] * c[2]).sqrt();
        [c[0] / l, c[1] / l, c[2] / l]
    };
    let unit = |u: [f64; 3]| [u[0] / r, u[1] / r, u[2] / r];
    t += &dir(20, [0.0, -1.0, 0.0]);
    t += "#21=AXIS2_PLACEMENT_3D('',#1,#20,#3);\n#22=CIRCLE('',#21,0.5);\n#23=EDGE_CURVE('',#13,#15,#22,.T.);\n";
    t += &dir(30, n(p, b));
    t += &dir(31, unit(p));
    t += "#32=AXIS2_PLACEMENT_3D('',#1,#30,#31);\n#33=CIRCLE('',#32,0.5);\n#34=EDGE_CURVE('',#15,#14,#33,.T.);\n";
    t += &dir(40, [0.0, 0.0, -1.0]);
    t += &dir(41, [0.0, 1.0, 0.0]);
    t += "#42=AXIS2_PLACEMENT_3D('',#1,#40,#41);\n#43=CIRCLE('',#42,0.5);\n#44=EDGE_CURVE('',#14,#13,#43,.T.);\n";
    // Counter-clockwise seen from outside: A, B, P, so every edge the other way round.
    t += "#50=ORIENTED_EDGE('',*,*,#44,.F.);\n#51=ORIENTED_EDGE('',*,*,#34,.F.);\n#52=ORIENTED_EDGE('',*,*,#23,.F.);\n";
    t += "#53=EDGE_LOOP('',(#50,#51,#52));\n#54=FACE_OUTER_BOUND('',#53,.T.);\n#55=ADVANCED_FACE('',(#54),#5,.T.);\n";
    t += "#60=OPEN_SHELL('',(#55));\n#61=SHELL_BASED_SURFACE_MODEL('Ball corner',(#60));\n#62=MANIFOLD_SURFACE_SHAPE_REPRESENTATION('',(#61),#70);\n";
    t += &context(70, MM);
    t += TAIL;
    let imp = read_text(&t);
    let body = the_body(&imp, SolidOrSheet::Sheet, "spherical triangle");
    // The spherical excess of the unit vectors' triangle, tan(E/2) = |a.(b x c)| / (1 + a.b + b.c + c.a).
    let (ua, ub, up) = (unit(a), unit(b), unit(p));
    let dot = |u: [f64; 3], v: [f64; 3]| u[0] * v[0] + u[1] * v[1] + u[2] * v[2];
    let triple = dot(ua, n(ub, up)) * (1.0 - dot(ub, up).det_powi(2)).sqrt();
    let excess = 2.0
        * triple
            .abs()
            .det_atan2(1.0 + dot(ua, ub) + dot(ub, up) + dot(up, ua));
    assert!(
        rel(surface_area(&body.body), excess * r * r) < 1e-3,
        "{} vs {}",
        surface_area(&body.body),
        excess * r * r
    );
    full_clean("spherical triangle", &body.body);
}

/// SolidCraft `half_tube_a_hair_off_its_torus_imports_as_a_solid`: a half tube (half a torus's
/// tube, half way round, closed by a flat annulus and two flat ends) whose torus the file places
/// 5 nm off the rest, well within the file's accuracy, written by scx and read back, is a closed
/// solid of the half tube's volume.
#[test]
fn half_tube_a_hair_off_its_torus_imports_as_a_solid() {
    let (major, minor) = (10.75, 1.25);
    let doc = Document::default();
    let outer = vec![
        Segment::arc(
            Point2::new(major, 0.0),
            Point2::new(major + minor, 0.0),
            Point2::new(major - minor, 0.0),
            Sense::Forward,
        ),
        Segment::line(
            Point2::new(major - minor, 0.0),
            Point2::new(major + minor, 0.0),
        ),
    ];
    let region = Region::new(outer, Vec::new(), doc.resolution()).unwrap();
    // The profile in the x-z plane (the frame's y axis is the world z, the revolve's axis).
    let frame = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let tube = run(|cx| revolve(&region, &frame, Turn::Partial { from: 0.0, to: PI }, cx))
        .unwrap()
        .body;
    let want = 0.5 * PI * minor * minor * (2.0 * PI * major) * 0.5;
    assert!(rel(vol(&tube), want) < 1e-9, "{} vs {want}", vol(&tube));
    let text = run(|cx| {
        write_bodies(
            "test",
            &[Body::new("tube", &tube)],
            &WriteOptions::default(),
            cx,
        )
    })
    .unwrap()
    .into_parts()
    .0
    .text;
    // The torus's placement moved to a point of its own, 5 nm along the axis, off the face's side.
    let torus = text
        .lines()
        .find_map(|l| l.split_once("=TOROIDAL_SURFACE('',#"))
        .unwrap()
        .1
        .split(',')
        .next()
        .unwrap()
        .to_string();
    let place = text
        .lines()
        .find(|l| l.starts_with(&format!("#{torus}=AXIS2_PLACEMENT_3D('',#")))
        .unwrap();
    let (_, axes) = place
        .split_once("('',#")
        .unwrap()
        .1
        .split_once(',')
        .unwrap();
    let mut low = text.replace(
        place,
        &format!("#{torus}=AXIS2_PLACEMENT_3D('',#900000,{axes}"),
    );
    let data_end = low.rfind("ENDSEC;").unwrap();
    low.insert_str(data_end, "#900000=CARTESIAN_POINT('',(0.0,0.0,-5.E-6));\n");
    let imp = read_text(&low);
    let b = the_body(&imp, SolidOrSheet::Solid, "half tube");
    assert!(
        rel(vol(&b.body), vol(&tube)) < 1e-3,
        "{} vs {}",
        vol(&b.body),
        vol(&tube)
    );
    sound_solid("half tube", &b.body);
}

/// SolidCraft `countersink_exports_one_cone` (issue #612): a countersink cut into a plate (a 90
/// degree countersink, radius 4 at the top face, down to the 2 mm drill through) writes the cone
/// as one CONICAL_SURFACE face and the drill as one CYLINDRICAL_SURFACE, no B-spline sheet, and
/// reads back as eight faces (six box faces, the countersink and the drill) of the volume
/// 20 * 20 * 4 less the cone's frustum from r 2 to r 4 over 2 mm and the drill's 2 mm below it.
#[test]
fn countersink_exports_one_cone() {
    let frame = |x: f64, y: f64, z: f64| {
        Frame::new(
            Point3::new(x, y, z),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap()
    };
    let plate =
        run(|cx| scx_make::block(&frame(-10.0, -10.0, 0.0), [mm(20.0), mm(20.0), mm(4.0)], cx))
            .unwrap()
            .body;
    // Radius 1.8 at z = 1.8, growing as it rises to 5 at z = 5, 1 mm above the plate's top.
    let sink = run(|cx| cone(&frame(0.0, 0.0, 1.8), [mm(1.8), mm(5.0)], mm(3.2), cx))
        .unwrap()
        .body;
    let drill = run(|cx| cylinder(&frame(0.0, 0.0, -1.0), mm(2.0), mm(6.0), cx))
        .unwrap()
        .body;
    let cut = |a: &Brep, b: &Brep| {
        run(|cx| scx_boolean::boolean(a, b, scx_boolean::BooleanOp::Subtract, cx))
            .unwrap()
            .body
    };
    let part = cut(&cut(&plate, &sink), &drill);
    let want = 1600.0 - PI * 2.0 / 3.0 * (4.0 + 8.0 + 16.0) - PI * 4.0 * 2.0;
    assert!(rel(vol(&part), want) < 1e-9, "{} vs {want}", vol(&part));
    let text = run(|cx| write_bodies("t", &[Body::new("t", &part)], &WriteOptions::default(), cx))
        .unwrap()
        .into_parts()
        .0
        .text;
    assert!(!text.contains("B_SPLINE_SURFACE"), "{text}");
    assert_eq!(text.matches("CONICAL_SURFACE(").count(), 1, "{text}");
    assert_eq!(text.matches("CYLINDRICAL_SURFACE(").count(), 1, "{text}");
    let imp = read_text(&text);
    let b = the_body(&imp, SolidOrSheet::Solid, "countersunk plate");
    assert_eq!(b.body.faces().count(), 8);
    assert!(rel(vol(&b.body), want) < 1e-9);
    sound_solid("countersunk plate", &b.body);
}

/// A block 10 x 20 x 30 mm standing on z = 0 whose upright edges at (10, 0) and (10, 20) are
/// rounded `r`, each round written as a face of 85 degrees and one of 5 beside it, in a file that
/// states an uncertainty of 0.01 mm.
fn block_with_a_strip_on_two_rounds(r: f64) -> String {
    let mut w = Synthetic::default();
    // the outline, anticlockwise: each piece's start, and its circle's centre where an arc
    let on = |c: [f64; 2], deg: f64| {
        let a = deg.to_radians();
        [c[0] + r * a.det_cos(), c[1] + r * a.det_sin()]
    };
    let (low, high) = ([10.0 - r, r], [10.0 - r, 20.0 - r]);
    let outline = [
        ([0.0, 0.0], None),
        ([10.0 - r, 0.0], Some(low)),
        (on(low, -5.0), Some(low)),
        ([10.0, r], None),
        ([10.0, 20.0 - r], Some(high)),
        (on(high, 85.0), Some(high)),
        ([10.0 - r, 20.0], None),
        ([0.0, 20.0], None),
    ];
    let n = outline.len();
    let up = |p: [f64; 2], z: f64| [p[0], p[1], z];
    let rings = [0.0, 30.0].map(|z| {
        let ends: Vec<(u64, [f64; 3])> = outline
            .iter()
            .map(|(p, _)| (w.vertex(up(*p, z)), up(*p, z)))
            .collect();
        let edges: Vec<u64> = (0..n)
            .map(|i| {
                let (a, b) = (ends[i], ends[(i + 1) % n]);
                let Some(c) = outline[i].1 else {
                    return w.line_edge(a, b);
                };
                let (o, d, x) = (
                    w.point(up(c, z)),
                    w.direction([0.0, 0.0, 1.0]),
                    w.direction([1.0, 0.0, 0.0]),
                );
                let f = w.add(format_args!("AXIS2_PLACEMENT_3D('',#{o},#{d},#{x})"));
                let k = w.add(format_args!("CIRCLE('',#{f},{r:?})"));
                w.add(format_args!("EDGE_CURVE('',#{},#{},#{k},.T.)", a.0, b.0))
            })
            .collect();
        (ends, edges)
    });
    let [(low_ends, low_edges), (high_ends, high_edges)] = rings;
    let sides: Vec<u64> = (0..n)
        .map(|i| w.line_edge(low_ends[i], high_ends[i]))
        .collect();
    let mut faces = Vec::new();
    for i in 0..n {
        let j = (i + 1) % n;
        let (p, q) = (outline[i].0, outline[j].0);
        let surface = match outline[i].1 {
            None => w.plane(up(p, 0.0), [q[1] - p[1], p[0] - q[0], 0.0], [0.0, 0.0, 1.0]),
            Some(c) => {
                let (o, d, x) = (
                    w.point(up(c, 0.0)),
                    w.direction([0.0, 0.0, 1.0]),
                    w.direction([1.0, 0.0, 0.0]),
                );
                let f = w.add(format_args!("AXIS2_PLACEMENT_3D('',#{o},#{d},#{x})"));
                w.add(format_args!("CYLINDRICAL_SURFACE('',#{f},{r:?})"))
            }
        };
        let uses = [
            (low_edges[i], true),
            (sides[j], true),
            (high_edges[i], false),
            (sides[i], false),
        ];
        faces.push(w.face(&uses, surface));
    }
    let lid = w.plane([0.0, 0.0, 30.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let uses: Vec<(u64, bool)> = high_edges.iter().map(|&e| (e, true)).collect();
    faces.push(w.face(&uses, lid));
    let floor = w.plane([0.0; 3], [0.0, 0.0, -1.0], [1.0, 0.0, 0.0]);
    let uses: Vec<(u64, bool)> = low_edges.iter().rev().map(|&e| (e, false)).collect();
    faces.push(w.face(&uses, floor));
    let list: Vec<String> = faces.iter().map(|f| format!("#{f}")).collect();
    let shell = w.add(format_args!("CLOSED_SHELL('',({}))", list.join(",")));
    let solid = w.add(format_args!("MANIFOLD_SOLID_BREP('block',#{shell})"));
    w.file(&[solid])
        .replace("LENGTH_MEASURE(1.E-05)", "LENGTH_MEASURE(0.01)")
}

/// SolidCraft's `an_import_0_69_0_left_open_for_a_strip_on_each_of_two_rounds_becomes_a_solid`
/// (`imported_strips_on_two_rounds_saved.rs`, #37990, #28748): two rounds of radius 0.01, each
/// with a strip 0.87 um wide beside it, in a file good to 0.01. Read as SolidCraft reads (gaps
/// closed, healed) and as it stands, all ten faces come in and close, 30 times the profile:
/// `200 - 2 (r^2 - pi r^2 / 4)`.
#[test]
fn a_strip_on_each_of_two_rounds_keeps_the_solid() {
    let r = 0.01;
    let text = block_with_a_strip_on_two_rounds(r);
    let want = 30.0 * (200.0 - 2.0 * (r * r - PI * r * r / 4.0));
    let plain = ReadOptions::default().assuming_units(Units::default());
    for (what, opts) in [
        ("as it stands", plain),
        ("closing gaps", plain.closing_gaps().healing()),
    ] {
        let imp = import_with(&text, &opts);
        let b = the_body(&imp, SolidOrSheet::Solid, what);
        assert_eq!(b.body.faces().count(), 10, "{what}");
        let v = vol(&b.body);
        assert!(rel(v, want) < 1e-9, "{what}: {v} for {want}");
        sound_solid(what, &b.body);
    }
}
