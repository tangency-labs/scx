// Written for solidcorex. Apache-2.0.
//! SolidCraft's tests of chamfers between curved faces measured on the faces (row
//! `PF3018`, batch B3; SolidCraft `crates/kernel-solidcore/src/blend.rs` at 3ca17ff6e4),
//! restated on scx's blend. A distance along a curved face runs from the edge to its foot along
//! the face's section (Brett's ruling D59, row `PF5783`): along a sphere the arc, a turn of
//! `d / R` about its centre. SolidCraft's tests (and the pin, row `PF2094`) measure the
//! straight line, the chord, a turn of `2 asin(d / 2R)`: their expected volumes differ from
//! these by the arc's few millionths (docs/12 `chamfer-section-chord-setback`). Each truth is
//! the volume taken off, `pi` times `∮ r² dx` round the section in
//! the meridian half-plane (Green's theorem, Pappus), the arcs by Simpson's rule in 200 000
//! steps as SolidCraft's test computes them.
//!
//! SolidCraft's `flip` picked which face takes the first distance by its own rule; here each
//! test names the face, and the two faces give the two closed forms SolidCraft's test
//! accepted in either order.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::{FRAC_PI_2, PI};

use crate::sc::b3::{
    angle_ask, blend, chamfer, chamfer_ask, edge_at, face_of, frame, full_clean, p2, p3, shells,
    sides_ask, vol, with_cx,
};
use scx_blend::BlendOptions;
use scx_brep::op::{ChamferSize, Mm, NotHonoured, Rad, WarningKind};
use scx_brep::{Brep, EdgeId, Entity, FaceId};
use scx_make::{Turn, revolve};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;

/// A profile segment in the meridian half-plane `(x, r)`: a line, or the arc about a centre
/// of a radius from one angle turning by a sweep under a half turn (SolidCraft's `Seg2`).
enum Seg {
    Line([f64; 2], [f64; 2]),
    Arc([f64; 2], f64, f64, f64),
}

/// The profile turned whole about `axis` through the origin. `axis` is world x or z; the
/// profile's `(x, r)` is along the axis and out from it in the plane `y = 0`, `r` along z
/// about x and along x about z.
fn turned(profile: &[Seg], about_x: bool) -> Brep {
    // the frame's y axis is the revolve's axis; its x axis is the profile's r
    let f: Frame = if about_x {
        frame(
            Point3::ORIGIN,
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
        )
    } else {
        frame(
            Point3::ORIGIN,
            Vec3::new(0.0, -1.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
    };
    // (along, out) -> the frame's (x, y) = (out, along)
    let at = |q: [f64; 2]| p2(q[1], q[0]);
    let segs: Vec<Segment> = profile
        .iter()
        .map(|s| match *s {
            Seg::Line(a, b) => Segment::line(at(a), at(b)),
            Seg::Arc(c, r, a0, sweep) => {
                let on = |a: f64| {
                    let (s, co) = fmath::sin_cos(a);
                    [c[0] + r * co, c[1] + r * s]
                };
                let (s, e) = (at(on(a0)), at(on(a0 + sweep)));
                let cc = at(c);
                // a minor arc: its sense from the turn from start to end about the centre
                let cross = (s.x - cc.x) * (e.y - cc.y) - (s.y - cc.y) * (e.x - cc.x);
                let sense = if cross > 0.0 {
                    Sense::Forward
                } else {
                    Sense::Reversed
                };
                Segment::arc(cc, s, e, sense)
            }
        })
        .collect();
    let doc = scx_brep::Document::default();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    with_cx(|cx| revolve(&region, &f, Turn::Full, cx))
        .unwrap()
        .body
}

const END: f64 = 2.0 + 2.236_067_977_499_79;

/// SolidCraft's `sphere_ended_pin`: radius 2 for x from -6 to `2 + sqrt 5`, then a spherical
/// end of radius 3 about (2, 0, 0) to x = 5; the cylinder and the sphere meet in a circle at
/// x = `2 + sqrt 5`, 131.81 degrees inside the material.
fn sphere_ended_pin() -> Brep {
    let start = fmath::atan2(2.0, 5_f64.sqrt());
    turned(
        &[
            Seg::Line([5.0, 0.0], [-6.0, 0.0]),
            Seg::Line([-6.0, 0.0], [-6.0, 2.0]),
            Seg::Line([-6.0, 2.0], [END, 2.0]),
            Seg::Arc([2.0, 0.0], 3.0, start, -start),
        ],
        true,
    )
}

/// The pin's rim, picked off the profile's plane, and its cylinder and sphere faces.
fn pin_rim(pin: &Brep) -> (EdgeId, FaceId, FaceId) {
    let (s, c) = fmath::sin_cos(1.0);
    let e = edge_at(pin, p3(END, 2.0 * s, 2.0 * c));
    let cyl = face_of(pin, e, |s| matches!(s, Surface::Cylinder(_)));
    let sph = face_of(pin, e, |s| matches!(s, Surface::Sphere(_)));
    (e, cyl, sph)
}

/// SolidCraft's `pin_removed`: what a chamfer takes off the pin, `pi |∮ r² dx|` round the
/// section between the cylinder, the sphere and the chamfer's line, the feet `(x, r)` on
/// the cylinder (r = 2) and on the sphere, the arc in 200 000 steps.
fn pin_removed(on_cylinder: [f64; 2], on_sphere: [f64; 2]) -> f64 {
    let straight =
        |a: [f64; 2], b: [f64; 2]| (a[1] * a[1] + a[1] * b[1] + b[1] * b[1]) / 3.0 * (b[0] - a[0]);
    let angle_of = |p: [f64; 2]| fmath::atan2(p[1], p[0] - 2.0);
    let (from, to) = (angle_of(on_sphere), angle_of([END, 2.0]));
    let n = 200_000;
    let mut arc = 0.0;
    for i in 0..n {
        let (a0, a1) = (
            from + (to - from) * f64::from(i) / f64::from(n),
            from + (to - from) * f64::from(i + 1) / f64::from(n),
        );
        let am = 0.5 * (a0 + a1);
        let r2 = |a: f64| 9.0 * fmath::sin(a) * fmath::sin(a);
        let dx = |a: f64| 2.0 + 3.0 * fmath::cos(a);
        arc += (r2(a0) + 4.0 * r2(am) + r2(a1)) / 6.0 * (dx(a1) - dx(a0));
    }
    let loop_integral = straight(on_cylinder, on_sphere) + arc + straight([END, 2.0], on_cylinder);
    (PI * loop_integral).abs()
}

/// The sphere's foot `d` along it from the rim (ruling D59): `d / 3` rad round.
fn sphere_foot(d: f64) -> [f64; 2] {
    let a = fmath::atan2(2.0, 5_f64.sqrt()) - d / 3.0;
    [2.0 + 3.0 * fmath::cos(a), 3.0 * fmath::sin(a)]
}

/// SolidCraft's `sphere_foot_of_slope`: where the line from `(x0, 2)` falling with slope
/// `-tan(angle)` first meets the sphere.
fn sphere_foot_of_slope(x0: f64, angle: f64) -> [f64; 2] {
    let t = fmath::tan(angle);
    let a = 1.0 + t * t;
    let b = -4.0 - 2.0 * t * (2.0 + t * x0);
    let c = 4.0 + (2.0 + t * x0) * (2.0 + t * x0) - 9.0;
    let x = (-b + (b * b - 4.0 * a * c).sqrt()) / (2.0 * a);
    [x, 2.0 - t * (x - x0)]
}

fn taken(pin: &Brep, out: &Brep) -> f64 {
    vol(pin) - vol(out)
}

/// SolidCraft `blend.rs::an_equal_chamfer_of_a_cylinder_meeting_a_sphere_is_measured_along_both_faces`:
/// 0.3 along the cylinder and 0.3 of arc on the sphere take 0.4314074 off the pin (SolidCraft's
/// chord 0.3 took 0.4315941, planar offsets 0.5731503); 0.1 takes its own closed form.
#[test]
fn an_equal_chamfer_of_a_cylinder_meeting_a_sphere_is_measured_along_both_faces() {
    let pin = sphere_ended_pin();
    let (rim, _, _) = pin_rim(&pin);
    for d in [0.3, 0.1] {
        let want = pin_removed([END - d, 2.0], sphere_foot(d));
        let out = blend(&pin, &[chamfer_ask(vec![rim], d)]).unwrap();
        let got = taken(&pin, &out);
        assert!((got - want).abs() < 1e-6, "{d}: took {got} of {want}");
        full_clean(&out, &format!("{d}"));
    }
    let want = pin_removed([END - 0.3, 2.0], sphere_foot(0.3));
    assert!((want - 0.4314074).abs() < 1e-6, "{want}");
}

/// SolidCraft `blend.rs::a_distance_and_angle_chamfer_of_a_cylinder_meeting_a_sphere_is_measured_on_the_faces`:
/// 0.3 along the cylinder, the line at 30 degrees to it (meeting the sphere at x 4.4824),
/// takes 0.5839245; the distance on the sphere (0.3 of arc, ruling D59) with the angle to the
/// sphere's tangent there takes its own section's.
#[test]
fn a_distance_and_angle_chamfer_of_a_cylinder_meeting_a_sphere_is_measured_on_the_faces() {
    let pin = sphere_ended_pin();
    let (rim, cyl, sph) = pin_rim(&pin);
    let angle = 30_f64.to_radians();
    let on_cylinder = pin_removed([END - 0.3, 2.0], sphere_foot_of_slope(END - 0.3, angle));
    assert!((on_cylinder - 0.5839245).abs() < 1e-6, "{on_cylinder}");
    let foot = sphere_foot(0.3);
    let a = fmath::atan2(2.0, 5_f64.sqrt()) - 0.1;
    // the line leaves the sphere's tangent at the foot back towards the edge, turned in by
    // the angle, up to the cylinder's r = 2
    let run = (2.0 - foot[1]) / fmath::cos(a + angle);
    let x = foot[0] - run * fmath::sin(a + angle);
    let on_sphere = pin_removed([x, 2.0], foot);
    for (along, want, what) in [
        (cyl, on_cylinder, "on the cylinder"),
        (sph, on_sphere, "on the sphere"),
    ] {
        let out = blend(&pin, &[angle_ask(vec![rim], 0.3, angle, along)]).unwrap();
        let got = taken(&pin, &out);
        assert!((got - want).abs() < 1e-6, "{what}: took {got} of {want}");
        full_clean(&out, what);
    }
}

/// SolidCraft `blend.rs::a_shallow_angle_on_the_sphere_that_folds_on_its_curve_keeps_the_straight_section`:
/// a distance on the sphere at a shallow angle to it (1 at 5 degrees)
/// builds one valid solid that takes material off (row `PF3040`). On the faces' curves these
/// sizes have no chamfer (the line misses the cylinder; 0.3 at 5 and 1 at 15 meet it, and are held:
/// `a_shallow_angle_whose_line_meets_the_cylinder_is_the_one_asked`), and no face bends away into the line's path, so the sizes are read on
/// the straight section, as the pin reads them (docs/12 `chamfer-section-straight-fallback`):
/// at the wedge `w = acos(-2/3)` the cylinder's setback is `d sin a / sin(w + a)`, the offsets
/// `r_s = (d_c - d cos w) / sin w` off the sphere and `r_c = (d - d_c cos w) / sin w` off the
/// cylinder; the point that stands off both, `(x, 2 - r_c)` at `3 - r_s` from the sphere's
/// centre, has its feet `(x, 2)` on the cylinder and on the sphere's radius through it. What
/// that chamfer takes off is the section's closed form (`pin_removed`).
///
/// The result names the rim, chamfered at other sizes than asked (row `PF4823`): its
/// `ChamferOnStraightSection` warning gives the asked sizes and the built ones measured the
/// same way, the arc from the edge to the sphere's foot (ruling D59) and the chamfer's angle
/// to the sphere's tangent there (towards the edge).
#[test]
fn a_shallow_angle_on_the_sphere_that_folds_on_its_curve_keeps_the_straight_section() {
    let pin = sphere_ended_pin();
    let (rim, _, sph) = pin_rim(&pin);
    let before = vol(&pin);
    let wedge = fmath::acos(-2.0 / 3.0);
    let (s, c) = fmath::sin_cos(wedge);
    let (d, angle) = (1.0, 5.0_f64);
    let what = format!("{d} at {angle} degrees");
    let a = angle.to_radians();
    let on_cylinder = d * fmath::sin(a) / fmath::sin(wedge + a);
    let (r_s, r_c) = ((on_cylinder - d * c) / s, (d - on_cylinder * c) / s);
    let height = 2.0 - r_c;
    let x = 2.0 + ((3.0 - r_s) * (3.0 - r_s) - height * height).sqrt();
    let out_to = 3.0 / (3.0 - r_s);
    let on_sphere = [2.0 + (x - 2.0) * out_to, height * out_to];
    let want = pin_removed([x, 2.0], on_sphere);
    let made = with_cx(|cx| {
        scx_blend::blend_with(
            &pin,
            &[angle_ask(vec![rim], d, a, sph)],
            &BlendOptions::default(),
            cx,
        )
    })
    .unwrap_or_else(|e| panic!("{what}: {e}"));
    let out = &made.done.body;
    assert!(shells(out) == 1 && vol(out) < before, "{what}");
    let got = before - vol(out);
    assert!((got - want).abs() < 1e-6, "{what}: took {got} of {want}");
    full_clean(out, &what);
    // the sizes built: the arc round the sphere (radius 3) from the rim (END, 2) to the
    // sphere's foot, and the line to the cylinder's foot (x, 2) against the sphere's
    // tangent towards the rim
    let phi = fmath::atan2(on_sphere[1], on_sphere[0] - 2.0);
    let built_d = 3.0 * (fmath::atan2(2.0, 5_f64.sqrt()) - phi);
    let (sp, cp) = fmath::sin_cos(phi);
    let line = [x - on_sphere[0], 2.0 - on_sphere[1]];
    let built_a = fmath::atan2(-(line[0] * cp + line[1] * sp), -line[0] * sp + line[1] * cp);
    let notes: Vec<_> = made
        .done
        .report
        .warnings
        .iter()
        .filter_map(|w| match w.kind {
            WarningKind::PickNotHonoured {
                why:
                    NotHonoured::ChamferOnStraightSection {
                        along,
                        asked,
                        built,
                    },
            } => Some((w.entity, along, asked, built)),
            _ => None,
        })
        .collect();
    let [(entity, along, asked, built)] = notes[..] else {
        panic!("{what}: one note on the rim: {notes:?}");
    };
    assert_eq!((entity, along), (Entity::Edge(rim), sph), "{what}");
    assert_eq!(
        asked,
        ChamferSize::DistanceAngle {
            distance: Mm::new(d),
            angle: Rad::new(a),
        },
        "{what}"
    );
    let ChamferSize::DistanceAngle { distance, angle } = built else {
        panic!("{what}: {built:?}");
    };
    assert!(
        (distance.mm() - built_d).abs() < 1e-9 && (angle.rad() - built_a).abs() < 1e-9,
        "{what}: built {} at {} degrees, wants {built_d} at {} degrees",
        distance.mm(),
        angle.rad().to_degrees(),
        built_a.to_degrees()
    );
}

/// 0.3 on the sphere at 5 degrees to it, and 1 at 15 (row `PF9077`): the line from the sphere's foot meets the
/// cylinder, so the chamfer asked is there, though no pair of offsets states it (they fold at this
/// wedge). It is built as asked, with no warning; it was built at other sizes under one, taking
/// 0.0994 for this 0.0298, and 6.6658 for this 0.8190.
#[test]
fn a_shallow_angle_whose_line_meets_the_cylinder_is_the_one_asked() {
    let pin = sphere_ended_pin();
    let (rim, _, sph) = pin_rim(&pin);
    for (d, angle) in [(0.3, 5.0_f64), (1.0, 15.0)] {
        let foot = sphere_foot(d);
        // the sphere's tangent at the foot towards the rim, turned `angle` into the solid
        let phi = fmath::atan2(foot[1], foot[0] - 2.0);
        let (s, c) = fmath::sin_cos(phi + FRAC_PI_2 + angle.to_radians());
        let on_cylinder = [foot[0] + (2.0 - foot[1]) * c / s, 2.0];
        let want = pin_removed(on_cylinder, foot);
        let out = with_cx(|cx| {
            scx_blend::blend_with(
                &pin,
                &[angle_ask(vec![rim], d, angle.to_radians(), sph)],
                &BlendOptions::default(),
                cx,
            )
        })
        .unwrap();
        let got = taken(&pin, &out.done.body);
        // a net fitted to the true cone frustum within a tenth of the zone, over its area
        let run = fmath::hypot(on_cylinder[0] - foot[0], 2.0 - foot[1]);
        let within = 1e-6 * PI * (2.0 + foot[1]) * run;
        assert!(
            (got - want).abs() < within,
            "{d} at {angle}: took {got} of {want}"
        );
        let other =
            |w: &scx_brep::op::Warning| matches!(w.kind, WarningKind::PickNotHonoured { .. });
        assert!(!out.done.report.warnings.iter().any(other));
        full_clean(&out.done.body, "a shallow angle");
    }
}

/// SolidCraft `blend.rs::a_two_distance_chamfer_of_a_cylinder_meeting_a_sphere_is_measured_on_the_faces`:
/// 0.3 on the cylinder and 0.2 on the sphere, each from the edge to its foot along its face
/// (ruling D59), and the other way round.
#[test]
fn a_two_distance_chamfer_of_a_cylinder_meeting_a_sphere_is_measured_on_the_faces() {
    let pin = sphere_ended_pin();
    let (rim, cyl, sph) = pin_rim(&pin);
    let on_cylinder = pin_removed([END - 0.3, 2.0], sphere_foot(0.2));
    let on_sphere = pin_removed([END - 0.2, 2.0], sphere_foot(0.3));
    for (along, want, what) in [
        (cyl, on_cylinder, "0.3 on the cylinder"),
        (sph, on_sphere, "0.3 on the sphere"),
    ] {
        let out = blend(&pin, &[sides_ask(vec![rim], 0.3, 0.2, along)]).unwrap();
        let got = taken(&pin, &out);
        assert!((got - want).abs() < 1e-6, "{what}: took {got} of {want}");
        full_clean(&out, what);
    }
}

/// SolidCraft `blend.rs::an_equal_chamfer_of_a_plane_meeting_a_sphere_is_measured_along_both_faces`:
/// a sphere of radius 3 cut flat at z = 2, the flat's rim chamfered 0.3 along the plane and
/// 0.3 of arc on the sphere (ruling D59); the section is the plane's foot, the sphere's foot and the
/// arc between it and the rim, `pi ∫ r² dz` round it. And 0.1.
#[test]
fn an_equal_chamfer_of_a_plane_meeting_a_sphere_is_measured_along_both_faces() {
    let rim = 5_f64.sqrt();
    let top = fmath::atan2(2.0, rim);
    // (r, z) about z: the profile's along is z, its out is r
    let body = turned(
        &[
            Seg::Line([2.0, 0.0], [2.0, rim]),
            Seg::Arc([0.0, 0.0], 3.0, FRAC_PI_2 - top, top + FRAC_PI_2),
            Seg::Line([-3.0, 0.0], [2.0, 0.0]),
        ],
        false,
    );
    for d in [0.3, 0.1] {
        let turn = d / 3.0;
        let a = top - turn;
        let foot = [3.0 * fmath::cos(a), 3.0 * fmath::sin(a)];
        let chord = (rim - d, 2.0);
        let straight =
            (chord.0 * chord.0 + chord.0 * foot[0] + foot[0] * foot[0]) / 3.0 * (foot[1] - 2.0);
        let n = 200_000;
        let mut arc = 0.0;
        for i in 0..n {
            let (a0, a1) = (
                a + turn * f64::from(i) / f64::from(n),
                a + turn * f64::from(i + 1) / f64::from(n),
            );
            let am = 0.5 * (a0 + a1);
            let r2 = |q: f64| 9.0 * fmath::cos(q) * fmath::cos(q);
            let z = |q: f64| 3.0 * fmath::sin(q);
            arc += (r2(a0) + 4.0 * r2(am) + r2(a1)) / 6.0 * (z(a1) - z(a0));
        }
        let want = (PI * (straight + arc)).abs();
        let (s, c) = fmath::sin_cos(1.0);
        let out = chamfer(&body, &[p3(rim * c, rim * s, 2.0)], d).unwrap();
        let got = vol(&body) - vol(&out);
        assert!((got - want).abs() < 1e-6, "{d}: took {got} of {want}");
        full_clean(&out, &format!("{d}"));
    }
}

/// SolidCraft `blend.rs::an_equal_chamfer_of_a_sphere_meeting_a_sphere_is_measured_along_both_faces`:
/// the lens where two balls overlap (radius 3 about the origin, 2.5 about (4, 0, 0), turned
/// about x), its rim chamfered `d` of arc on both spheres (ruling D59); `pi ∫ r² dx` round the
/// section (the rim, each sphere's arc to its foot, the chord between the feet).
#[test]
fn an_equal_chamfer_of_a_sphere_meeting_a_sphere_is_measured_along_both_faces() {
    let (r1, r2, gap) = (3.0_f64, 2.5_f64, 4.0_f64);
    let rim_x = (r1 * r1 - r2 * r2 + gap * gap) / (2.0 * gap);
    let rim_r = (r1 * r1 - rim_x * rim_x).sqrt();
    let phi1 = fmath::atan2(rim_r, rim_x);
    let phi2 = fmath::atan2(rim_r, rim_x - gap);
    let lens = turned(
        &[
            Seg::Arc([gap, 0.0], r2, PI, phi2 - PI),
            Seg::Arc([0.0, 0.0], r1, phi1, -phi1),
            Seg::Line([r1, 0.0], [gap - r2, 0.0]),
        ],
        true,
    );
    let arc = |r: f64, a0: f64, a1: f64| {
        let n = 100_000;
        let mut sum = 0.0;
        for i in 0..n {
            let (p, q) = (
                a0 + (a1 - a0) * f64::from(i) / f64::from(n),
                a0 + (a1 - a0) * f64::from(i + 1) / f64::from(n),
            );
            let m = 0.5 * (p + q);
            let f = |a: f64| r * r * fmath::sin(a) * fmath::sin(a);
            sum += (f(p) + 4.0 * f(m) + f(q)) / 6.0 * r * (fmath::cos(q) - fmath::cos(p));
        }
        sum
    };
    let (s, c) = fmath::sin_cos(1.0);
    let rim = edge_at(&lens, p3(rim_x, rim_r * s, rim_r * c));
    for d in [0.3, 0.1] {
        let (a1, a2) = (phi1 - d / r1, phi2 + d / r2);
        let f1 = [r1 * fmath::cos(a1), r1 * fmath::sin(a1)];
        let f2 = [gap + r2 * fmath::cos(a2), r2 * fmath::sin(a2)];
        let chord = (f1[1] * f1[1] + f1[1] * f2[1] + f2[1] * f2[1]) / 3.0 * (f2[0] - f1[0]);
        let want = (PI * (arc(r1, phi1, a1) + chord + arc(r2, a2, phi2))).abs();
        let out = blend(&lens, &[chamfer_ask(vec![rim], d)]).unwrap();
        let got = vol(&lens) - vol(&out);
        assert!((got - want).abs() < 1e-6, "{d}: took {got} of {want}");
        full_clean(&out, &format!("{d}"));
    }
}
