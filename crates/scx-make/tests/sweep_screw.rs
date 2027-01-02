// Written for solidcorex. Apache-2.0.
//! `CO24` (research 74) and BB2: a screw motion in `sweep_solid`. A screw whose whole advance
//! is within the resolution is the turn; a body bounded by planes, spheres, cylinders, cones
//! and tori is united with its front pieces' screw prisms (the pin's prism route) where each
//! is one to one and its walls are read by the union; any other is refused by name.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::TAU;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::PlainCx;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape, UseGeom};
use scx_curve::{Curve, Curve2, Line, Line2};
use scx_make::{
    Motion, Route, SweepSolidError, SweepSolidRefusal, SweepSolidUnsupported, Swept, block, cone,
    cylinder, sphere, sweep_solid, torus,
};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::{Point3, Vec3};
use scx_ssi::analytic::{Intersection, intersect};
use scx_surface::{Cylinder, Definition, Generator, Plane, Surface};

fn doc() -> Document {
    Document::default()
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn boxed(x: [f64; 2], y: [f64; 2], z: [f64; 2]) -> Brep {
    let at = Frame::new(Point3::new(x[0], y[0], z[0]), Vec3::Z, Vec3::X).unwrap();
    block(
        &at,
        [mm(x[1] - x[0]), mm(y[1] - y[0]), mm(z[1] - z[0])],
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body
}

fn sweep(body: &Brep, motion: Motion) -> Result<Swept, SweepSolidError> {
    let doc = doc();
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    sweep_solid(body, &motion, &mut cx)
}

fn screw(angle: f64, pitch: f64) -> Motion {
    Motion::Screw {
        origin: Point3::new(0.0, 0.0, 0.0),
        axis: Vec3::Z,
        angle,
        pitch,
    }
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

#[test]
fn a_screw_with_no_advance_is_the_turn() {
    // The box 2 <= x <= 3, 0 <= y <= 1, 0 <= z <= 1 turned a quarter about z sweeps the
    // annular sector between radius 2 and sqrt(10) over the quarter, plus the box's corner
    // regions at both ends; the screw of pitch 0, and of a pitch whose advance over the quarter
    // is within the resolution, is that turn exactly.
    let body = boxed([2.0, 3.0], [0.0, 1.0], [0.0, 1.0]);
    let quarter = core::f64::consts::FRAC_PI_2;
    let turned = sweep(
        &body,
        Motion::Turn {
            origin: Point3::new(0.0, 0.0, 0.0),
            axis: Vec3::Z,
            angle: quarter,
        },
    )
    .unwrap();
    let v = volume(&turned.body);
    for pitch in [0.0, 1e-9, -1e-9] {
        let s = sweep(&body, screw(quarter, pitch)).unwrap();
        assert_eq!(s.route, turned.route);
        assert!((volume(&s.body) - v).abs() <= 1e-9 * v, "pitch {pitch}");
    }
}

#[test]
fn a_screw_that_is_not_finite_or_has_no_axis_or_angle_is_refused() {
    let body = boxed([2.0, 3.0], [0.0, 1.0], [0.0, 1.0]);
    let o = Point3::new(0.0, 0.0, 0.0);
    for (axis, angle, pitch) in [
        (Vec3::Z, 0.0, 1.0),
        (Vec3::ZERO, 1.0, 1.0),
        (Vec3::Z, f64::NAN, 1.0),
        (Vec3::Z, 1.0, f64::INFINITY),
        (Vec3::new(f64::NAN, 0.0, 1.0), 1.0, 1.0),
    ] {
        let e = sweep(
            &body,
            Motion::Screw {
                origin: o,
                axis,
                angle,
                pitch,
            },
        )
        .unwrap_err();
        assert!(
            matches!(e, SweepSolidError::Refused(SweepSolidRefusal::Screw { .. })),
            "{e:?}"
        );
        assert_eq!(e.name(), "sweep_solid_screw_motion");
    }
}

/// The pin's swept volume of the bbench bar (4 <= x <= 12, -8 <= y <= 8, -1 <= z <= 1)
/// screwed about z at pitch 6: `solidcore-ops` `swept_volume` at the pin, a valid body.
/// A screw about z commutes with a turn and a rise along it, so the bar's place at the
/// screw's start (turned and lowered in bbench) leaves the volume as it is.
fn bar_screwed(degrees: f64, pin: f64) {
    // its tip x = 4 has t . n = y, which runs from -8 to 8 across it: cut on y = 0
    let bar = boxed([4.0, 12.0], [-8.0, 8.0], [-1.0, 1.0]);
    let s = sweep(&bar, screw(degrees.to_radians(), 6.0)).unwrap();
    assert_eq!(s.route, Route::ScrewFaces);
    let v = volume(&s.body);
    assert!((v - pin).abs() <= 1e-6 * pin, "{v} against the pin's {pin}");
}

#[test]
fn the_bar_screwed_partway_up_the_rod_has_the_pins_volume() {
    // bbench `square-bar-screwed-partway-up-rod`: from -120 to +600 degrees
    bar_screwed(720.0, 4_550.143_336_650_328);
}

#[test]
fn the_bar_screwed_through_the_rod_has_the_pins_volume() {
    // bbench `square-bar-screwed-through-rod`: from -90 to +1350 degrees
    bar_screwed(1440.0, 8_814.541_001_999_8);
}

/// The bar of [`bar_screwed`] moved to brep-bench's start by edits, as its runner does: turned
/// `start` degrees about z, then moved along z by the pitch's share of that turn.
fn bar_moved(start: f64, pitch: f64) -> Brep {
    let doc = doc();
    let bar = boxed([4.0, 12.0], [-8.0, 8.0], [-1.0, 1.0]);
    let turn = Affine::rotation(Point3::ORIGIN, Vec3::Z, start.to_radians()).unwrap();
    let rise = Affine::translation(Vec3::new(0.0, 0.0, pitch * start / 360.0));
    let mut d = bar.edit();
    d.transform(&turn, &doc).unwrap();
    let bar = d.finish(&doc).map(|(b, _)| b).unwrap();
    let mut d = bar.edit();
    d.transform(&rise, &doc).unwrap();
    d.finish(&doc).map(|(b, _)| b).unwrap()
}

#[test]
fn the_bar_moved_to_the_benchs_start_and_screwed_partway_has_the_pins_volume() {
    // bbench `square-bar-screwed-partway-up-rod` as its runner sets it: turned -120 degrees and
    // lowered by edits first, so its upright edges touch their neighbours' walls at the corners
    // only to the rounding. The pin (its swept_volume on the same start) builds
    // 4550.143336650328, valid.
    let s = sweep(&bar_moved(-120.0, 6.0), screw(720f64.to_radians(), 6.0)).unwrap();
    let v = volume(&s.body);
    let pin = 4_550.143_336_650_328;
    assert!((v - pin).abs() <= 1e-6 * pin, "{v} against the pin's {pin}");
}

/// A ball's piece under a screw may be met twice by one helix (the pin's `screw_prism_embeds`
/// refuses every sphere piece), and a cylinder tilted off the screw's axis has no plane for
/// its characteristic (the pin's `ScrewOffAxis`): both are refused by name.
#[test]
fn a_ball_and_a_tilted_cylinder_under_a_screw_are_refused_by_name() {
    let at = Frame::new(Point3::new(5.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let ball = sphere(&at, mm(1.0), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    let e = sweep(&ball, screw(1.0, 2.0)).unwrap_err();
    assert!(
        matches!(
            e,
            SweepSolidError::Unsupported(SweepSolidUnsupported::ScrewCrosses { .. })
        ),
        "{e:?}"
    );
    let at = Frame::new(Point3::new(4.0, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap();
    let tilted = cylinder(&at, mm(0.5), mm(2.0), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    let e = sweep(&tilted, screw(60f64.to_radians(), 6.0)).unwrap_err();
    assert!(
        matches!(
            e,
            SweepSolidError::Unsupported(SweepSolidUnsupported::ScrewFace { .. })
        ),
        "{e:?}"
    );
    assert_eq!(e.name(), "sweep_solid_screw_face");
}

/// A cylinder standing on z = 0 about the upright line through `(x, 0)`.
fn rod(x: f64, r: f64, h: f64) -> Brep {
    let at = Frame::new(Point3::new(x, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    cylinder(&at, mm(r), mm(h), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

/// Asserts `body` screwed by `degrees` about z, advancing `rise` over them, has the volume
/// `want`, built by the screw route.
fn screwed_to(body: &Brep, degrees: f64, rise: f64, want: f64) {
    let angle = degrees.to_radians();
    let s = sweep(body, screw(angle, rise * TAU / angle)).unwrap();
    assert_eq!(s.route, Route::ScrewFaces);
    let v = volume(&s.body);
    assert!((v - want).abs() <= 1e-8 * want, "{v} against {want}");
}

/// The half of the rod at `x = a` (radius `r`, height `h`) with `y <= 0`.
fn half_rod(a: f64, r: f64, h: f64) -> Brep {
    let block = boxed([a - r - 1.0, a + r + 1.0], [-r - 1.0, 0.0], [-1.0, h + 1.0]);
    boolean_of(&rod(a, r, h), &block, BooleanOp::Intersect)
}

/// The half rod screwed (PF1917): its front pieces are its flat face `y = 0` and its top (or,
/// sinking, its bottom) half disc, whose arc beside the axis sweeps a level circle's screw
/// wall. The truth is its volume plus the flux through the front faces (each helix meets the
/// body in one interval): `pi r^2 h / 2 + theta 2 a r h + |rise| pi r^2 / 2`; the pin's at
/// `a = 5`, `r = h = 1`, 90 degrees rising 1, 6 pi (18.849555921539).
#[test]
fn a_half_rod_beside_the_axis_screwed_has_the_flux_volume() {
    use core::f64::consts::PI;
    let truth = |a: f64, r: f64, h: f64, deg: f64, rise: f64| {
        PI * r * r * h / 2.0 + deg.to_radians() * 2.0 * a * r * h + rise.abs() * PI * r * r / 2.0
    };
    screwed_to(&half_rod(5.0, 1.0, 1.0), 90.0, 1.0, 6.0 * PI);
    for (a, r, h, deg, rise) in [(3.0, 0.5, 2.0, 90.0, 1.0), (5.0, 1.0, 1.0, 180.0, -0.5)] {
        screwed_to(&half_rod(a, r, h), deg, rise, truth(a, r, h, deg, rise));
    }
}

/// A front piece on a rod's side beside the axis (PF1939): its pieces' walls on the rim the
/// characteristic cut splits meet end to end (one level circle's two arcs, one level line's
/// two pieces), which `scx_ssi`'s closed form answers. Helical milling of the rod at `x = 5`
/// (radius 1, height 1, 180 degrees rising 2) is its volume plus the flux through its front
/// faces, `pi + theta 2 h r d + rise pi r^2` = 13 pi (the pin: 40.840704496667). The truths
/// of the rest are the swept volume integrated exactly: on each cylinder of radius `rho`
/// about the axis the body is a set of angles times its height, its sweep that set moved
/// along the helix's slope, whose area is piecewise linear in the angle; integrated over
/// `rho` by tanh-sinh quadrature to 1e-14 (it gives 13 pi to 2e-15).
#[test]
fn a_body_with_a_rod_s_side_beside_the_axis_on_a_front_piece_screwed_has_its_swept_volume() {
    use core::f64::consts::PI;
    let body = rod(5.0, 1.0, 1.0);
    screwed_to(&body, 180.0, 2.0, 13.0 * PI);
    screwed_to(&body, 180.0, -2.0, 13.0 * PI);
    screwed_to(&body, 45.0, -0.5, 12.566_370_614_359_15);
    screwed_to(&rod(3.0, 0.5, 2.0), 90.0, 1.0, 11.780_972_450_961_71);
    // its half with y >= 0, whose whole side leads
    let block = boxed([3.0, 7.0], [0.0, 2.0], [-1.0, 2.0]);
    screwed_to(
        &boolean_of(&body, &block, BooleanOp::Intersect),
        90.0,
        1.0,
        6.0 * PI,
    );
}

/// A block with a bore beside the axis (PF1939): its top and bottom edges at `x = 4` and
/// `x = 6` are cut where they touch the cylinders of their distance from the axis, and the
/// bore's side leads on its far half. At 60 degrees rising 1 the pin builds
/// 19.062967289546, 3.4e-6 over the swept volume integrated exactly (as above),
/// 19.062963878337 (docs/12 `screw-bored-block-volume`).
#[test]
fn a_block_bored_beside_the_axis_screwed_has_its_swept_volume() {
    let block = boxed([4.0, 6.0], [-1.0, 1.0], [0.0, 1.0]);
    let at = Frame::new(Point3::new(5.0, 0.0, -1.0), Vec3::Z, Vec3::X).unwrap();
    let bore = cylinder(&at, mm(0.5), mm(3.0), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    let body = boolean_of(&block, &bore, BooleanOp::Subtract);
    for (degrees, rise, truth) in [
        (60.0, 1.0, 19.062_963_878_337_4),
        (120.0, -1.5, 32.152_191_832_549_6),
        (30.0, 0.25, 10.559_107_205_254),
    ] {
        screwed_to(&body, degrees, rise, truth);
    }
}

/// A rod about the axis moves along its side: the top alone leads, sweeping `rise pi r^2`
/// beside its volume (the pin: 15.707963, 5 pi).
#[test]
fn a_rod_about_the_axis_screwed_has_the_flux_volume() {
    use core::f64::consts::PI;
    screwed_to(&rod(0.0, 1.0, 2.0), 90.0, 3.0, 5.0 * PI);
}

/// A frustum about the axis narrowing upwards leads on its top and its side, whose shadow
/// along the axis is the base disc: `rise pi r0^2` beside its volume
/// `pi h (r0^2 + r0 r1 + r1^2) / 3` (the pin: 3.403392041389). About 10 s: its two front
/// pieces' walls on the top rim coincide, and the union reads them through their nets.
#[test]
#[ignore = "about 10 s: coincident procedural walls, CI's slow tier"]
fn a_frustum_about_the_axis_screwed_has_the_flux_volume() {
    use core::f64::consts::PI;
    let at = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let frustum = cone(
        &at,
        [mm(1.0), mm(0.5)],
        mm(1.0),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    screwed_to(&frustum, 90.0, 0.5, PI * 1.75 / 3.0 + 0.5 * PI);
}

/// A torus about the axis leads on its upper half (cut on its equator), whose shadow is the
/// ring of radii `R +- r`: `2 pi^2 R r^2 + rise 4 pi R r` (the pin: 96.916738249614).
#[test]
fn a_torus_about_the_axis_screwed_has_the_flux_volume() {
    use core::f64::consts::PI;
    let at = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let ring = torus(&at, mm(3.0), mm(1.0), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    screwed_to(&ring, 90.0, 1.0, 2.0 * PI * PI * 3.0 + 12.0 * PI);
}

/// More than a whole turn of a rod beside the axis shorter than its pitch is fine, but one
/// taller than the pitch may meet a helix twice (the pin refuses 400 degrees rising 0.5).
#[test]
fn a_rod_screwed_past_a_whole_turn_taller_than_its_pitch_is_refused() {
    let e = sweep(&rod(5.0, 1.0, 1.0), screw(400f64.to_radians(), 0.45)).unwrap_err();
    assert!(
        matches!(
            e,
            SweepSolidError::Unsupported(SweepSolidUnsupported::ScrewCrosses { .. })
        ),
        "{e:?}"
    );
}

fn boolean_of(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    let doc = doc();
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, op, &mut cx).unwrap().body
}

/// The flux closed form of a box swept by a screw about z whose helices each meet it in one
/// interval: its volume plus `angle` times the flux of the velocity per radian
/// `t(p) = z x p + c z` (`c = pitch / 2 pi`, both signed as the motion runs) out through its
/// faces where `t . n > 0`, each face's polygon clipped to that side (`t . n` is affine on a face).
fn flux_volume(x: [f64; 2], y: [f64; 2], z: [f64; 2], angle: f64, pitch: f64) -> f64 {
    let s = angle.signum();
    // a negative angle turns about -z, advancing pitch / 2 pi per radian along -z
    let c = s * pitch / TAU;
    let t = |p: Point3| Vec3::new(-p.y * s, p.x * s, c);
    let p = Point3::new;
    let faces: [([Point3; 4], Vec3); 6] = [
        (
            [
                p(x[0], y[0], z[0]),
                p(x[0], y[1], z[0]),
                p(x[0], y[1], z[1]),
                p(x[0], y[0], z[1]),
            ],
            -Vec3::X,
        ),
        (
            [
                p(x[1], y[0], z[0]),
                p(x[1], y[1], z[0]),
                p(x[1], y[1], z[1]),
                p(x[1], y[0], z[1]),
            ],
            Vec3::X,
        ),
        (
            [
                p(x[0], y[0], z[0]),
                p(x[1], y[0], z[0]),
                p(x[1], y[0], z[1]),
                p(x[0], y[0], z[1]),
            ],
            -Vec3::Y,
        ),
        (
            [
                p(x[0], y[1], z[0]),
                p(x[1], y[1], z[0]),
                p(x[1], y[1], z[1]),
                p(x[0], y[1], z[1]),
            ],
            Vec3::Y,
        ),
        (
            [
                p(x[0], y[0], z[0]),
                p(x[1], y[0], z[0]),
                p(x[1], y[1], z[0]),
                p(x[0], y[1], z[0]),
            ],
            -Vec3::Z,
        ),
        (
            [
                p(x[0], y[0], z[1]),
                p(x[1], y[0], z[1]),
                p(x[1], y[1], z[1]),
                p(x[0], y[1], z[1]),
            ],
            Vec3::Z,
        ),
    ];
    let mut flux = 0.0;
    for (ring, n) in faces {
        let f = |q: Point3| t(q).dot(n);
        // clip the ring to f >= 0
        let mut kept: Vec<Point3> = Vec::new();
        for i in 0..4 {
            let (a, b) = (ring[i], ring[(i + 1) % 4]);
            let (fa, fb) = (f(a), f(b));
            if fa >= 0.0 {
                kept.push(a);
            }
            if (fa > 0.0 && fb < 0.0) || (fa < 0.0 && fb > 0.0) {
                kept.push(a + (b - a) * (fa / (fa - fb)));
            }
        }
        // the integral of an affine f over a polygon: its area times f at the centroid
        for w in 1..kept.len().saturating_sub(1) {
            let (a, b, d) = (kept[0], kept[w], kept[w + 1]);
            let area = (b - a).cross(d - a).length() / 2.0;
            let g = Point3::new(
                (a.x + b.x + d.x) / 3.0,
                (a.y + b.y + d.y) / 3.0,
                (a.z + b.z + d.z) / 3.0,
            );
            flux += area * f(g);
        }
    }
    (x[1] - x[0]) * (y[1] - y[0]) * (z[1] - z[0]) + angle.abs() * flux
}

#[test]
fn a_box_screwed_either_way_has_the_flux_volume() {
    // A small box off the axis: each helix of a one-radian screw meets it in one interval,
    // so its swept volume is the closed form, for both senses of the turn and the advance.
    let (x, y, z) = ([2.0, 3.0], [0.0, 1.0], [0.0, 1.0]);
    let body = boxed(x, y, z);
    for (angle, pitch) in [(1.0, 2.0), (-1.0, 2.0), (1.0, -2.0), (-1.0, -2.0)] {
        let s = sweep(&body, screw(angle, pitch)).unwrap();
        assert_eq!(s.route, Route::ScrewFaces);
        let (v, truth) = (volume(&s.body), flux_volume(x, y, z, angle, pitch));
        assert!(
            (v - truth).abs() <= 1e-7 * truth,
            "{angle} {pitch}: {v} against {truth}"
        );
    }
}

/// bbench `fine-thread-with-sharp-crests` as its runner sets it, over `turns` turns: the box
/// 4.5 <= x <= 12, -8 <= y <= 8, -0.45 <= z <= 0.45 turned -90 degrees about z and lowered a
/// quarter of the pitch 1, then screwed about z. The screw walls of a face's edges meeting at
/// a corner are nearly tangent along the corner's path (their normals are apart by about the
/// lift's angle), so the general tracer cannot follow those pairs.
fn fine_thread(turns: f64) -> f64 {
    let doc = doc();
    let bar = boxed([4.5, 12.0], [-8.0, 8.0], [-0.45, 0.45]);
    let turn = Affine::rotation(Point3::ORIGIN, Vec3::Z, (-90f64).to_radians()).unwrap();
    let rise = Affine::translation(Vec3::new(0.0, 0.0, -0.25));
    let mut d = bar.edit();
    d.transform(&turn, &doc).unwrap();
    let bar = d.finish(&doc).map(|(b, _)| b).unwrap();
    let mut d = bar.edit();
    d.transform(&rise, &doc).unwrap();
    let bar = d.finish(&doc).map(|(b, _)| b).unwrap();
    let s = sweep(&bar, screw((360.0 * turns).to_radians(), 1.0)).unwrap();
    volume(&s.body)
}

/// BB2's last case: the 3-turn fine thread builds to the pin's volume (it was refused at the
/// imprint after 1845 s). About 6 s in release (1.45x the pin's instructions), more in the
/// test profile, so it runs in CI's slow tier.
#[test]
#[ignore = "about 6 s in release, more in the test profile: CI's slow tier"]
fn the_fine_thread_over_three_turns_has_the_pins_volume() {
    // The pin (its swept_volume on the same start, 1080 degrees, rise 3) builds
    // 1960.9564199784556, valid.
    let v = fine_thread(3.0);
    let pin = 1_960.956_419_978_455_6;
    assert!((v - pin).abs() <= 1e-6 * pin, "{v} against the pin's {pin}");
}

/// The rod at `x = d` (radius `r`, from `z = 0` to `2 top`) cut by the plane through
/// `(d, 0, top)` whose normal leans `phi` from `+z` toward `+y`: its top is an ellipse.
fn slanted_rod(d: f64, r: f64, top: f64, phi: f64) -> Brep {
    let (s, c) = scx_num::fmath::sin_cos(phi);
    let z = Vec3::new(0.0, s, c);
    let y = Vec3::new(0.0, c, -s);
    let o = Point3::new(d, 0.0, top) - z * 20.0 - Vec3::X * 10.0 - y * 10.0;
    let at = Frame::new(o, z, Vec3::X).unwrap();
    let cutter = block(&at, [mm(20.0); 3], &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    boolean_of(&rod(d, r, 2.0 * top), &cutter, BooleanOp::Intersect)
}

/// The slanted rod's swept volume under a screw about z by `theta` rising `rise`, where each
/// helix meets it in one interval and its whole cap leads: its volume `pi r^2 top` (the cap's
/// mean height over the disc is `top`) plus `theta` times the flux of the velocity per radian
/// through its front faces. The side's front half (`y > 0`, where `n . t = d sin psi`) gives
/// `d r (2 top - (pi / 2) r tan phi)`; the cap (area `pi r^2 / cos phi`, `n . t` linear, its
/// value at the centroid `(d, 0, top)` being `d sin phi + c cos phi` for the lead `c`) gives
/// `pi r^2 (d tan phi + c)`. The pin builds 7.564437069743 at `d = 3`, `r = 0.5`,
/// `top = 1`, 15 degrees, a quarter turn rising 2.
fn slanted_truth(d: f64, r: f64, top: f64, phi: f64, theta: f64, rise: f64) -> f64 {
    use core::f64::consts::PI;
    PI * r * r * top
        + theta * d * r * (2.0 * top + PI / 2.0 * r * scx_num::fmath::tan(phi))
        + PI * r * r * rise
}

/// Where the lead does not outrun the slanted cap's lean (`c cos phi <= reach sin phi`) the
/// pin refuses (`screw_prism_embeds`) and so does scx: `ScrewCrosses` for the cap, or
/// `ScrewFace` first where a side piece whose elliptic rim the lead does not outrun is read
/// before it (row PF2053).
#[test]
fn a_slanted_rod_screwed_past_its_lean_is_refused_by_name() {
    for (phi, deg, rise) in [(20.0, 90.0, 1.0), (10.0, 45.0, 0.5)] {
        let body = slanted_rod(5.0, 1.0, 1.5, f64::to_radians(phi));
        let theta = f64::to_radians(deg);
        let r = sweep(&body, screw(theta, rise * TAU / theta));
        assert!(
            matches!(
                r,
                Err(SweepSolidError::Unsupported(
                    SweepSolidUnsupported::ScrewCrosses { .. }
                        | SweepSolidUnsupported::ScrewFace { .. }
                ))
            ),
            "{phi}: {r:?}"
        );
    }
}

/// The slanted rod screwed builds to its flux volume, the pin's (row PF2053): its elliptic
/// rim's wall read against the rim's other half and the upright edges' walls by closed forms.
#[test]
fn a_slanted_rod_screwed_has_the_flux_volume() {
    let (phi, theta) = (15f64.to_radians(), 90f64.to_radians());
    let truth = slanted_truth(3.0, 0.5, 1.0, phi, theta, 2.0);
    let pin = 7.564_437_069_743;
    assert!(
        (truth - pin).abs() <= 1e-9 * pin,
        "{truth} against the pin's {pin}"
    );
    let s = sweep(
        &slanted_rod(3.0, 0.5, 1.0, phi),
        screw(theta, 2.0 * TAU / theta),
    )
    .unwrap();
    assert_eq!(s.route, Route::ScrewFaces);
    let v = volume(&s.body);
    assert!((v - truth).abs() <= 1e-8 * truth, "{v} against {truth}");
}

/// The slanted rod screwed further, leaning less, nearer the axis, and screwed so that its
/// cap trails (downward, or the cap leaning the other way), against the pin's volumes (probe
/// 12-08, all valid); where the cap leads, also the flux closed form ([`slanted_truth`]). The
/// trailing cases need the upright edge's touch of its rim's wall read exactly (row PF2053).
#[test]
fn slanted_rods_screwed_have_the_pins_volumes() {
    for (d, phi, deg, rise, pin, leads) in [
        (3.0, 15.0, 180.0, 4.0, 14.343_475_976_089_072, true),
        (3.0, 5.0, 90.0, 1.0, 6.445_087_525_663_499, true),
        (2.0, 15.0, 120.0, 2.0, 6.985_743_449_793_159, true),
        (3.0, 15.0, 90.0, -2.0, 6.572_729_871_410_806, false),
        (3.0, -15.0, 90.0, 2.0, 6.572_729_871_410_798, false),
    ] {
        let (phi, theta) = (f64::to_radians(phi), f64::to_radians(deg));
        if leads {
            let truth = slanted_truth(d, 0.5, 1.0, phi, theta, rise);
            assert!(
                (truth - pin).abs() <= 1e-9 * pin,
                "{truth} against the pin's {pin}"
            );
        }
        let s = sweep(
            &slanted_rod(d, 0.5, 1.0, phi),
            screw(theta, rise * TAU / theta),
        )
        .unwrap();
        assert_eq!(s.route, Route::ScrewFaces);
        let v = volume(&s.body);
        assert!(
            (v - pin).abs() <= 1e-9 * pin,
            "{d} {deg} {rise}: {v} against {pin}"
        );
    }
}

/// PF2389: a screw prism's helicoidal walls are procedural sweeps read by their definitions,
/// joined along their vertices' paths, the walls' net rows. Each use along those paths records
/// the wall's net bound, at least its gap there (recorded exact before), and the volume is one
/// about any reference within the errors it states. The union of the face prisms reads their
/// coincident walls, and since PF3083 (nets at a third of the zone)
/// a use it keeps records that reading's bound, up to 7.4e-6 against the net's 2.9e-6: the
/// errors it states are about 1.1e-9 of the volume, under 2e-9.
#[test]
fn a_screw_prism_s_paths_carry_the_wall_s_net_bound() {
    let body = boxed([2.0, 3.0], [0.0, 1.0], [0.0, 1.0]);
    let s = sweep(&body, screw(core::f64::consts::FRAC_PI_2, 8.0)).unwrap();
    let gaps = crate::sweep_laws::use_gaps(&s.body);
    assert!(!gaps.is_empty());
    for (gap, bound) in &gaps {
        assert!(bound.is_some_and(|b| *gap <= b), "{gap:e} past {bound:?}");
    }
    let at = |about: Point3| {
        let m = scx_mass::mass(
            &s.body,
            &scx_mass::MassSpec::new(scx_mass::RelAccuracy::new(1e-9).unwrap()).with_about(about),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        (m.volume, m.error.volume)
    };
    let (v0, e0) = at(Point3::new(0.0, 0.0, 0.0));
    for about in [
        Point3::new(0.0, 0.0, 50.0),
        Point3::new(-100.0, 60.0, -30.0),
    ] {
        let (v, e) = at(about);
        assert!(
            (v - v0).abs() <= e + e0 && e <= 2e-9 * v,
            "about {about:?}: {v} against {v0}, errors {e:e} {e0:e}"
        );
    }
}

/// The drum of the pin's #33277: a cylinder of radius 1 and height 1 about the upright line
/// at distance 10 from the z axis, turned to `-140` degrees and lowered by its share of the
/// rise, `0.5 * 140 / 360` (the pin's `screwed(&drum, -140.0, 140.0, 0.5)`).
fn drum_at_the_start() -> Brep {
    let (s, c) = scx_num::fmath::sin_cos((-140f64).to_radians());
    let at = Frame::new(
        Point3::new(10.0 * c, 10.0 * s, -0.5 - 0.5 * 140.0 / 360.0),
        Vec3::Z,
        Vec3::X,
    )
    .unwrap();
    cylinder(&at, mm(1.0), mm(1.0), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

/// The pin's #33277 `a_drum_screwed_about_a_parallel_axis`: the drum screwed about the z axis
/// through 280 degrees, rising 0.5 a turn. At each distance `rho` from the axis its slice, in
/// the angle and height, is a rectangle `2 alpha(rho)` by 1 carried along `(Theta, h Theta)`
/// (`h` the rise per radian), less than a whole turn, so the volume is
/// `pi + 20 Theta + h Theta pi`. Its flat ends sweep thin ramps whose walls start along the
/// turn at the drum's seam (the pin built those walls on their curves continued past the
/// ends so that its own flat-corner check passes them).
#[test]
fn a_drum_screwed_about_a_parallel_axis() {
    use core::f64::consts::PI;
    let theta = 280f64.to_radians();
    let h = 0.5 / TAU;
    let s = sweep(&drum_at_the_start(), screw(theta, 0.5)).unwrap();
    // the pin checks its body (the flat corners included); scx's Full check of it is clean
    let d = doc();
    let report =
        scx_check::check(&s.body, &mut PlainCx::new().cx(&d), scx_check::Scope::Full).unwrap();
    assert!(report.list.is_empty(), "{:?}", report.list);
    assert_eq!(report.class, scx_check::Class::Solid);
    let v = volume(&s.body);
    let exact = PI + 20.0 * theta + h * theta * PI;
    assert!(
        (v - exact).abs() <= 1e-6 * exact,
        "volume {v}, exact {exact}"
    );
}

/// The pin's #33277 `a_drum_screwed_across_a_ring_sector` (brep-bench
/// swept/drum-screwed-across-ring-sector): that drum's helical groove milled through a ring
/// sector (radius 8 to 12, height -1 to 1, 60 degrees). The pin's figures are the bench's,
/// two independent kernels' agreement: volume 62.570053654649996, area 200.4542804525.
#[test]
fn a_drum_screwed_across_a_ring_sector() {
    use scx_num::vector2d::Point2;
    use scx_planar::{Region, Segment};
    let p = [[8.0, -1.0], [12.0, -1.0], [12.0, 1.0], [8.0, 1.0]];
    let lines: Vec<Segment> = (0..4)
        .map(|i| Segment::line(Point2::from(p[i]), Point2::from(p[(i + 1) % 4])))
        .collect();
    let section = Region::new(lines, vec![], doc().resolution()).unwrap();
    // the section in the xz plane (its x the radius, its y the height), turned about z
    let xz = Frame::new(Point3::new(0.0, 0.0, 0.0), -Vec3::Y, Vec3::X).unwrap();
    let sector = scx_make::revolve(
        &section,
        &xz,
        scx_make::Turn::Partial {
            from: 0.0,
            to: 60f64.to_radians(),
        },
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let s = sweep(&drum_at_the_start(), screw(280f64.to_radians(), 0.5)).unwrap();
    let cut = boolean_of(&sector, &s.body, BooleanOp::Subtract);
    let v = volume(&cut);
    let a = scx_mass::area(
        &cut,
        scx_mass::RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    let (pv, pa) = (62.570_053_654_649_996, 200.454_280_452_5);
    assert!(
        (v - pv).abs() <= 1e-6 * pv && (a - pa).abs() <= 1e-6 * pa,
        "volume {v} (pin {pv}), area {a} (pin {pa})"
    );
}

/// The pin's `a_box_screwed_inside_a_rod` and `a_tunnel_inside_the_stock_is_cut_by_the_whole_swept_volume`
/// (brep-bench `swept/box-screwed-inside-a-rod`): a unit box at radius 2.5 to 3.5, z 2 to 3,
/// screwed two turns (pitch 4) wholly inside a rod of radius 5, height 20: a sealed helical
/// cavity. The rod less the swept volume has the bench's volume, 1522.316218895 (cad-kernel's
/// and OCCT's agreement, the pin's value), and is a valid solid.
#[test]
fn a_box_screwed_wholly_inside_a_rod_leaves_the_benchs_volume() {
    let body = boxed([2.5, 3.5], [-0.5, 0.5], [2.0, 3.0]);
    let s = sweep(&body, screw(2.0 * TAU, 4.0)).unwrap();
    let cavity = boolean_of(&rod(0.0, 5.0, 20.0), &s.body, BooleanOp::Subtract);
    let (v, want) = (volume(&cavity), 1_522.316_218_895);
    assert!((v - want).abs() <= 1e-6 * want, "{v} against {want}");
    let d = doc();
    let report = scx_check::check(
        &cavity,
        &mut PlainCx::new().cx(&d),
        scx_check::Scope::Import,
    )
    .unwrap();
    assert!(report.list.is_empty(), "{:?}", report.list);
}

/// The straight edges of `body` stated from origins `by` mm back along them: the same edges, as a
/// file may give them.
fn stated_from(body: &Brep, by: f64) -> Brep {
    let back = |e: scx_brep::EdgeId| -> (Line, Extent1d, f64) {
        let EdgeShape::Curve {
            curve: Curve::Line(l),
            interval,
        } = body.edge(e).unwrap().shape()
        else {
            panic!("a box has straight edges")
        };
        (*l, *interval, by / l.direction().length())
    };
    let moved = |i: Extent1d, v: f64| Extent1d::new(i.min() + v, i.max() + v).unwrap();
    let mut draft = body.edit();
    for e in body.edges() {
        let (l, interval, v) = back(e.id());
        draft.edge_mut(e.id()).unwrap().shape = EdgeShape::Curve {
            curve: Curve::Line(Line::new(l.origin() - l.direction() * v, l.direction()).unwrap()),
            interval: moved(interval, v),
        };
    }
    for f in body.faces() {
        let loops = draft.face_mut(f.id()).unwrap().loops.iter_mut();
        for u in loops.flat_map(|l| &mut l.uses) {
            let v = back(u.edge).2;
            let UseGeom::Pcurve {
                curve: Curve2::Line(l),
                interval,
            } = &u.geom
            else {
                panic!("a straight edge has a straight pcurve")
            };
            u.geom = UseGeom::Pcurve {
                interval: moved(*interval, v),
                curve: Curve2::Line(
                    Line2::new(l.origin() - l.direction() * v, l.direction()).unwrap(),
                ),
            };
        }
    }
    draft.finish(&doc()).unwrap().0
}

/// How far `p` is from the segment `[a, b]`, level at one height, screwed about `z` at `pitch`:
/// turned back by `theta` and lowered, least over `theta` near the one its height gives (golden
/// section, to rounding).
fn off_screwed(p: Point3, [a, b]: [Point3; 2], pitch: f64) -> f64 {
    let d = b - a;
    let gap = |theta: f64| {
        let (s, c) = scx_num::fmath::sin_cos(theta);
        let q = Point3::new(
            p.x * c + p.y * s,
            p.y * c - p.x * s,
            p.z - pitch * theta / TAU,
        );
        let t = ((q - a).dot(d) / d.dot(d)).clamp(0.0, 1.0);
        q.distance(a + d * t)
    };
    let own = (p.z - a.z) * TAU / pitch;
    let (mut lo, mut hi) = (own - 0.01, own + 0.01);
    let g = 0.5 * (5.0_f64.sqrt() - 1.0);
    for _ in 0..200 {
        let (c, d) = (hi - g * (hi - lo), lo + g * (hi - lo));
        if gap(c) < gap(d) {
            hi = d;
        } else {
            lo = c;
        }
    }
    gap(0.5 * (lo + hi))
}

/// A box whose edges are stated from origins a kilometre back along them, screwed: the walls of
/// its level edges, cut by a plane and by a cylinder across the axis, are cut on the exact
/// helicoids.
#[test]
fn the_walls_of_edges_stated_from_far_away_are_cut_where_they_lie() {
    let (pitch, by) = (4.0, 1e6);
    let body = stated_from(&boxed([2.5, 3.5], [-0.5, 0.5], [2.0, 3.0]), by);
    let s = sweep(&body, screw(2.0 * TAU, pitch)).unwrap();
    let at = Frame::new(Point3::new(0.0, 1.0, 6.0), Vec3::Y, Vec3::X).unwrap();
    let plane = (
        Surface::Plane(Plane::new(at)),
        Extent2d::from_bounds(-20.0, -20.0, 20.0, 20.0).unwrap(),
    );
    let at = Frame::new(Point3::new(-10.0, 0.0, -12.775), Vec3::X, Vec3::Y).unwrap();
    let rod = (
        Surface::Cylinder(Cylinder::new(at, mm(20.0), Sense::Forward).unwrap()),
        Extent2d::from_bounds(0.0, 0.0, TAU * 20.0, 20.0).unwrap(),
    );
    let off_rod = |p: Point3| (scx_num::fmath::hypot(p.y, p.z + 12.775) - 20.0).abs();
    let (mut walls, mut cut) = (0, [0; 2]);
    for f in s.body.faces() {
        let Surface::Procedural(w) = f.surface() else {
            continue;
        };
        let Definition::Sweep(sw) = w.definition() else {
            continue;
        };
        let (scx_surface::Motion::Screw(m), Generator::Line { origin, direction }) =
            (sw.motion(), sw.generator())
        else {
            continue;
        };
        let (range, turn) = (sw.range(), m.turn());
        if direction.z != 0.0 || range.min() < 0.5 * by {
            continue;
        }
        walls += 1;
        let ends = [range.min(), range.max()].map(|v| origin + direction * v);
        let over = Extent2d::from_bounds(turn.min(), range.min(), turn.max(), range.max()).unwrap();
        for (k, (c, ce)) in [&plane, &rod].into_iter().enumerate() {
            let a = Accuracy::new(mm(1e-5)).unwrap();
            let got = intersect(f.surface(), &over, c, ce, [a, a], doc().resolution());
            let Some(Intersection::Pieces { curves, .. }) = got.as_solved() else {
                continue;
            };
            for x in curves {
                cut[k] += 1;
                for i in 0..=64 {
                    let t = x.span.min() + x.span.length() * f64::from(i) / 64.0;
                    let p = x.curve.point(t);
                    let wall = off_screwed(p, ends, pitch);
                    let other = if k == 0 {
                        (p.y - 1.0).abs()
                    } else {
                        off_rod(p)
                    };
                    assert!(
                        wall < 1e-5 && other < 1e-5,
                        "{wall:e} off the wall, {other:e} off the cut"
                    );
                }
            }
        }
    }
    assert!(walls > 0 && cut.iter().all(|&n| n > 0), "{walls} {cut:?}");
}
