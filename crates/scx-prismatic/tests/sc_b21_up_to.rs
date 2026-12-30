// Written for solidcorex. Apache-2.0.
//! SolidCraft's To Object extents with `extend_to_face` (row PF3018, batch B21; SolidCraft
//! `crates/engine/src/extent_tests.rs`), restated on [`extrude_to_next`] with no app session.
//!
//! SolidCraft ends the extrusion on the To face's surface carried on past its edges (a plane
//! without end; a cylinder, cone or torus along its surface). The kernel's part of that is an
//! extrusion stopped by the solid that surface bounds: here each stop is made as that solid
//! (the bar without its bore, the cone's inside carried on below its end, the whole torus, a
//! slab past the plane), and each post is held to the closed form or the quadrature of its
//! height over the profile. Which face a pick on an edge names, and SolidCraft's carrying of
//! the face, are the app's.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_precision_loss
)]

use core::f64::consts::PI;

use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_make::{Span, Turn, extrude, revolve};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment, Sense};
use scx_prismatic::{FeatureError, MixedStart, Next, UpTo, UpToCause, extrude_to_next};

fn doc() -> Document {
    Document::default()
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

fn p2(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn polygon(c: &[[f64; 2]]) -> Vec<Segment> {
    (0..c.len())
        .map(|i| {
            let (a, b) = (c[i], c[(i + 1) % c.len()]);
            Segment::line(p2(a[0], a[1]), p2(b[0], b[1]))
        })
        .collect()
}

fn region(outer: Vec<Segment>) -> Region {
    Region::new(outer, Vec::new(), doc().resolution()).unwrap()
}

/// The rectangle `[x0, x1] x [y0, y1]` in a plane's own coordinates.
fn rect(x: [f64; 2], y: [f64; 2]) -> Region {
    region(polygon(&[
        [x[0], y[0]],
        [x[1], y[0]],
        [x[1], y[1]],
        [x[0], y[1]],
    ]))
}

fn prism(f: &Frame, outer: Vec<Segment>, from: f64, to: f64) -> Brep {
    extrude(
        &region(outer),
        f,
        Span::new(mm(from), mm(to)),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body
}

/// The closed `(rho, z)` profile turned a whole turn about the z axis.
fn turned(pts: &[[f64; 2]]) -> Brep {
    let up = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    revolve(
        &region(polygon(pts)),
        &up,
        Turn::Full,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn up_to(profile: &Region, plane: Frame, stops: &[&Brep]) -> Result<Next, FeatureError<UpToCause>> {
    let d = doc();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let up = UpTo {
        profile,
        plane,
        reach: 200.0,
        mixed: MixedStart::Refuse,
    };
    extrude_to_next(&up, stops, &mut cx)
}

/// The post kept, held to `want` within `rel` and to the full check.
fn post(what: &str, profile: &Region, plane: Frame, stops: &[&Brep], want: f64, rel: f64) {
    let next = match up_to(profile, plane, stops) {
        Ok(n) => n,
        Err(e) => panic!("{what}: {e}"),
    };
    let b = next.kept.body.body();
    let got = vol(b);
    assert!(
        (got - want).abs() <= rel * want,
        "{what}: got {got}, want {want}"
    );
    let d = doc();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let r = scx_check::check(b, &mut cx, Scope::Full).unwrap();
    assert!(r.is_clean() && r.class == Class::Solid, "{what}: {r:?}");
}

/// The plane z = `z` running up.
fn rising(z: f64) -> Frame {
    frame([0.0, 0.0, z], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0])
}

/// The plane z = `z` running down; its own y is the world's -y.
fn falling(z: f64) -> Frame {
    frame([0.0, 0.0, z], [0.0, 0.0, -1.0], [1.0, 0.0, 0.0])
}

/// Simpson's rule of `f(x, y)` over `[x0, x1] x [y0, y1]`, `n` (even) panels each way.
fn simpson(f: impl Fn(f64, f64) -> f64, x: [f64; 2], y: [f64; 2], n: usize) -> f64 {
    let w = |i: usize| match i {
        0 => 1.0,
        i if i == n => 1.0,
        i if i % 2 == 1 => 4.0,
        _ => 2.0,
    };
    let (hx, hy) = ((x[1] - x[0]) / n as f64, (y[1] - y[0]) / n as f64);
    let mut s = 0.0;
    for i in 0..=n {
        for j in 0..=n {
            s += w(i) * w(j) * f(x[0] + i as f64 * hx, y[0] + j as f64 * hy);
        }
    }
    s * hx * hy / 9.0
}

/// A bar of radius 10 along x from x = -20 to 20 about z = 30.
fn bar() -> Brep {
    scx_make::cylinder(
        &frame([-20.0, 0.0, 30.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
        mm(10.0),
        mm(40.0),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body
}

/// `extend_the_to_face_ends_a_profile_over_a_bore_on_the_surface`: the bar with a bore of
/// radius 3 down z through its axis, under the profile `[-5, 5] x [-4, 4]` from z = 0. The
/// bore's window lets the profile's middle run on past the bar: refused, part of it clear.
/// The bar's surface carried on over the window (the bar without its bore) ends the whole
/// post on it: `10 (240 - (4 sqrt 84 + 100 asin 0.4))`.
#[test]
fn a_profile_over_a_bore_ends_on_the_bars_surface_carried_over_it() {
    let profile = rect([-5.0, 5.0], [-4.0, 4.0]);
    let bore = scx_make::cylinder(
        &rising(0.0),
        mm(3.0),
        mm(40.0),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let bored = scx_boolean::boolean(
        &bar(),
        &bore,
        scx_boolean::BooleanOp::Subtract,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    match up_to(&profile, rising(0.0), &[&bored]) {
        Err(FeatureError::Op {
            cause: UpToCause::PartlyClear { .. },
            ..
        }) => {}
        other => panic!(
            "not partly clear: {:?}",
            other.map(|n| vol(n.kept.body.body()))
        ),
    }
    let want = 10.0 * (240.0 - (4.0 * 84f64.sqrt() + 100.0 * fmath::asin(0.4)));
    post("bar", &profile, rising(0.0), &[&bar()], want, 1e-9);
}

/// `extend_the_to_face_ends_a_profile_past_a_cones_end_on_its_surface`: a cone shell turned
/// from (4, 0), (5, 0), (15, -17.32), (14, -17.32), its inner face `r = 4 + k |z|`
/// (`k = 10 / 17.32`), under the profile x 10 to 15, y 0 to 1 from z = 0 down, which reaches
/// past the face's end (r 14). The cone carried on (its inside, turned down to z = -30) ends
/// each point at `|z| = (rho - 4) / k`: that integrated over the profile.
#[test]
fn a_profile_past_a_cones_end_ends_on_the_cone_carried_on() {
    let k = 10.0 / 17.32;
    let inside = turned(&[
        [0.0, 0.0],
        [4.0, 0.0],
        [4.0 + 30.0 * k, -30.0],
        [0.0, -30.0],
    ]);
    // the falling plane's own y is the world's -y: world y 0 to 1 is its -1 to 0
    let profile = rect([10.0, 15.0], [-1.0, 0.0]);
    let want = simpson(
        |x, y| ((x * x + y * y).sqrt() - 4.0) / k,
        [10.0, 15.0],
        [0.0, 1.0],
        200,
    );
    post("cone", &profile, falling(0.0), &[&inside], want, 1e-9);
}

/// `extend_the_to_face_ends_a_profile_past_a_half_torus_on_the_whole_torus`: a half ring
/// of tube radius 2 about a centre circle of radius 8, 8 below z = 0, under the profile x 7
/// to 9, y -1 to 1 from z = 0 down, which reaches past the half ring's end at y = 0. The
/// whole torus ends each point on its top `z = -8 + sqrt(4 - (rho - 8)^2)`: the post is
/// `8 - sqrt(4 - (rho - 8)^2)` integrated over the profile.
#[test]
fn a_profile_past_a_half_torus_ends_on_the_whole_torus() {
    let torus = scx_make::torus(
        &rising(-8.0),
        mm(8.0),
        mm(2.0),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let profile = rect([7.0, 9.0], [-1.0, 1.0]);
    let want = simpson(
        |x, y| {
            let d = (x * x + y * y).sqrt() - 8.0;
            8.0 - (4.0 - d * d).sqrt()
        },
        [7.0, 9.0],
        [-1.0, 1.0],
        200,
    );
    post("torus", &profile, falling(0.0), &[&torus], want, 1e-9);
}

/// `extend_the_to_face_on_a_plane_face_is_what_the_plane_gave`: the top of a box 20 square
/// (z 0 to 10) carried on under a profile 40 square from z = 0: `40 40 10`.
#[test]
fn a_profile_wider_than_a_flat_face_ends_on_its_plane() {
    let slab = prism(
        &rising(10.0),
        polygon(&[[-30.0, -30.0], [30.0, -30.0], [30.0, 30.0], [-30.0, 30.0]]),
        0.0,
        5.0,
    );
    let profile = rect([-20.0, 20.0], [-20.0, 20.0]);
    post("plane", &profile, rising(0.0), &[&slab], 16_000.0, 1e-9);
}

/// `extend_the_to_face_on_a_slanted_plane_ends_the_whole_profile_on_it`: a wedge whose top
/// rises `z = x / 2` over x 0 to 20, under the profile x 0 to 30, y -10 to 0 from z = 0, which
/// overhangs it. The plane carried on (the wedge's top run out to x = 40) ends the post on
/// `x / 2`: `10 30^2 / 4 = 2250`.
#[test]
fn a_profile_over_a_slanted_flat_face_ends_on_its_plane_carried_on() {
    // the (x, z) section run along y over [-20, 20]; its top z = x / 2 out to x = 40
    let xz = frame([0.0, 20.0, 0.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    let wedge = prism(
        &xz,
        polygon(&[[-5.0, -2.5], [40.0, 20.0], [40.0, 30.0], [-5.0, 30.0]]),
        0.0,
        40.0,
    );
    let profile = rect([0.0, 30.0], [-10.0, 0.0]);
    post("slant", &profile, rising(0.0), &[&wedge], 2250.0, 1e-9);
}

/// A roof: the section (-10, 5), (0, 15), (10, 5), (10, 0), (-10, 0) in x and z, 40 long
/// along y about y = 0.
fn roof() -> Brep {
    let xz = frame([0.0, 20.0, 0.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    prism(
        &xz,
        polygon(&[
            [-10.0, 5.0],
            [0.0, 15.0],
            [10.0, 5.0],
            [10.0, 0.0],
            [-10.0, 0.0],
        ]),
        0.0,
        40.0,
    )
}

/// `extend_to_face_on_a_ridge_edge_is_not_taken_for_either_slope`, its slope pick (the
/// ridge pick's level, the app's choice of no face, is the app's): the post x 4 to 6, y -2
/// to 2 from z = 30 down ends on the slope `z = 15 - x`: `4` times the integral of `15 + x`
/// over 4 to 6, 160.
#[test]
fn a_post_over_a_roof_slope_ends_on_the_slope() {
    let profile = rect([4.0, 6.0], [-2.0, 2.0]);
    post("slope", &profile, falling(30.0), &[&roof()], 160.0, 1e-9);
}

/// `extend_to_face_on_a_rods_end_edge_ends_on_the_end_face`: a circle of radius 1 from
/// z = 10 down onto a rod of radius 5, 8 high, ends on its end at z = 8: `pi 1^2 2`.
#[test]
fn a_circle_over_a_rods_end_ends_on_the_end_face() {
    let rod = scx_make::cylinder(
        &rising(0.0),
        mm(5.0),
        mm(8.0),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let profile = region(vec![Segment::circle(p2(0.0, 0.0), 1.0, Sense::Forward)]);
    post("rod end", &profile, falling(10.0), &[&rod], 2.0 * PI, 1e-9);
}

/// `extend_to_face_on_the_edge_of_a_wall_along_the_extrusion_takes_the_face_that_ends_the_cut`:
/// a turned part whose bore's cone `z = 2 - r` (r 2 to 6) undercuts its top, under a post x 3
/// to 5 (or -5 to -3), y -0.5 to 0.5 from z = 10, picked on the cone. The cone carried on (the
/// solid `z < 2 - r` it bounds) ends the post on it through the top's material: the integral
/// of `8 + r` over the profile.
#[test]
fn a_post_onto_an_undercut_cone_ends_on_the_cone() {
    let below = turned(&[[0.0, 2.0], [0.0, -20.0], [22.0, -20.0]]);
    let want = simpson(
        |x, y| 8.0 + (x * x + y * y).sqrt(),
        [3.0, 5.0],
        [-0.5, 0.5],
        200,
    );
    for x in [4.0, -4.0] {
        let profile = rect([x - 1.0, x + 1.0], [-0.5, 0.5]);
        post(
            "undercut cone",
            &profile,
            falling(10.0),
            &[&below],
            want,
            1e-9,
        );
    }
}
