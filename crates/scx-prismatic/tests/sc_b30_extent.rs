// Written for solidcorex. Apache-2.0.
//! SolidCraft's To Next and To Object extrusions of PF3018 batch B30, restated on
//! [`extrude_to_next`] with no app session, each held to a closed form and the full check:
//!
//! - `extrude_to_next_from_its_own_body_ends_at_the_nearest_lid`
//!   (`crates/engine/src/cmd/extrude_convention_tests.rs`);
//! - `extrude_to_a_cylinder_follows_it`, `extrude_to_a_cylinder_beside_another_body` and
//!   `extrude_to_a_planar_face_boundary_ends_at_its_plane` (`crates/engine/src/extent_tests.rs`).
//!
//! Which face a To pick names (the post rather than the plate under it; a step's top from a
//! point on its edge, its corner or far off its plane) and which bodies a Join takes are the
//! app's. The kernel's part is the extrusion stopped by the solid the To face bounds: here the
//! post itself, the bar itself, and a slab past the step's top plane.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_make::{Span, block, cylinder, extrude};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment, Sense};
use scx_prismatic::{MixedStart, Next, UpTo, extrude_to_next};

fn run<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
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

/// The plane z = `z` running up.
fn rising(z: f64) -> Frame {
    frame([0.0, 0.0, z], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0])
}

/// SolidCraft's `solid.box`: `size` along x, y, z from `corner`.
fn cuboid(corner: [f64; 3], size: [f64; 3]) -> Brep {
    let at = frame(corner, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    run(|cx| block(&at, size.map(mm), cx)).unwrap().body
}

fn rect(x: [f64; 2], y: [f64; 2]) -> Region {
    let c = [[x[0], y[0]], [x[1], y[0]], [x[1], y[1]], [x[0], y[1]]];
    let segs = (0..4)
        .map(|i| {
            let (a, b) = (c[i], c[(i + 1) % 4]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect();
    Region::new(segs, Vec::new(), Document::default().resolution()).unwrap()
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

fn near(got: f64, want: f64, rel: f64, what: &str) {
    assert!(
        (got - want).abs() <= rel * want.abs().max(1.0),
        "{what}: got {got}, want {want}"
    );
}

fn sound(what: &str, b: &Brep) {
    let r = run(|cx| scx_check::check(b, cx, Scope::Full)).unwrap();
    assert!(r.is_clean() && r.class == Class::Solid, "{what}: {r:?}");
}

fn up_to(profile: &Region, plane: Frame, stops: &[&Brep]) -> Next {
    let up = UpTo {
        profile,
        plane,
        reach: 200.0,
        mixed: MixedStart::Refuse,
    };
    run(|cx| extrude_to_next(&up, stops, cx)).unwrap_or_else(|e| panic!("{e}"))
}

fn union(a: &Brep, b: &Brep) -> Brep {
    run(|cx| boolean(a, b, BooleanOp::Union, cx)).unwrap().body
}

/// The largest of `f` over the body's vertices.
fn most(b: &Brep, f: impl Fn(Point3) -> f64) -> f64 {
    b.vertices()
        .map(|v| f(v.point()))
        .fold(f64::NEG_INFINITY, f64::max)
}

/// `extrude_to_next_from_its_own_body_ends_at_the_nearest_lid`: a 4 x 4 boss from the top of
/// Base (20 x 20 x 10) runs up to the first lid over it: not Base, which it starts on, nor
/// Below, behind the sketch, nor Far, beyond the first stop. The boss is 4 x 4 x 20 = 320
/// (z 10 to the near lid's underside at 30); joined with Base and the lid it ends on, 5120.
#[test]
fn extrude_to_next_from_its_own_body_ends_at_the_nearest_lid() {
    let base = cuboid([0.0; 3], [20.0, 20.0, 10.0]);
    let below = cuboid([0.0, 0.0, -20.0], [20.0, 20.0, 5.0]);
    let near_lid = cuboid([0.0, 0.0, 30.0], [20.0, 20.0, 2.0]);
    let far = cuboid([0.0, 0.0, 40.0], [20.0, 20.0, 2.0]);
    let next = up_to(
        &rect([8.0, 12.0], [8.0, 12.0]),
        rising(10.0),
        &[&base, &below, &near_lid, &far],
    );
    let boss = next.kept.body.body();
    sound("boss", boss);
    near(vol(boss), 320.0, 1e-12, "boss");
    assert_eq!(next.hit, vec![2], "it ends on the near lid");
    assert!(!next.inside);
    let joined = union(&union(&base, boss), &near_lid);
    sound("joined", &joined);
    near(vol(&joined), 5120.0, 1e-12, "joined");
    near(vol(&below), 2000.0, 1e-12, "below");
    near(vol(&far), 800.0, 1e-12, "far");
}

/// `extrude_to_a_cylinder_follows_it`: an 8 x 8 post from z = 0 up to a bar of radius 10
/// along x about z = 30 takes the bar's shape: highest at its sides `y = +-4`,
/// `30 - sqrt(84)`, and `8 (240 - (4 sqrt 84 + 100 asin 0.4))` in all (SolidCraft held a
/// 2000-strip sum to 2e-3).
#[test]
fn extrude_to_a_cylinder_follows_it() {
    let bar = run(|cx| {
        cylinder(
            &frame([-20.0, 0.0, 30.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
            mm(10.0),
            mm(40.0),
            cx,
        )
    })
    .unwrap()
    .body;
    let next = up_to(&rect([-4.0, 4.0], [-4.0, 4.0]), rising(0.0), &[&bar]);
    let post = next.kept.body.body();
    sound("post", post);
    let root = f64::sqrt(84.0);
    near(most(post, |p| p.z), 30.0 - root, 1e-12, "top");
    let want = 8.0 * (240.0 - (4.0 * root + 100.0 * fmath::asin(0.4)));
    near(vol(post), want, 1e-9, "post");
}

/// `extrude_to_a_cylinder_beside_another_body`: a ridge `y` -1.5 to 0, `z` 4 to 7, from the
/// plate's far end at `x = -98` towards a post of radius 2.75 about the z axis, above a plate
/// it does not touch. It ends on the post: farthest at its side `y = -1.5`,
/// `x = -sqrt(2.75^2 - 1.5^2)`, and `3 (147 - A)` in all, `A` the area under the post's
/// circle over `y` 0 to 1.5.
#[test]
fn extrude_to_a_cylinder_beside_another_body() {
    let plate = cuboid([-98.0, -5.0, 0.0], [101.0, 10.0, 3.0]);
    let post = run(|cx| cylinder(&rising(0.0), mm(2.75), mm(10.0), cx))
        .unwrap()
        .body;
    // the end plane x = -98, its x along world y and its y along world z
    let end = frame([-98.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    let next = up_to(&rect([-1.5, 0.0], [4.0, 7.0]), end, &[&plate, &post]);
    assert_eq!(next.hit, vec![1], "it ends on the post");
    let ridge = next.kept.body.body();
    sound("ridge", ridge);
    let r2: f64 = 2.75 * 2.75;
    near(most(ridge, |p| p.x), -f64::sqrt(r2 - 2.25), 1e-12, "end");
    near(-most(ridge, |p| -p.x), -98.0, 1e-12, "start");
    let under = 0.75 * f64::sqrt(r2 - 2.25) + r2 / 2.0 * fmath::asin(1.5 / 2.75);
    near(vol(ridge), 3.0 * (1.5 * 98.0 - under), 1e-9, "ridge");
}

/// SolidCraft's `stepped_block`: 20 x 20 x 10 about the z axis and a 10 x 10 step on it to
/// z = 20 (5000).
fn stepped_block() -> Brep {
    let step = run(|cx| {
        extrude(
            &rect([-5.0, 5.0], [-5.0, 5.0]),
            &rising(10.0),
            Span::new(mm(0.0), mm(10.0)),
            cx,
        )
    })
    .unwrap()
    .body;
    union(&cuboid([-10.0, -10.0, 0.0], [20.0, 20.0, 10.0]), &step)
}

/// `extrude_to_a_planar_face_boundary_ends_at_its_plane` (#3729): a column of radius 1.5 at
/// (8, 0) on the lower step, beside the step, ends at the step top's plane z = 20 (SolidCraft's
/// four To picks, on its edge, its corner, its middle and far off it, all name that plane): the
/// column `10 pi 1.5^2`, joined to the block `5000 + 10 pi 1.5^2`.
#[test]
fn extrude_to_a_planar_face_boundary_ends_at_its_plane() {
    let block = stepped_block();
    near(vol(&block), 5000.0, 1e-12, "stepped block");
    // the step top's plane carried on: the solid above it
    let above = cuboid([-100.0, -100.0, 20.0], [200.0, 200.0, 10.0]);
    let disc = Region::new(
        vec![Segment::circle(Point2::new(8.0, 0.0), 1.5, Sense::Forward)],
        Vec::new(),
        Document::default().resolution(),
    )
    .unwrap();
    let next = up_to(&disc, rising(10.0), &[&block, &above]);
    assert_eq!(next.hit, vec![1], "it ends on the plane");
    let column = next.kept.body.body();
    near(most(column, |p| p.z), 20.0, 1e-12, "top");
    let joined = union(&block, column);
    sound("joined", &joined);
    near(most(&joined, |p| p.z), 20.0, 1e-12, "joined top");
    near(vol(&joined), 5000.0 + 10.0 * PI * 2.25, 1e-9, "joined");
}
