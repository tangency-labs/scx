// Written for solidcorex. Apache-2.0.
//! A pipe's foot on a tank where its wall runs on smoothly into its dome, the foot over that seam.
//! With the pipe's axis above the seam, the round's rail on the dome stands farther out from the
//! pipe than the foot does, so it leaves the dome over the seam before the foot's own vertex there:
//! the two rounds meet at that crossing. The dome touches the wall along the seam, so the crossing
//! is read on the seam circle's plane.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, PlainCx, Scratch};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    f(&mut PlainCx::new().cx(&Document::default()))
}

fn volume_of(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The edges of `b` that `on` holds along.
fn along(b: &Brep, on: impl Fn(Point3) -> bool) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => (0..=16).all(|i| {
                let s = f64::from(i) / 16.0;
                on(curve.point(interval.min() + (interval.max() - interval.min()) * s))
            }),
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect()
}

fn rounded(b: &Brep, r: f64, edges: Vec<EdgeId>) -> Brep {
    assert!(!edges.is_empty(), "no edge picked");
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    let made = with_cx(|cx| blend(b, &[ask], cx));
    made.unwrap_or_else(|e| panic!("round {r}: {e:?}"))
        .done
        .body
}

const fn is(a: f64, b: f64) -> bool {
    (a - b).abs() < 1e-5
}

/// The tank: a cylinder of radius 20 and height 30 with a ball of radius 20 on its top, and a pipe
/// of radius 5 out of its side at height `z`.
fn piped_tank(z: f64) -> Brep {
    let up = |h: f64| Frame::new(Point3::new(0.0, 0.0, h), Vec3::Z, Vec3::X).unwrap();
    let wall = with_cx(|cx| scx_make::cylinder(&up(0.0), mm(20.0), mm(30.0), cx))
        .unwrap()
        .body;
    let dome = with_cx(|cx| scx_make::sphere(&up(30.0), mm(20.0), cx))
        .unwrap()
        .body;
    let out = Frame::new(Point3::new(0.0, 0.0, z), Vec3::X, Vec3::Y).unwrap();
    let pipe = with_cx(|cx| scx_make::cylinder(&out, mm(5.0), mm(40.0), cx))
        .unwrap()
        .body;
    let join = |a: &Brep, b: &Brep| {
        with_cx(|cx| boolean(a, b, BooleanOp::Union, cx))
            .unwrap()
            .body
    };
    join(&join(&wall, &dome), &pipe)
}

/// The round of `r` at the foot of the pipe at height `z` is clean and adds `want` mm3: the space
/// between the ball and the two walls, summed round the path of the ball's centre apart from the
/// kernel (Gauss-Legendre over the closed form of the path, cut where it passes the seam).
fn foot_round_adds(z: f64, r: f64, want: f64) {
    let body = piped_tank(z);
    let foot = along(&body, |p| {
        let from_wall = fmath::hypot(fmath::hypot(p.x, p.y), (p.z - 30.0).max(0.0));
        p.x > 0.0 && is(fmath::hypot(p.y, p.z - z), 5.0) && is(from_wall, 20.0)
    });
    let made = rounded(&body, r, foot);
    let found = with_cx(|cx| {
        assert!(scx_check::contract(&made, cx, Contacts::Refused).is_ok());
        scx_check::check(&made, cx, Scope::Import).unwrap()
    });
    assert_eq!(found.class, Class::Solid);
    assert!(found.is_clean(), "z {z} round {r}: {found:?}");
    let got = volume_of(&made) - volume_of(&body);
    assert!(
        (got - want).abs() <= 1e-4,
        "z {z} round {r}: {got} against {want}"
    );
}

#[test]
fn a_foot_round_leaves_the_dome_over_its_seam() {
    foot_round_adds(31.0, 2.0, 16.621_500);
}

#[test]
fn a_foot_round_leaves_the_dome_at_other_sizes_and_heights() {
    foot_round_adds(31.0, 1.0, 4.190_390);
    foot_round_adds(31.0, 3.0, 37.080_286);
    foot_round_adds(33.0, 2.0, 15.713_114);
}

/// With the pipe's axis below the seam the rail leaves the wall for the dome.
#[test]
fn a_foot_round_leaves_the_wall_for_the_dome() {
    foot_round_adds(29.0, 2.0, 17.781_187);
}
