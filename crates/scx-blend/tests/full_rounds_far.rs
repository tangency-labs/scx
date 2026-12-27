// Written for solidcorex. Apache-2.0.
//! A blend that takes the whole top of a post, or the whole floor of a hole, builds wherever the
//! post stands and however it is turned (rows PF9844 and PF7253, issue #654). The ball's or the
//! cone's tip is on the axis there, where the way out from the axis is no direction.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, BlendOptions, Chamfer, InsertError, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape};
use scx_check::{Class, Scope};
use scx_curve::Curve;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

const R: f64 = 5.0;
const H: f64 = 10.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// Frames at the origin and up to 1.3e6 from it, square and turned.
fn frames() -> Vec<Frame> {
    let mut all = Vec::new();
    for k in [0.0, 1e3, 1e5, 1e6] {
        for (z, x) in [
            (Vec3::Z, Vec3::X),
            (Vec3::new(0.0, -5.0 / 13.0, 12.0 / 13.0), Vec3::X),
            (Vec3::new(0.48, -0.6, 0.64), Vec3::X),
            (Vec3::new(-0.267, 0.534, 0.802), Vec3::new(0.3, 0.8, 0.1)),
        ] {
            let f = Frame::new(Point3::new(k, -0.7 * k, 0.3 * k), z, x).unwrap();
            all.push(f.turned(0.65).unwrap());
        }
    }
    all
}

fn post(f: &Frame, h: f64) -> Brep {
    made::cylinder(f, mm(R), mm(h), &Document::default())
        .unwrap()
        .body
}

/// `b` with its rim about `f`'s axis at height `z` blended.
fn blended(
    b: &Brep,
    (f, z): (&Frame, f64),
    (size, section): (Size, Section),
    proofs: Proofs,
) -> Result<Brep, InsertError> {
    let at = f.to_world(Point3::new(0.0, 0.0, z));
    let rim = b
        .edges()
        .find(|e| {
            matches!(e.shape(), EdgeShape::Curve { curve: Curve::Circle(c), .. }
                if (c.frame().origin() - at).length() < 1e-3)
        })
        .unwrap();
    let asks = [BlendAsk {
        edges: vec![rim.id()],
        size,
        section,
    }];
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend_with(b, &asks, &BlendOptions::default(), &mut cx).map(|b| b.done.body)
}

/// `made` is a sound solid of `want`'s volume, to 1e-9 of it.
fn sound(what: &str, made: Result<Brep, InsertError>, want: f64) {
    let made = made.unwrap_or_else(|e| panic!("{what}: {e:?}"));
    let doc = Document::default();
    let report = scx_check::check(&made, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    assert!(
        report.is_clean() && report.class == Class::Solid,
        "{what}: {report:?}"
    );
    let acc = RelAccuracy::new(1e-10).unwrap();
    let (mut s, mut u, stop) = (Scratch::new(), Budget::unlimited(), Stop::new());
    let got = volume(&made, acc, &mut s, &mut u, &stop).unwrap().value;
    assert!(
        (got - want).abs() <= 1e-9 * want,
        "{what}: volume {got}, expected {want}"
    );
}

/// The post's rim rounded by its own radius is a half ball on what is left of the post; so is one
/// rounded by a radius 64 roundings of it more or less.
#[test]
fn a_post_rounded_by_its_own_radius_ends_in_half_a_ball_anywhere() {
    let want = PI * R * R * (H - R) + 2.0 / 3.0 * PI * R * R * R;
    let ulp = 4.0 * f64::EPSILON;
    for f in frames() {
        for off in [0.0, ulp, -ulp, 64.0 * ulp, -64.0 * ulp] {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let round = (Size::Radius(mm(R + off)), Section::Circle);
                let made = blended(&post(&f, H), (&f, H), round, proofs);
                sound(&format!("{off:+e} {proofs:?} in {f:?}"), made, want);
            }
        }
    }
}

/// Its rim chamfered by its own radius is a cone to its apex on what is left of the post.
#[test]
fn a_post_chamfered_by_its_own_radius_ends_in_a_cone_anywhere() {
    let want = PI * R * R * (H - R) + PI * R * R * R / 3.0;
    for f in frames() {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let chamfer = (Size::Chamfer(Chamfer::Equal(mm(R))), Section::Chord);
            let made = blended(&post(&f, H), (&f, H), chamfer, proofs);
            sound(&format!("{proofs:?} in {f:?}"), made, want);
        }
    }
}

/// A blind hole's floor rounded by the hole's own radius is half a ball.
#[test]
fn a_hole_s_floor_rounded_by_its_own_radius_is_half_a_ball_anywhere() {
    let doc = Document::default();
    let want = 20.0 * 20.0 * 15.0 - (PI * R * R * (H - R) + 2.0 / 3.0 * PI * R * R * R);
    for f in frames() {
        // the block's corner, and the hole's floor 5 up from its bottom, open at the top
        let o = f.to_world(Point3::new(-10.0, -10.0, -5.0));
        let base = Frame::new(o, *f.z(), *f.x()).unwrap();
        let block = made::block(&base, [20.0, 20.0, 15.0].map(mm), &doc).unwrap();
        let drilled = boolean(
            &block.body,
            &post(&f, H + 1.0),
            BooleanOp::Subtract,
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body;
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let round = (Size::Radius(mm(R)), Section::Circle);
            let made = blended(&drilled, (&f, 0.0), round, proofs);
            sound(&format!("{proofs:?} in {f:?}"), made, want);
        }
    }
}
