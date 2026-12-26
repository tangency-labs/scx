// Written for solidcorex. Apache-2.0.
//! A body with a round between two boss walls (issue 610, row `PF9816`), shelled from below: the
//! cavity has the same section with the walls smaller and the balls larger by the thickness.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_blend::{BetweenAsk, Size, blend_between};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Outcome, Scratch, Settings};
use scx_brep::{Document, FaceId};
use scx_check::Scope;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, shell};
use scx_surface::Surface;
use scx_surface::blend::Section;

/// The filling's section between walls of radius `r`, 40 mm apart, and balls of radius `ball`:
/// on each side the triangle of the centres less the sectors.
fn section(r: f64, ball: f64) -> f64 {
    let y = ((r + ball) * (r + ball) - 400.0).sqrt();
    let at_wall = fmath::atan2(y, 20.0);
    40.0 * y - 2.0 * r * r * at_wall - ball * ball * (PI - 2.0 * at_wall)
}

#[test]
fn a_body_filled_between_two_bosses_is_shelled() {
    let mm = Length::from_mm;
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let at = |x: f64, y: f64, z: f64| {
        let (up, along) = (Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0));
        Frame::new(Point3::new(x, y, z), up, along).unwrap()
    };
    let plate = [160.0, 120.0, 10.0].map(mm);
    let mut body = scx_make::block(&at(-60.0, -60.0, -10.0), plate, &mut cx)
        .unwrap()
        .body;
    for x in [0.0, 40.0] {
        let boss = scx_make::cylinder(&at(x, 0.0, 0.0), mm(15.0), mm(30.0), &mut cx)
            .unwrap()
            .body;
        body = boolean(&body, &boss, BooleanOp::Union, &mut cx)
            .unwrap()
            .body;
    }
    let side = |x: f64| -> Vec<FaceId> {
        body.faces()
            .filter(|f| {
                matches!(f.surface(), Surface::Cylinder(c)
                    if (c.frame().origin().x - x).abs() < 1e-9)
            })
            .map(scx_brep::Face::id)
            .collect()
    };
    let ask = BetweenAsk {
        sides: [side(0.0), side(40.0)],
        size: Size::Radius(mm(10.0)),
        section: Section::Circle,
        near: None,
    };
    let filled = blend_between(&body, &[ask], &mut cx).unwrap().into_body();
    let below = filled
        .faces()
        .find(|f| {
            f.uses()
                .all(|u| (u.edge().start().point().z + 10.0).abs() < 1e-9)
        })
        .unwrap()
        .id();
    // plate, and bosses with the filling, `t` inside the outer faces
    let within = |t: f64| {
        let plate = (160.0 - 2.0 * t) * (120.0 - 2.0 * t) * (10.0 - t);
        let r = 15.0 - t;
        plate + 30.0 * (2.0 * PI * r * r + section(r, 10.0 + t))
    };
    for t in [2.0, 4.0] {
        let shelled = shell(&filled, &[below], mm(-t), Join::Extend, &mut cx)
            .unwrap()
            .body;
        let found = scx_check::check(&shelled, &mut cx, Scope::Full).unwrap();
        assert!(found.is_clean(), "{t}: {found:?}");
        let got = volume(
            &shelled,
            RelAccuracy::new(1e-12).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value;
        let want = within(0.0) - within(t);
        assert!((got / want - 1.0).abs() < 1e-10, "{t}: {got}, not {want}");
    }
}
